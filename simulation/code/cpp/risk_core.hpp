#ifndef ORDINVRISK_RISK_CORE_HPP
#define ORDINVRISK_RISK_CORE_HPP

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>

#ifdef ORDINVRISK_USE_RMATH
extern "C" {
double Rf_pnorm5(double x, double mu, double sigma, int lower_tail, int log_p);
double Rf_dnorm4(double x, double mu, double sigma, int give_log);
double Rf_qt(double p, double ndf, int lower_tail, int log_p);
double Rf_pnt(double t, double df, double ncp, int lower_tail, int log_p);
void dgemm_(const char* transa, const char* transb,
            const int* m, const int* n, const int* k,
            const double* alpha, const double* a, const int* lda,
            const double* b, const int* ldb,
            const double* beta, double* c, const int* ldc);
}
#endif

namespace ordinvrisk_core {

constexpr double kInvSqrt2 = 0.707106781186547524400844362104849039;
constexpr double kInvSqrt2Pi = 0.398942280401432677939946059934381868;
constexpr double kVarMin = 1e-12;
constexpr double kDoublingTol = 1e-10;
constexpr int kNumGHLevels = 8;
constexpr int kGHNodes[kNumGHLevels] = {32, 64, 128, 256, 512, 1024, 2048, 4096};

// Error codes
constexpr int ERR_OK = 0;
constexpr int ERR_NOT_INITIALIZED = 1;
constexpr int ERR_INVALID_INPUT = 2;
constexpr int ERR_NONPOSITIVE_VAR = 3;
constexpr int ERR_GH_NO_CONVERGE = 4;
constexpr int ERR_FSUM_OVERFLOW = 5;
constexpr int ERR_NONFINITE_RESULT = 6;

#ifndef ORDINVRISK_USE_RMATH
using PnormSkipFn = double (*)(double, int);
inline PnormSkipFn& get_external_pnorm() {
    static PnormSkipFn fn = nullptr;
    return fn;
}
#endif

inline double pnorm(double z) {
#ifdef ORDINVRISK_USE_RMATH
    return Rf_pnorm5(z, 0.0, 1.0, 1, 0);
#else
    PnormSkipFn fn = get_external_pnorm();
    if (fn) return fn(z, 0);
    return 0.5 * std::erfc(-z * kInvSqrt2);
#endif
}

inline double dnorm(double z) {
#ifdef ORDINVRISK_USE_RMATH
    return Rf_dnorm4(z, 0.0, 1.0, 0);
#else
    return kInvSqrt2Pi * std::exp(-0.5 * z * z);
#endif
}

struct GHTable {
    bool loaded = false;
    std::vector<double> x[kNumGHLevels];
    std::vector<double> w[kNumGHLevels];
};

inline GHTable& get_gh_table() {
    static GHTable tbl;
    return tbl;
}

inline int init_gh_tables(const char* extdata_dir) {
    GHTable& tbl = get_gh_table();
    if (tbl.loaded) return ERR_OK;
    if (!extdata_dir || extdata_dir[0] == '\0') return ERR_INVALID_INPUT;
    std::string base(extdata_dir);
    if (!base.empty() && base.back() != '/' && base.back() != '\\') {
        base.push_back('/');
    }
    for (int lvl = 0; lvl < kNumGHLevels; ++lvl) {
        int n = kGHNodes[lvl];
        std::string path = base + "gh_" + std::to_string(n) + ".bin";
        FILE* fp = std::fopen(path.c_str(), "rb");
        if (!fp) return ERR_NOT_INITIALIZED;
        std::vector<double> buf(2 * static_cast<size_t>(n));
        size_t nread = std::fread(buf.data(), sizeof(double), 2 * static_cast<size_t>(n), fp);
        std::fclose(fp);
        if (nread != 2 * static_cast<size_t>(n)) return ERR_NOT_INITIALIZED;
        tbl.x[lvl].assign(buf.begin(), buf.begin() + n);
        tbl.w[lvl].assign(buf.begin() + n, buf.end());
    }
    tbl.loaded = true;
    return ERR_OK;
}

// Exact Shewchuk summation matching Python math.fsum and R .fsum
inline int exact_fsum(const double* values, int len, double& out) {
    // Max partials needed for IEEE 754 doubles is <= 64, use stack buffer if small
    double stack_partials[128];
    std::vector<double> heap_partials;
    double* partials = stack_partials;
    if (len > 128) {
        heap_partials.resize(static_cast<size_t>(len));
        partials = heap_partials.data();
    }
    int n = 0;
    for (int idx = 0; idx < len; ++idx) {
        double x = values[idx];
        if (!std::isfinite(x)) return ERR_FSUM_OVERFLOW;
        int i = 0;
        for (int j = 0; j < n; ++j) {
            double y = partials[j];
            if (std::fabs(x) < std::fabs(y)) {
                double tmp = x;
                x = y;
                y = tmp;
            }
            double hi = x + y;
            if (!std::isfinite(hi)) return ERR_FSUM_OVERFLOW;
            double lo = y - (hi - x);
            if (lo != 0.0) {
                partials[i++] = lo;
            }
            x = hi;
        }
        partials[i] = x;
        n = i + 1;
    }
    double hi = 0.0;
    if (n > 0) {
        hi = partials[--n];
        double lo = 0.0;
        while (n > 0) {
            double x = hi;
            double y = partials[--n];
            hi = x + y;
            lo = y - (hi - x);
            if (lo != 0.0) break;
        }
        if (n > 0 && ((lo < 0.0 && partials[n - 1] < 0.0) ||
                      (lo > 0.0 && partials[n - 1] > 0.0))) {
            double y = lo * 2.0;
            double x = hi + y;
            if (y == x - hi) hi = x;
        }
    }
    out = hi;
    return ERR_OK;
}

// Stirling series remainder: lgamma(m) - ((m - 0.5)*log(m) - m + 0.5*log(2*pi)) for m >= 10
inline double stirling_rem(double m) {
    const double r = 1.0 / m;
    const double r2 = r * r;
    return r * (1.0 / 12.0 + r2 * (-1.0 / 360.0 + r2 * (1.0 / 1260.0 +
           r2 * (-1.0 / 1680.0 + r2 * (1.0 / 1188.0 - r2 * (691.0 / 360360.0))))));
}

// Cancellation-free log(1 + t) - t for |t| < 0.25
inline double log1p_minus_x(double t) {
    if (std::fabs(t) >= 0.25) {
        return std::log1p(t) - t;
    }
    double s = 0.0;
    double tk = t * t;
    for (int k = 2; k <= 26; ++k) {
        s += (k % 2 == 0) ? (-tk / static_cast<double>(k)) : (tk / static_cast<double>(k));
        tk *= t;
    }
    return s;
}

// Regularized incomplete beta I_x(a, b) via Lentz continued fraction in long double (80-bit on x86_64)
inline long double betacf_ld(long double a, long double b, long double x) {
    constexpr int MAXIT = 600;
    constexpr long double EPS = 1e-19L;
    constexpr long double FPMIN = 1e-300L;
    long double qab = a + b;
    long double qap = a + 1.0L;
    long double qam = a - 1.0L;
    long double c = 1.0L;
    long double d = 1.0L - qab * x / qap;
    if (std::fabsl(d) < FPMIN) d = FPMIN;
    d = 1.0L / d;
    long double h = d;
    for (int m = 1; m <= MAXIT; ++m) {
        int m2 = 2 * m;
        long double ml = static_cast<long double>(m);
        long double m2l = static_cast<long double>(m2);
        long double aa = ml * (b - ml) * x / ((qam + m2l) * (a + m2l));
        d = 1.0L + aa * d;
        if (std::fabsl(d) < FPMIN) d = FPMIN;
        c = 1.0L + aa / c;
        if (std::fabsl(c) < FPMIN) c = FPMIN;
        d = 1.0L / d;
        h *= d * c;
        aa = -(a + ml) * (qab + ml) * x / ((a + m2l) * (qap + m2l));
        d = 1.0L + aa * d;
        if (std::fabsl(d) < FPMIN) d = FPMIN;
        c = 1.0L + aa / c;
        if (std::fabsl(c) < FPMIN) c = FPMIN;
        d = 1.0L / d;
        long double del = d * c;
        h *= del;
        if (std::fabsl(del - 1.0L) <= EPS) break;
    }
    return h;
}

inline long double stirling_rem_ld(long double m) {
    const long double r = 1.0L / m;
    const long double r2 = r * r;
    return r * (1.0L / 12.0L + r2 * (-1.0L / 360.0L + r2 * (1.0L / 1260.0L +
           r2 * (-1.0L / 1680.0L + r2 * (1.0L / 1188.0L - r2 * (691.0L / 360360.0L))))));
}

inline long double log1p_minus_x_ld(long double t) {
    if (std::fabsl(t) >= 0.25L) return std::log1pl(t) - t;
    long double s = 0.0L;
    long double tk = t * t;
    for (int k = 2; k <= 30; ++k) {
        s += (k % 2 == 0) ? (-tk / static_cast<long double>(k)) : (tk / static_cast<long double>(k));
        tk *= t;
    }
    return s;
}

inline long double log_beta_inv_half_ld(long double a) {
    constexpr long double kLogSqrtPi = 0.572364942924700087071713675676529356L;
    if (a >= 10.0L) {
        return 0.5L * std::logl(a) + a * log1p_minus_x_ld(0.5L / a)
               + stirling_rem_ld(a + 0.5L) - stirling_rem_ld(a) - kLogSqrtPi;
    }
    return std::lgammal(a + 0.5L) - std::lgammal(a) - kLogSqrtPi;
}

inline long double betainc_half_ld(long double a, long double x, long double omx) {
    if (x <= 0.0L) return 0.0L;
    if (x >= 1.0L) return 1.0L;
    long double log_x = (omx < 0.5L) ? std::log1pl(-omx) : std::logl(x);
    long double log_omx = (omx < 0.5L) ? std::logl(omx) : std::log1pl(-x);
    long double bt = std::expl(log_beta_inv_half_ld(a) + a * log_x + 0.5L * log_omx);
    if (x < (a + 1.0L) / (a + 2.5L)) {
        return bt * betacf_ld(a, 0.5L, x) / a;
    } else {
        return 1.0L - bt * betacf_ld(0.5L, a, omx) / 0.5L;
    }
}

// Forward declaration for qt_0975
inline double nct_sf(double c, double df, double nc);

// Student-t 0.975 quantile (upper 0.025 tail) computed in long double -> exact to 0.5 ULP in double
inline double qt_0975(double df_in) {
    if (!std::isfinite(df_in) || df_in <= 0.0) return NAN;
    const long double df = static_cast<long double>(df_in);
    constexpr long double z = 1.95996398454005423552L;
    long double t;
    if (df >= 2.0L) {
        long double z2 = z * z;
        long double z3 = z2 * z;
        long double z5 = z3 * z2;
        long double z7 = z5 * z2;
        t = z + (z3 + z) / (4.0L * df) +
            (5.0L * z5 + 16.0L * z3 + 3.0L * z) / (96.0L * df * df) +
            (3.0L * z7 + 19.0L * z5 + 17.0L * z3 - 15.0L * z) / (384.0L * df * df * df);
    } else {
        t = 12.706204736432095L / std::powl(df, 1.5L);
    }
    const long double half_df = 0.5L * df;
    const long double log_c = log_beta_inv_half_ld(half_df) - 0.5L * std::logl(df);
    if (df >= 20.0L) {
        // Use cancellation-free nct_sf(t, df, 0.0) in Newton iterations (converges in 2-3 steps to < 2e-16)
        double td = static_cast<double>(t);
        double dfd = df_in;
        double log_cd = static_cast<double>(log_c);
        for (int iter = 0; iter < 15; ++iter) {
            double sf = nct_sf(td, dfd, 0.0);
            double f = sf - 0.025;
            double pdf = std::exp(log_cd - 0.5 * (dfd + 1.0) * std::log1p((td * td) / dfd));
            if (pdf <= 0.0 || !std::isfinite(pdf)) break;
            double dt = f / pdf;
            double t_new = td + dt;
            if (t_new <= 0.0) t_new = 0.5 * td;
            td = t_new;
            if (std::fabs(dt) <= 2e-16 * td) break;
        }
        return td;
    }
    for (int iter = 0; iter < 40; ++iter) {
        long double t2 = t * t;
        long double denom = df + t2;
        long double x = df / denom;
        long double omx = t2 / denom;
        long double sf = 0.5L * betainc_half_ld(half_df, x, omx);
        long double f = sf - 0.025L;
        long double pdf = std::expl(log_c - 0.5L * (df + 1.0L) * std::log1pl(t2 / df));
        if (pdf <= 0.0L || !std::isfinite(static_cast<double>(pdf))) break;
        long double dt = f / pdf;
        long double t_new = t + dt;
        if (t_new <= 0.0L) t_new = 0.5L * t;
        t = t_new;
        if (std::fabsl(dt) <= 1e-18L * t) break;
    }
    return static_cast<double>(t);
}

// 32-point Gauss-Legendre nodes and weights on [-1, 1] (symmetric: 16 positive pairs)
constexpr int kGL16 = 16;
constexpr double kGLX[kGL16] = {
    0.048307665687738316234812570441, 0.144471961582796493485186373599,
    0.239287362252137074544603209166, 0.331868602282127649779916805730,
    0.421351276130635345364119436172, 0.506899908932229390023747474378,
    0.587715757240762329040745476402, 0.663044266930215200975115168663,
    0.732182118740289680387426665091, 0.794483795967942406963097298970,
    0.849367613732569970133693004968, 0.896321155766052123965307243719,
    0.934906075937739689170919134835, 0.964762255587506430773811928118,
    0.985611511545268335400175044631, 0.997263861849481563544981128665
};
constexpr double kGLW[kGL16] = {
    0.096540088514727800565264702287, 0.095638720079274859419082002204,
    0.093844399080804565639180237668, 0.091173878695763884712868577111,
    0.087652093004403811142771462752, 0.083311924226946755222199074604,
    0.078193895787070306471740918828, 0.072345794108848506225399356478,
    0.065822222776361846837650063707, 0.058684093478535547145283637300,
    0.050998059262376176196163244690, 0.042835898022226680656878646606,
    0.034273862913021433102687732252, 0.025392065309262059455752589789,
    0.016274394730905670605170562206, 0.007018610009470096600407063739
};

// Integrate P(T(df, nc) > c) = \int_0^\infty Phi(nc - c*u) * h_df(u) du
// where u = sqrt(v / df), v ~ chi2(df).
// Uses Stirling-remainder cancellation-free log_h for df >= 20 and fixed 6-panel x 32-pt GL.
inline double nct_sf(double c, double df, double nc) {
    if (!std::isfinite(c) || !std::isfinite(df) || !std::isfinite(nc) || df <= 0.0) {
        return NAN;
    }
    const double half_df = 0.5 * df;
    const bool use_stirling = (half_df >= 10.0);
    constexpr double kLog2 = 0.693147180559945309417232121458176568;
    constexpr double kHalfLog2Pi = 0.918938533204672741780329736405617640;
    const double log_c_norm = use_stirling
        ? (kLog2 + 0.5 * std::log(half_df) - kHalfLog2Pi - stirling_rem(half_df))
        : (kLog2 + half_df * std::log(half_df) - std::lgamma(half_df));

    // Peak of h_df(u) is at u0 = sqrt(max(0, (df - 1) / df)), std ~ 1 / sqrt(2 * df)
    const double u0 = (df > 1.0) ? std::sqrt((df - 1.0) / df) : 0.0;
    const double sig = 1.0 / std::sqrt(2.0 * df);
    const double u_lo = std::max(0.0, u0 - 12.0 * sig);
    const double u_hi = u0 + 13.0 * sig;

    auto eval_integrand = [&](double u) -> double {
        if (u <= 0.0) return 0.0;
        double log_h;
        if (use_stirling) {
            double t = u - 1.0;
            log_h = log_c_norm + half_df * (2.0 * log1p_minus_x(t) - t * t) - std::log1p(t);
        } else {
            log_h = log_c_norm + (df - 1.0) * std::log(u) - half_df * u * u;
        }
        if (log_h < -745.0) return 0.0;
        double h = std::exp(log_h);
        double phi = pnorm(nc - c * u);
        return phi * h;
    };

    constexpr int kPanels = 6;
    const double du = (u_hi - u_lo) / static_cast<double>(kPanels);
    double total = 0.0;
    for (int s = 0; s < kPanels; ++s) {
        double a = u_lo + static_cast<double>(s) * du;
        double b = (s == kPanels - 1) ? u_hi : (u_lo + static_cast<double>(s + 1) * du);
        double mid = 0.5 * (a + b);
        double half = 0.5 * (b - a);
        double sub = 0.0;
        for (int i = 0; i < kGL16; ++i) {
            double dx = half * kGLX[i];
            sub += kGLW[i] * (eval_integrand(mid - dx) + eval_integrand(mid + dx));
        }
        total += half * sub;
    }
    if (total < 0.0) total = 0.0;
    if (total > 1.0) total = 1.0;
    return total;
}

// Compute baseline (mean, variance) for one group (alpha = 0)
inline int baseline_moments_group(
    int J, int n_thresh,
    const double* lam, const double* tau, const double* theta,
    double& out_mean, double& out_var,
    std::vector<double>& mu_out
) {
    const GHTable& tbl = get_gh_table();
    if (!tbl.loaded) return ERR_NOT_INITIALIZED;

    mu_out.assign(static_cast<size_t>(J), 0.0);
    std::vector<double> variances(static_cast<size_t>(J), 0.0);
    std::vector<double> sqrt_theta(static_cast<size_t>(J), 0.0);

#ifdef ORDINVRISK_USE_RMATH
    long double total_mean_ld = 0.0L;
    long double sum_var_diag_ld = 0.0L;
    for (int j = 0; j < J; ++j) {
        double sd = std::sqrt(lam[j] * lam[j] + theta[j]);
        sqrt_theta[j] = std::sqrt(theta[j]);
        long double mj_ld = 0.0L;
        double ey2 = 0.0;
        const double* tj = tau + j * n_thresh;
        for (int k = 0; k < n_thresh; ++k) {
            double ab = pnorm(-tj[k] / sd);
            mj_ld += static_cast<long double>(ab);
            ey2 += static_cast<double>(2 * k + 1) * ab;
        }
        double mj = static_cast<double>(mj_ld);
        mu_out[j] = mj;
        variances[j] = ey2 - mj * mj;
        total_mean_ld += static_cast<long double>(mj);
        sum_var_diag_ld += static_cast<long double>(variances[j]);
    }
    double total_mean = static_cast<double>(total_mean_ld);
    double sum_var_diag = static_cast<double>(sum_var_diag_ld);
#else
    double total_mean = 0.0;
    double sum_var_diag = 0.0;
    for (int j = 0; j < J; ++j) {
        double sd = std::sqrt(lam[j] * lam[j] + theta[j]);
        sqrt_theta[j] = std::sqrt(theta[j]);
        double mj = 0.0;
        double ey2 = 0.0;
        const double* tj = tau + j * n_thresh;
        for (int k = 0; k < n_thresh; ++k) {
            double ab = pnorm(-tj[k] / sd);
            mj += ab;
            ey2 += static_cast<double>(2 * k + 1) * ab;
        }
        mu_out[j] = mj;
        variances[j] = ey2 - mj * mj;
        total_mean += mj;
        sum_var_diag += variances[j];
    }
#endif

    std::vector<double> prev_cross(static_cast<size_t>(J * J), 0.0);
    double prev_var = 0.0;
    bool has_prev = false;

    std::vector<double> cm_mat(static_cast<size_t>(4096 * J), 0.0);
    std::vector<double> wcm_mat(static_cast<size_t>(4096 * J), 0.0);
    std::vector<double> cross(static_cast<size_t>(J * J), 0.0);

    for (int lvl = 0; lvl < kNumGHLevels; ++lvl) {
        const int n = kGHNodes[lvl];
        const double* gx = tbl.x[lvl].data();
        const double* gw = tbl.w[lvl].data();

        for (int j = 0; j < J; ++j) {
            const double lj = lam[j];
            const double sqt = sqrt_theta[j];
            const double* tj = tau + j * n_thresh;
            double* cm_col = cm_mat.data() + j * n;
            double* wcm_col = wcm_mat.data() + j * n;
            for (int i = 0; i < n; ++i) {
                const double etal = gx[i] * lj;
#ifdef ORDINVRISK_USE_RMATH
                long double s_ld = 0.0L;
                for (int k = 0; k < n_thresh; ++k) {
                    s_ld += static_cast<long double>(pnorm((etal - tj[k]) / sqt));
                }
                double s = static_cast<double>(s_ld);
#else
                double s = 0.0;
                for (int k = 0; k < n_thresh; ++k) {
                    s += pnorm((etal - tj[k]) / sqt);
                }
#endif
                cm_col[i] = s;
                wcm_col[i] = gw[i] * s;
            }
        }
#ifdef ORDINVRISK_USE_RMATH
        // Match R crossprod(cm, q$w * cm) bit-for-bit via Rblas dgemm_
        const char transT = 'T';
        const char transN = 'N';
        const double alpha = 1.0;
        const double beta = 0.0;
        dgemm_(&transT, &transN, &J, &J, &n, &alpha, cm_mat.data(), &n, wcm_mat.data(), &n, &beta, cross.data(), &J);
        long double sum_cov_ld = 0.0L;
        long double sum_diag_cov_ld = 0.0L;
        for (int b = 0; b < J; ++b) {
            for (int a = 0; a < J; ++a) {
                double c_ab = cross[a + b * J] - mu_out[a] * mu_out[b];
                sum_cov_ld += static_cast<long double>(c_ab);
                if (a == b) sum_diag_cov_ld += static_cast<long double>(c_ab);
            }
        }
        double variance = sum_var_diag + static_cast<double>(sum_cov_ld) - static_cast<double>(sum_diag_cov_ld);
#else
        for (int a = 0; a < J; ++a) {
            const double* ca = cm_mat.data() + a * n;
            for (int b = 0; b < J; ++b) {
                const double* wb = wcm_mat.data() + b * n;
                double acc = 0.0;
                for (int i = 0; i < n; ++i) {
                    acc += ca[i] * wb[i];
                }
                cross[a + b * J] = acc;
            }
        }
        double sum_cov = 0.0;
        double sum_diag_cov = 0.0;
        for (int b = 0; b < J; ++b) {
            for (int a = 0; a < J; ++a) {
                double c_ab = cross[a + b * J] - mu_out[a] * mu_out[b];
                sum_cov += c_ab;
                if (a == b) sum_diag_cov += c_ab;
            }
        }
        double variance = sum_var_diag + sum_cov - sum_diag_cov;
#endif

        if (has_prev) {
            double max_diff = std::fabs(variance - prev_var);
            for (int idx = 0; idx < J * J; ++idx) {
                double d = std::fabs(cross[idx] - prev_cross[idx]);
                if (d > max_diff) max_diff = d;
            }
            if (max_diff <= kDoublingTol) {
                out_mean = total_mean;
                out_var = variance;
                return ERR_OK;
            }
        }
        prev_cross = cross;
        prev_var = variance;
        has_prev = true;
    }
    return ERR_GH_NO_CONVERGE;
}

// Compute risk 3rd cumulant k3 for one group (alpha = 0)
inline int risk_k3_group(
    int J, int n_thresh,
    const double* lam, const double* tau, const double* theta,
    const std::vector<double>& center,
    double& out_k3
) {
    const GHTable& tbl = get_gh_table();
    if (!tbl.loaded) return ERR_NOT_INITIALIZED;

    std::vector<double> sqrt_theta(static_cast<size_t>(J), 0.0);
    for (int j = 0; j < J; ++j) {
        sqrt_theta[j] = std::sqrt(theta[j]);
    }

    const int n_cat = n_thresh + 1;
    // Precompute (c - center[j])^k for k=1,2,3
    std::vector<double> d1(static_cast<size_t>(J * n_cat));
    std::vector<double> d2(static_cast<size_t>(J * n_cat));
    std::vector<double> d3(static_cast<size_t>(J * n_cat));
    for (int j = 0; j < J; ++j) {
        const double cj = center[j];
        for (int c = 0; c < n_cat; ++c) {
            double dc = static_cast<double>(c) - cj;
            double dc2 = dc * dc;
            d1[j * n_cat + c] = dc;
            d2[j * n_cat + c] = dc2;
            d3[j * n_cat + c] = dc2 * dc;
        }
    }

    double prev_cur[3] = {0.0, 0.0, 0.0};
    bool has_prev = false;

    std::vector<double> buf1, buf2, buf3;
    std::vector<double> cum(static_cast<size_t>(n_cat + 1), 0.0);

    for (int lvl = 0; lvl < kNumGHLevels; ++lvl) {
        const int n = kGHNodes[lvl];
        const double* gx = tbl.x[lvl].data();
        const double* gw = tbl.w[lvl].data();
        buf1.resize(static_cast<size_t>(n));
        buf2.resize(static_cast<size_t>(n));
        buf3.resize(static_cast<size_t>(n));

        for (int i = 0; i < n; ++i) {
            const double eta = gx[i];
            const double wi = gw[i];
            double M1 = 0.0, M2 = 0.0, M3 = 0.0;

            for (int j = 0; j < J; ++j) {
                const double etal = eta * lam[j];
                const double sqt = sqrt_theta[j];
                const double* tj = tau + j * n_thresh;

                cum[0] = 0.0;
                for (int k = 0; k < n_thresh; ++k) {
                    cum[k + 1] = 1.0 - pnorm((etal - tj[k]) / sqt);
                }
                cum[n_cat] = 1.0;

                const double* dj1 = d1.data() + j * n_cat;
                const double* dj2 = d2.data() + j * n_cat;
                const double* dj3 = d3.data() + j * n_cat;
                double im1 = 0.0, im2 = 0.0, im3 = 0.0;
                for (int c = 0; c < n_cat; ++c) {
                    double pr = cum[c + 1] - cum[c];
                    im1 += pr * dj1[c];
                    im2 += pr * dj2[c];
                    im3 += pr * dj3[c];
                }

                double n1 = M1 + im1;
                double n2 = M2 + 2.0 * M1 * im1 + im2;
                double n3 = M3 + 3.0 * M2 * im1 + 3.0 * M1 * im2 + im3;
                M1 = n1;
                M2 = n2;
                M3 = n3;
            }
            buf1[i] = wi * M1;
            buf2[i] = wi * M2;
            buf3[i] = wi * M3;
        }

        double m1 = 0.0, m2 = 0.0, m3 = 0.0;
        int rc = exact_fsum(buf1.data(), n, m1);
        if (rc != ERR_OK) return rc;
        rc = exact_fsum(buf2.data(), n, m2);
        if (rc != ERR_OK) return rc;
        rc = exact_fsum(buf3.data(), n, m3);
        if (rc != ERR_OK) return rc;

        double cur[3] = {
            m1,
            m2 - m1 * m1,
            m3 - 3.0 * m2 * m1 + 2.0 * m1 * m1 * m1
        };

        if (has_prev) {
            double max_diff = std::max({
                std::fabs(cur[0] - prev_cur[0]),
                std::fabs(cur[1] - prev_cur[1]),
                std::fabs(cur[2] - prev_cur[2])
            });
            if (max_diff <= kDoublingTol) {
                out_k3 = cur[2];
                return ERR_OK;
            }
        }
        prev_cur[0] = cur[0];
        prev_cur[1] = cur[1];
        prev_cur[2] = cur[2];
        has_prev = true;
    }
    return ERR_GH_NO_CONVERGE;
}

// Unified corrected risk kernel for both L part (ordinvrisk 1.1.1) and M part (M1).
// tau_r and tau_f are row-major J x n_thresh arrays.
// psi is focal latent variance (> 0); lam_f_eff = lam_f * sqrt(psi) if psi != 1.
// check_var_min: 1 for R ordinvrisk (vr <= 1e-12 || vf <= 1e-12 -> error),
//                0 for Python (v == 0 -> mf != mr).
inline int eval_corrected_risk(
    int J, int n_thresh,
    const double* lam_r, const double* tau_r, const double* theta_r,
    const double* lam_f, const double* tau_f, const double* theta_f,
    double psi, double nr, double nf,
    int check_var_min,
    double& out_corrected
) {
    out_corrected = NAN;
    if (J < 1 || n_thresh < 1) return ERR_INVALID_INPUT;
    if (!std::isfinite(psi) || psi <= 0.0) return ERR_INVALID_INPUT;
    if (!std::isfinite(nr) || !std::isfinite(nf) || nr < 2.0 || nf < 2.0) return ERR_INVALID_INPUT;

    // Validate parameters (matching validate_params in R and unpack validation in Python)
    for (int j = 0; j < J; ++j) {
        if (!std::isfinite(lam_r[j]) || lam_r[j] <= 0.0) return ERR_INVALID_INPUT;
        if (!std::isfinite(lam_f[j]) || lam_f[j] <= 0.0) return ERR_INVALID_INPUT;
        if (!std::isfinite(theta_r[j]) || theta_r[j] <= 0.0) return ERR_INVALID_INPUT;
        if (!std::isfinite(theta_f[j]) || theta_f[j] <= 0.0) return ERR_INVALID_INPUT;
        const double* tr_j = tau_r + j * n_thresh;
        const double* tf_j = tau_f + j * n_thresh;
        for (int k = 0; k < n_thresh; ++k) {
            if (!std::isfinite(tr_j[k]) || !std::isfinite(tf_j[k])) return ERR_INVALID_INPUT;
            if (k > 0 && (tr_j[k] <= tr_j[k - 1] || tf_j[k] <= tf_j[k - 1])) {
                return ERR_INVALID_INPUT;
            }
        }
    }

    std::vector<double> lam_f_eff(static_cast<size_t>(J));
    if (psi == 1.0) {
        std::memcpy(lam_f_eff.data(), lam_f, static_cast<size_t>(J) * sizeof(double));
    } else {
        double sp = std::sqrt(psi);
        for (int j = 0; j < J; ++j) lam_f_eff[j] = lam_f[j] * sp;
    }

    double mr = 0.0, vr = 0.0, mf = 0.0, vf = 0.0;
    std::vector<double> mu_r, mu_f;
    int rc = baseline_moments_group(J, n_thresh, lam_r, tau_r, theta_r, mr, vr, mu_r);
    if (rc != ERR_OK) return rc;
    rc = baseline_moments_group(J, n_thresh, lam_f_eff.data(), tau_f, theta_f, mf, vf, mu_f);
    if (rc != ERR_OK) return rc;

    if (check_var_min) {
        if (!std::isfinite(vr) || !std::isfinite(vf) || vr <= kVarMin || vf <= kVarMin) {
            return ERR_NONPOSITIVE_VAR;
        }
    }

    double kr = 0.0, kf = 0.0;
    rc = risk_k3_group(J, n_thresh, lam_r, tau_r, theta_r, mu_r, kr);
    if (rc != ERR_OK) return rc;
    rc = risk_k3_group(J, n_thresh, lam_f_eff.data(), tau_f, theta_f, mu_f, kf);
    if (rc != ERR_OK) return rc;

    double se2 = vr / nr + vf / nf;
    if (!check_var_min && se2 == 0.0) {
        out_corrected = (mf != mr) ? 1.0 : 0.0;
        return ERR_OK;
    }
    if (!std::isfinite(se2) || se2 <= 0.0) return ERR_NONPOSITIVE_VAR;

    double vr_nr = vr / nr;
    double vf_nf = vf / nf;
    double df = (se2 * se2) / ((vr_nr * vr_nr) / (nr - 1.0) + (vf_nf * vf_nf) / (nf - 1.0));
    double nc = (mf - mr) / std::sqrt(se2);
#ifdef ORDINVRISK_USE_RMATH
    double critical = Rf_qt(0.975, df, 1, 0);
    double upper0 = Rf_pnt(critical, df, nc, 0, 0);
    if (!std::isfinite(upper0) || upper0 < 0.0 || upper0 > 1.0) {
        upper0 = nct_sf(critical, df, nc);
    }
    double lower0 = Rf_pnt(critical, df, -nc, 0, 0);
    if (!std::isfinite(lower0) || lower0 < 0.0 || lower0 > 1.0) {
        lower0 = nct_sf(critical, df, -nc);
    }
#else
    double critical = qt_0975(df);
    double upper0 = nct_sf(critical, df, nc);
    double lower0 = nct_sf(critical, df, -nc);
#endif

    double a = (kf / (nf * nf) - kr / (nr * nr)) / (se2 * std::sqrt(se2));
    auto corr_term = [&](double x) -> double {
        double z = x - nc;
        return a * (1.0 - z * z + 3.0 * x * z) * dnorm(z) / 6.0;
    };
    double raw_u = upper0 - corr_term(critical);
    double raw_l = lower0 + corr_term(-critical);
    double u = std::min(1.0, std::max(0.0, raw_u));
    double l = std::min(1.0, std::max(0.0, raw_l));
    double corrected = std::min(1.0, u + l);

    if (!std::isfinite(corrected) || !std::isfinite(u) || !std::isfinite(l) || !std::isfinite(a)) {
        return ERR_NONFINITE_RESULT;
    }
    out_corrected = corrected;
    return ERR_OK;
}

} // namespace ordinvrisk_core

#endif // ORDINVRISK_RISK_CORE_HPP
