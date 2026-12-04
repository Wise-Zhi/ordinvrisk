#include "risk_core.hpp"

#ifdef _WIN32
#define EXPORT_API __declspec(dllexport)
#else
#define EXPORT_API
#endif

extern "C" {

EXPORT_API int ordinvrisk_init_gh(const char* extdata_dir) {
    return ordinvrisk_core::init_gh_tables(extdata_dir);
}

EXPORT_API void ordinvrisk_set_pnorm_fn(double (*fn)(double, int)) {
    ordinvrisk_core::get_external_pnorm() = fn;
}

EXPORT_API int ordinvrisk_eval_corrected(
    int J, int n_thresh,
    const double* lam_r, const double* tau_r, const double* theta_r,
    const double* lam_f, const double* tau_f, const double* theta_f,
    double psi, double nr, double nf,
    int check_var_min,
    double* out_corrected
) {
    if (!out_corrected) return ordinvrisk_core::ERR_INVALID_INPUT;
    double val = NAN;
    int rc = ordinvrisk_core::eval_corrected_risk(
        J, n_thresh,
        lam_r, tau_r, theta_r,
        lam_f, tau_f, theta_f,
        psi, nr, nf,
        check_var_min,
        val
    );
    *out_corrected = val;
    return rc;
}

EXPORT_API double ordinvrisk_qt_0975(double df) {
    return ordinvrisk_core::qt_0975(df);
}

EXPORT_API double ordinvrisk_nct_sf(double c, double df, double nc) {
    return ordinvrisk_core::nct_sf(c, df, nc);
}

} // extern "C"
