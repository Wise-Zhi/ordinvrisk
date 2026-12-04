#define ORDINVRISK_USE_RMATH
#include "risk_core.hpp"

#include <R.h>
#include <Rinternals.h>

#ifdef _WIN32
#define EXPORT_API __declspec(dllexport)
#else
#define EXPORT_API
#endif

extern "C" {

EXPORT_API SEXP C_ordinvrisk_init_gh(SEXP s_dir) {
    if (!isString(s_dir) || LENGTH(s_dir) != 1) {
        error("extdata_dir must be a length-1 character vector.");
    }
    const char* dir = CHAR(STRING_ELT(s_dir, 0));
    int rc = ordinvrisk_core::init_gh_tables(dir);
    return ScalarInteger(rc);
}

// Arguments:
// s_lam_r: numeric(J)
// s_tau_r: numeric matrix(J, n_thresh) (column-major in R)
// s_theta_r: numeric(J)
// s_lam_f: numeric(J)
// s_tau_f: numeric matrix(J, n_thresh) (column-major in R)
// s_theta_f: numeric(J)
// s_psi: numeric(1)
// s_nr: numeric(1)
// s_nf: numeric(1)
// Returns: numeric(2) = c(status_code, corrected_risk)
EXPORT_API SEXP C_ordinvrisk_eval_corrected(
    SEXP s_lam_r, SEXP s_tau_r, SEXP s_theta_r,
    SEXP s_lam_f, SEXP s_tau_f, SEXP s_theta_f,
    SEXP s_psi, SEXP s_nr, SEXP s_nf
) {
    int J = LENGTH(s_lam_r);
    SEXP dim_r = getAttrib(s_tau_r, R_DimSymbol);
    if (isNull(dim_r) || LENGTH(dim_r) != 2 || INTEGER(dim_r)[0] != J) {
        SEXP ans = PROTECT(allocVector(REALSXP, 2));
        REAL(ans)[0] = static_cast<double>(ordinvrisk_core::ERR_INVALID_INPUT);
        REAL(ans)[1] = NA_REAL;
        UNPROTECT(1);
        return ans;
    }
    int n_thresh = INTEGER(dim_r)[1];
    if (LENGTH(s_theta_r) != J || LENGTH(s_lam_f) != J || LENGTH(s_theta_f) != J) {
        SEXP ans = PROTECT(allocVector(REALSXP, 2));
        REAL(ans)[0] = static_cast<double>(ordinvrisk_core::ERR_INVALID_INPUT);
        REAL(ans)[1] = NA_REAL;
        UNPROTECT(1);
        return ans;
    }
    SEXP dim_f = getAttrib(s_tau_f, R_DimSymbol);
    if (isNull(dim_f) || LENGTH(dim_f) != 2 || INTEGER(dim_f)[0] != J || INTEGER(dim_f)[1] != n_thresh) {
        SEXP ans = PROTECT(allocVector(REALSXP, 2));
        REAL(ans)[0] = static_cast<double>(ordinvrisk_core::ERR_INVALID_INPUT);
        REAL(ans)[1] = NA_REAL;
        UNPROTECT(1);
        return ans;
    }

    const double* lam_r = REAL(s_lam_r);
    const double* tau_r_cm = REAL(s_tau_r);
    const double* theta_r = REAL(s_theta_r);
    const double* lam_f = REAL(s_lam_f);
    const double* tau_f_cm = REAL(s_tau_f);
    const double* theta_f = REAL(s_theta_f);
    double psi = REAL(s_psi)[0];
    double nr = REAL(s_nr)[0];
    double nf = REAL(s_nf)[0];

    // Convert R column-major tau (J x n_thresh) to row-major
    double stack_tr[128];
    double stack_tf[128];
    std::vector<double> heap_tr, heap_tf;
    double* tau_r_rm = stack_tr;
    double* tau_f_rm = stack_tf;
    int total_tau = J * n_thresh;
    if (total_tau > 128) {
        heap_tr.resize(static_cast<size_t>(total_tau));
        heap_tf.resize(static_cast<size_t>(total_tau));
        tau_r_rm = heap_tr.data();
        tau_f_rm = heap_tf.data();
    }
    for (int j = 0; j < J; ++j) {
        for (int k = 0; k < n_thresh; ++k) {
            tau_r_rm[j * n_thresh + k] = tau_r_cm[j + k * J];
            tau_f_rm[j * n_thresh + k] = tau_f_cm[j + k * J];
        }
    }

    double val = NA_REAL;
    int rc = ordinvrisk_core::eval_corrected_risk(
        J, n_thresh,
        lam_r, tau_r_rm, theta_r,
        lam_f, tau_f_rm, theta_f,
        psi, nr, nf,
        1, // check_var_min = 1 for R ordinvrisk
        val
    );

    SEXP ans = PROTECT(allocVector(REALSXP, 2));
    REAL(ans)[0] = static_cast<double>(rc);
    REAL(ans)[1] = (rc == ordinvrisk_core::ERR_OK) ? val : NA_REAL;
    UNPROTECT(1);
    return ans;
}

} // extern "C"
