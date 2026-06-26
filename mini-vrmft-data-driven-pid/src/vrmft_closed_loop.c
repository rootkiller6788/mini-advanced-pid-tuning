/**
 * mini-vrmft-data-driven-pid -- Closed-Loop VRFT Extensions
 *
 * Implements extensions for VRFT on closed-loop data:
 *   - Closed-loop identification with instrumental variables
 *   - Direct closed-loop VRFT (Campi et al. method)
 *   - Joint input-output closed-loop identification pre-filter
 *
 * Reference:
 *   Van den Hof, P.M.J. (1998) "Closed-loop issues in system identification"
 *   Annual Reviews in Control, 22, 173-186.
 *
 *   Campi, Lecchini, Savaresi (2002), Section 4.
 */

#include "vrmft.h"
#include "vrmft_filter.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* =========================================================================
 * L5: Direct Closed-Loop VRFT
 *
 * When data is collected in closed loop (with a known stabilizing
 * controller C_0), the standard VRFT is biased because u(t) is
 * correlated with the noise through the feedback path.
 *
 * The direct approach uses the known controller C_0 to construct
 * instruments or pre-filters that decorrelate the regressors from
 * the noise.
 *
 * Pre-filter for closed-loop VRFT:
 *   L_cl(z) = S_0(z) * L(z)
 *
 * where S_0(z) = 1 / (1 + G(z)*C_0(z)) is the sensitivity function
 * of the closed-loop system during data collection.
 * ========================================================================= */

/*
 * Compute the sensitivity function for closed-loop pre-filtering.
 *
 * For a known initial controller C_0 and reference model T_d,
 * the sensitivity function is approximated as:
 *   S_0(z) ≈ 1 - T_d(z)
 *
 * This is a reasonable approximation when T_d is close to the
 * achieved closed-loop transfer function.
 *
 * The closed-loop pre-filter is then:
 *   L_cl(z) = (1 - T_d(z)) * L(z)
 *
 * where L(z) is the standard VRFT L-filter.
 */
int vrmft_closed_loop_prefilter(double Ts, double tau_d,
                                double alpha,
                                double *b, double *a) {
    if (!b || !a || Ts <= 0.0 || tau_d <= 0.0) return -1;

    /* T_d(z) = (1-a)*z^{-1} / (1 - a*z^{-1}), a = exp(-Ts/tau_d) */
    double ad = exp(-Ts / tau_d);
    /* Sensitivity S_0 = 1 - T_d, used implicitly in coefficient formulas below */

    /* S_0(z) = 1 - T_d(z) = (1 - z^{-1}) / (1 - a*z^{-1}) */
    /* L(z) = ((1-alpha)/(1-alpha*z^{-1}))^2 */

    /* L_cl(z) = S_0(z) * L(z)
     *         = (1 - z^{-1})/(1 - a*z^{-1}) * (1-alpha)^2/(1-alpha*z^{-1})^2
     *
     * Numerator: (1-alpha)^2 * (1 - z^{-1})
     * Denominator: (1 - a*z^{-1}) * (1 - alpha*z^{-1})^2
     *
     * This is a 2nd-order numerator, 3rd-order denominator filter.
     */

    double gain = 1.0 - alpha;
    double g2 = gain * gain;

    /* Numerator: b0 + b1*z^{-1} + b2*z^{-2} */
    b[0] = g2;
    b[1] = -g2;
    b[2] = 0.0;

    /* Denominator: (1 - a*z^{-1}) * (1 - 2*alpha*z^{-1} + alpha^2*z^{-2}) */
    /* = 1 + (-a - 2*alpha)*z^{-1} + (2*a*alpha + alpha^2)*z^{-2} + (-a*alpha^2)*z^{-3} */
    a[0] = 1.0;
    a[1] = -ad - 2.0 * alpha;
    a[2] = 2.0 * ad * alpha + alpha * alpha;
    a[3] = -ad * alpha * alpha;

    return 0;
}

/* =========================================================================
 * L5: Closed-Loop Instrument Construction
 *
 * For closed-loop data, valid instruments can be constructed from
 * an external reference signal r(t) that was used during the
 * closed-loop experiment.
 *
 * If r(t) is available and uncorrelated with the noise, then
 * delayed versions of r(t) serve as valid instruments:
 *   z_k(t) = r(t - k), k = 1, ..., p
 *
 * This is because r(t) affects u(t) through the controller but
 * is independent of the measurement noise.
 */
int vrmft_closed_loop_iv_from_reference(const double *ref, size_t N,
                                        int n_params, double *Z) {
    if (!ref || !Z || N == 0 || n_params < 1) return -1;

    for (size_t t = 0; t < N; t++) {
        for (int j = 0; j < n_params; j++) {
            int idx = (int)t - j - 1;
            Z[t * n_params + j] = (idx >= 0) ? ref[idx] : 0.0;
        }
    }
    return 0;
}

/* =========================================================================
 * L8: Two-Stage VRFT for Closed-Loop Data
 *
 * Stage 1: Estimate a non-parametric model of the sensitivity function
 *          from the closed-loop data.
 * Stage 2: Use the estimated sensitivity to pre-filter the data for VRFT.
 *
 * This two-stage approach was proposed as an alternative to IV methods
 * for closed-loop identification (Van den Hof & Schrama, 1993).
 *
 * For VRFT, the two-stage approach reduces to:
 *   1. Estimate y_hat = T_d(z) * y(t)  (the noise-free output)
 *   2. Use y_hat instead of y in the VRFT regression
 *
 * This removes the noise contribution from the regressors without
 * requiring an IV matrix.
 */
int vrmft_closed_loop_two_stage(const VRMFTDataset *data,
                                const VRMFTConfig  *config,
                                double *y_hat) {
    if (!data || !config || !y_hat || data->N == 0) return -1;

    size_t N = data->N;
    double Ts = (config->Ts > 0.0) ? config->Ts : data->Ts;
    if (Ts <= 0.0) return -1;

    double a = exp(-Ts / config->tau_d);
    double oma = 1.0 - a;

    /* T_d(z)*y(t): noise-free output estimate */
    y_hat[0] = 0.0;
    for (size_t t = 1; t < N; t++) {
        y_hat[t] = a * y_hat[t-1] + oma * data->y[t-1];
    }

    return 0;
}