/**
 * @file simc_core.c
 * @brief Core SIMC utility function implementations
 *
 * Implements validation, parameter conversion, and basic computation
 * functions for the Skogestad SIMC tuning method.
 *
 * Knowledge: L1 Definitions, L2 Core Concepts
 */

#include "simc_core.h"
#include <stdio.h>
#include <errno.h>
#include <string.h>

/* =========================================================================
 * L1: FOPDT Model Validation
 * ========================================================================= */

int simc_fopdt_validate(const simc_fopdt_t *model)
{
    if (model == NULL) {
        fprintf(stderr, "simc_fopdt_validate: model pointer is NULL\n");
        errno = EINVAL;
        return -1;
    }
    if (model->k <= 0.0) {
        fprintf(stderr, "simc_fopdt_validate: invalid gain k=%g (must be > 0)\n",
                model->k);
        errno = EINVAL;
        return -1;
    }
    if (model->tau <= 0.0) {
        fprintf(stderr, "simc_fopdt_validate: invalid time constant tau=%g "
                "(must be > 0)\n", model->tau);
        errno = EINVAL;
        return -1;
    }
    if (model->theta < 0.0) {
        fprintf(stderr, "simc_fopdt_validate: invalid delay theta=%g "
                "(must be >= 0)\n", model->theta);
        errno = EINVAL;
        return -1;
    }
    return 0;
}

/* =========================================================================
 * L2: Lag-Dominance Check
 *
 * Theorem: For tau > 8*theta, the process dynamics are dominated by the
 * lag rather than the delay. In this regime, derivative action can
 * partially cancel the process pole at s=-1/tau, improving response
 * speed without significant robustness degradation.
 *
 * Proof sketch: The closed-loop bandwidth is limited by theta (through
 * the SIMC rule tau_c = theta). When tau >> theta, the process pole
 * -1/tau is well inside the achievable bandwidth, so it can be cancelled
 * by the controller zero at -1/tauI = -1/tau.
 *
 * Reference: Skogestad (2003), sec 4.2
 * ========================================================================= */

int simc_is_lag_dominant(const simc_fopdt_t *model)
{
    if (model == NULL || model->tau <= 0.0) {
        return 0;
    }
    if (model->theta <= 0.0) {
        /* No delay means infinite lag-dominance ratio */
        return 1;
    }
    return (model->tau > 8.0 * model->theta) ? 1 : 0;
}

/* =========================================================================
 * L2: Normalized Dead Time (Controllability Index)
 *
 * Definition: tau_index = theta / (tau + theta)
 *
 * Properties:
 *   - 0 <= tau_index < 1 for stable FOPDT
 *   - tau_index -> 0: pure lag (trivial to control)
 *   - tau_index -> 1: pure delay (hard to control)
 *   - The difficulty of control increases monotonically with tau_index
 *
 * Industrial classification:
 *   tau_index < 0.3 : Easy (simple feedback adequate)
 *   0.3 <= tau_index < 0.7 : Moderate (PID well-suited)
 *   0.7 <= tau_index < 0.9 : Difficult (may need Smith predictor or MPC)
 *   tau_index >= 0.9 : Very difficult (advanced control required)
 *
 * Reference: Astrom & Hagglund (2006), sec 2.6
 * ========================================================================= */

double simc_normalized_dead_time(const simc_fopdt_t *model)
{
    if (model == NULL) {
        return 0.0;
    }
    double denom = model->tau + model->theta;
    if (denom <= 0.0) {
        return 0.0;
    }
    return model->theta / denom;
}

/* =========================================================================
 * L2: Process Pole Location
 *
 * For FOPDT G(s) = k*e^(-theta*s)/(tau*s+1):
 * The only finite pole is at s = -1/tau.
 *
 * The pole magnitude omega_p = 1/tau is the "corner frequency" of the
 * process: above this frequency, the magnitude rolls off at -20 dB/decade.
 * This determines the achievable closed-loop bandwidth.
 *
 * For stable processes: pole < 0 (left half-plane)
 * For integrating (tau -> inf): pole -> 0 (origin)
 * ========================================================================= */

double simc_process_pole(const simc_fopdt_t *model)
{
    if (model == NULL || model->tau <= 0.0) {
        return 0.0;
    }
    return -1.0 / model->tau;
}

/* =========================================================================
 * L2: Recommended Sampling Time
 *
 * Rule: Ts = min(tau/10, theta/3)
 *
 * Rationale:
 *   - tau/10: ensures ~10 samples within the dominant time constant,
 *     providing adequate resolution of the process dynamics.
 *   - theta/3: ensures ~3 samples within the effective delay, preventing
 *     aliasing of the delay effect in discrete-time control.
 *
 * For very fast processes (small tau, small theta), this may give Ts
 * too small for practical implementation. A lower bound of 1 ms can
 * be enforced at the application level.
 *
 * Reference: Astrom & Wittenmark (1997), "Computer-Controlled Systems",
 *            rule of thumb for PID sampling: Ts <= omega_bw / 10
 * ========================================================================= */

double simc_recommended_sampling_time(const simc_fopdt_t *model)
{
    if (model == NULL) {
        return 0.01; /* Default 10 ms if no model */
    }
    double ts_tau = model->tau / 10.0;
    double ts_theta;
    if (model->theta > 0.0) {
        ts_theta = model->theta / 3.0;
    } else {
        ts_theta = ts_tau; /* No delay: use time-constant criterion */
    }
    return (ts_tau < ts_theta) ? ts_tau : ts_theta;
}

/* =========================================================================
 * L2: Ideal-to-Series PID Conversion
 *
 * Given ideal PID:  C_ideal(s) = Kc*(1 + 1/(tauI*s) + tauD*s)
 *                    = Kc * (tauI*tauD*s^2 + tauI*s + 1) / (tauI*s)
 *
 * The numerator quadratic: Q(s) = tauI*tauD*s^2 + tauI*s + 1
 * Can be factored into two real zeros if discriminant >= 0:
 *   D = tauI^2 - 4*tauI*tauD >= 0  =>  tauI >= 4*tauD
 *
 * With real roots r1, r2:
 *   Q(s) = tauI*tauD*(s + 1/tauIs)*(s + 1/tauDs)
 *   where tauIs = -1/r1, tauDs = -1/r2
 *
 * Solving: tauIs = (tauI + sqrt(D)) / 2
 *          tauDs = (tauI - sqrt(D)) / 2
 *
 * Matching series form: C_series(s) = Ks*(1+1/(tauIs*s))*(1+tauDs*s)
 * Yields: Ks = Kc * tauIs / tauI
 *
 * Reference: Astrom & Hagglund (1995), "PID Controllers", eqs. 3.14-3.17
 * ========================================================================= */

int simc_ideal_to_series(const simc_pid_params_t *ideal,
                         simc_pid_params_t *series)
{
    if (ideal == NULL || series == NULL) {
        return -1;
    }

    double tauI = ideal->ti;
    double tauD = ideal->td;

    /* Check conversion feasibility */
    if (tauI <= 0.0) {
        fprintf(stderr, "simc_ideal_to_series: tauI=%g must be positive\n", tauI);
        return -1;
    }
    if (tauD < 0.0) {
        fprintf(stderr, "simc_ideal_to_series: tauD=%g must be non-negative\n", tauD);
        return -1;
    }

    /* If tauD = 0, it is PI: series = ideal */
    if (tauD == 0.0) {
        *series = *ideal;
        series->form = SIMC_PID_SERIES;
        return 0;
    }

    /* Check discriminant */
    double discriminant = tauI * tauI - 4.0 * tauI * tauD;
    if (discriminant < 0.0) {
        fprintf(stderr, "simc_ideal_to_series: tauI=%g < 4*tauD=%g; "
                "complex zeros, no real series-form PID exists\n",
                tauI, 4.0 * tauD);
        return -1;
    }

    double sqrt_d = sqrt(discriminant);
    double tauIs = (tauI + sqrt_d) / 2.0;
    double tauDs = (tauI - sqrt_d) / 2.0;

    series->kc   = ideal->kc * tauIs / tauI;
    series->ti   = tauIs;
    series->td   = tauDs;
    series->tf   = ideal->tf;   /* Filter preserved */
    series->beta = ideal->beta;
    series->gamma = ideal->gamma;
    series->form = SIMC_PID_SERIES;

    return 0;
}

/* =========================================================================
 * L2: Series-to-Ideal PID Conversion
 *
 * Given series: C_series(s) = Ks*(1+1/(tauIs*s))*(1+tauDs*s)
 *              = Ks * (1 + 1/(tauIs*s)) * (1 + tauDs*s)
 *              = Ks * [1 + tauDs*s + 1/(tauIs*s) + tauDs/tauIs]
 *              = Ks * [(tauIs*s + 1 + tauIs*tauDs*s^2 + tauDs*s)/(tauIs*s)]
 *              = Ks * (tauIs*tauDs*s^2 + (tauIs+tauDs)*s + 1) / (tauIs*s)
 *
 * Equating with ideal: Kc*(tauI*tauD*s^2 + tauI*s + 1)/(tauI*s)
 *
 * Coefficient matching:
 *   Kc / tauI = Ks / tauIs             [1/s coefficient]
 *   Kc = Ks * (tauIs + tauDs) / tauIs  [s coefficient]
 *   Kc*tauD = Ks * tauDs               [s^2 coefficient]
 *
 * Solving:
 *   tauI = tauIs + tauDs
 *   tauD = (tauIs * tauDs) / (tauIs + tauDs)
 *   Kc   = Ks * (tauIs + tauDs) / tauIs
 *
 * This conversion is always valid (real parameters always produce
 * real ideal parameters).
 *
 * Reference: Astrom & Hagglund (1995), eqs. 3.18-3.20
 * ========================================================================= */

int simc_series_to_ideal(const simc_pid_params_t *series,
                         simc_pid_params_t *ideal)
{
    if (series == NULL || ideal == NULL) {
        return -1;
    }

    double tauIs = series->ti;
    double tauDs = series->td;

    if (tauIs <= 0.0) {
        fprintf(stderr, "simc_series_to_ideal: tauIs=%g must be positive\n", tauIs);
        return -1;
    }

    double sum_ti = tauIs + tauDs;
    if (sum_ti <= 0.0) {
        fprintf(stderr, "simc_series_to_ideal: tauIs+tauDs=%g must be positive\n",
                sum_ti);
        return -1;
    }

    ideal->kc    = series->kc * sum_ti / tauIs;
    ideal->ti    = sum_ti;
    ideal->td    = (tauIs * tauDs) / sum_ti;
    ideal->tf    = series->tf;
    ideal->beta  = series->beta;
    ideal->gamma = series->gamma;
    ideal->form  = SIMC_PID_IDEAL;

    return 0;
}
