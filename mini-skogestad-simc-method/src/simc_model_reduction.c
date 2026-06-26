/**
 * @file simc_model_reduction.c
 * @brief Skogestad half-rule model reduction implementations
 *
 * The half-rule is a systematic engineering method for reducing
 * higher-order process models to FOPDT or SOPDT form suitable for
 * SIMC PID tuning. It is based on the observation that the effective
 * delay of a process can be well approximated by summing the original
 * delay plus half of the smaller time constants.
 *
 * Knowledge: L5 Algorithms
 * Reference: Skogestad (2003), J. Process Control, 13(4), sec 4
 */

#include "simc_model_reduction.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* =========================================================================
 * Helper: Comparison function for qsort (descending order)
 * ========================================================================= */

static int cmp_desc(const void *a, const void *b)
{
    double da = *(const double *)a;
    double db = *(const double *)b;
    if (da > db) return -1;
    if (da < db) return 1;
    return 0;
}

/* =========================================================================
 * L5: Half-Rule for Lag Series
 *
 * Theorem (Half-Rule): For a process consisting of N first-order lags
 * in series plus a pure time delay, the FOPDT approximation:
 *
 *   G(s) ~ k * e^(-theta_eff * s) / (tau_eff * s + 1)
 *
 * where:
 *   tau_eff   = tau_1 + tau_2/2
 *   theta_eff = theta_0 + tau_2/2 + sum(tau_i, i=3..N)
 *             + sum(h/2, sampling) + sum(T_inv, inverse response)
 *
 * provides an excellent approximation of the process dynamics for
 * feedback control design purposes, with errors typically less than
 * 5% in the achieved closed-loop bandwidth.
 *
 * Intuition: The largest time constant tau_1 dominates the slow dynamics
 * and becomes the FOPDT time constant. The second-largest tau_2 is split:
 * half goes to tau_eff (speeding up the dominant lag), half goes to
 * theta_eff (conservatively accounting for the additional phase lag).
 * All smaller lags are lumped into the effective delay since they
 * contribute primarily to phase lag at the crossover frequency.
 *
 * Reference: Skogestad (2003), eqs. 13-14, Theorem 1
 * ========================================================================= */

void simc_half_rule_lag_series(const double *lags, int n_lags,
                                double theta0, double k,
                                simc_fopdt_t *fopdt)
{
    if (lags == NULL || fopdt == NULL || n_lags <= 0) {
        return;
    }

    /* Create a sorted copy (descending) */
    double *sorted = (double *)malloc((size_t)n_lags * sizeof(double));
    if (sorted == NULL) return;

    int i;
    for (i = 0; i < n_lags; i++) {
        sorted[i] = lags[i];
    }
    qsort(sorted, (size_t)n_lags, sizeof(double), cmp_desc);

    double tau_eff, theta_eff;

    if (n_lags == 1) {
        /* Single lag: exact FOPDT */
        tau_eff   = sorted[0];
        theta_eff = theta0;
    } else if (n_lags == 2) {
        /* Two lags: half-rule on second */
        tau_eff   = sorted[0] + sorted[1] / 2.0;
        theta_eff = theta0 + sorted[1] / 2.0;
    } else {
        /* Three or more: standard half-rule */
        tau_eff   = sorted[0] + sorted[1] / 2.0;
        theta_eff = theta0 + sorted[1] / 2.0;
        for (i = 2; i < n_lags; i++) {
            theta_eff += sorted[i];
        }
    }

    fopdt->k     = k;
    fopdt->tau   = tau_eff;
    fopdt->theta = theta_eff;

    free(sorted);
}

/* =========================================================================
 * L5: Half-Rule SOPDT to FOPDT
 *
 * For G(s) = k * e^(-theta*s) / ((tau1*s+1)*(tau2*s+1)),
 * with tau1 >= tau2:
 *
 *   tau_eff   = tau1 + tau2/2
 *   theta_eff = theta + tau2/2
 *
 * Derivation: Direct application of the half-rule with N=2.
 * tau1 is the "dominant" lag, tau2 is the "secondary" lag that
 * is split equally between tau_eff and theta_eff.
 * ========================================================================= */

void simc_half_rule_sopdt_to_fopdt(const simc_sopdt_t *sopdt,
                                    simc_fopdt_t *fopdt)
{
    if (sopdt == NULL || fopdt == NULL) return;

    double tau1 = sopdt->tau1;
    double tau2 = sopdt->tau2;

    /* Ensure tau1 is the larger one */
    if (tau1 < tau2) {
        double tmp = tau1;
        tau1 = tau2;
        tau2 = tmp;
    }

    fopdt->k     = sopdt->k;
    fopdt->tau   = tau1 + tau2 / 2.0;
    fopdt->theta = sopdt->theta + tau2 / 2.0;
}

/* =========================================================================
 * L5: Half-Rule with Inverse Response
 *
 * Inverse response (non-minimum phase) processes have RHP zeros of the
 * form (1 - T_inv * s). These contribute to the effective delay:
 *
 *   theta_eff = theta0 + sum(T_inv_i) + [standard half-rule terms]
 *
 * Rationale: The RHP zero adds phase lag without adding magnitude roll-off,
 * similar to a time delay. The full contribution (not half) is added to
 * theta_eff because the RHP zero's phase effects extend to all frequencies,
 * unlike stable poles whose high-frequency effects are attenuated.
 *
 * Example: A drum boiler level has inverse response due to the
 * "shrink-swell" effect. The RHP zero time constant T_inv can be
 * identified from the initial inverse response and is added to
 * the effective delay for SIMC tuning.
 *
 * Reference: Skogestad (2003), sec 5 (inverse response processes)
 * ========================================================================= */

void simc_half_rule_with_inverse(const double *lags, int n_lags,
                                  const double *inv_response, int n_inv,
                                  double theta0, double k,
                                  simc_fopdt_t *fopdt)
{
    if (fopdt == NULL) return;

    /* First apply standard half-rule to lag terms */
    if (lags != NULL && n_lags > 0) {
        simc_half_rule_lag_series(lags, n_lags, 0.0, k, fopdt);
    } else {
        fopdt->k     = k;
        fopdt->tau   = 1.0;
        fopdt->theta = 0.0;
    }

    /* Add inverse response contributions to delay */
    double theta_inv = 0.0;
    int i;
    for (i = 0; i < n_inv; i++) {
        theta_inv += inv_response[i];
    }

    fopdt->theta = fopdt->theta + theta0 + theta_inv;
}

/* =========================================================================
 * L5: Full Half-Rule (General Model)
 *
 * Handles all model components:
 *   - First-order lags (negative real poles)
 *   - Inverse response terms (RHP zeros)
 *   - Second-order underdamped terms (complex poles)
 *   - Pure time delay
 *
 * For underdamped second-order terms with damping ratio zeta and
 * natural frequency omega_n:
 *   The effective time constant contribution is: tau_eff_i = 2*zeta / omega_n
 *   These are treated like first-order lags in the half-rule.
 *
 * Reference: Skogestad (2003), Table 1, eqs. 15-18
 * ========================================================================= */

void simc_half_rule_full(const double *lags, int n_lags,
                          const double *inv_response, int n_inv,
                          const double *damping_ratios,
                          const double *natural_freqs, int n_2nd,
                          double theta0, double k,
                          simc_fopdt_t *fopdt)
{
    if (fopdt == NULL) return;

    /* Convert underdamped terms to equivalent time constants */
    int n_eq = n_lags + n_2nd;
    double *all_lags = NULL;

    if (n_eq > 0) {
        all_lags = (double *)malloc((size_t)n_eq * sizeof(double));
        if (all_lags == NULL) return;

        int idx = 0;

        /* Copy existing lags */
        int i;
        for (i = 0; i < n_lags; i++) {
            all_lags[idx++] = lags[i];
        }

        /* Convert underdamped terms: tau_eq = 2*zeta/omega_n */
        for (i = 0; i < n_2nd; i++) {
            double zeta = damping_ratios[i];
            double wn = natural_freqs[i];
            if (wn > 0.0 && zeta > 0.0) {
                all_lags[idx++] = 2.0 * zeta / wn;
            }
        }

        n_eq = idx; /* Actual number after skipping invalid entries */
    }

    /* Apply half-rule with inverse response */
    simc_half_rule_with_inverse(all_lags, n_eq, inv_response, n_inv,
                                 theta0, k, fopdt);

    free(all_lags);
}

/* =========================================================================
 * L5: Validation of Model Reduction
 *
 * Checks that the reduced model preserves essential dynamic properties:
 *
 * 1. tau_eff > 0: The dominant pole must remain stable.
 * 2. theta_eff >= 0: The effective delay must be non-negative.
 * 3. The "slowness" ratio tau_eff/(tau_eff + theta_eff) should be
 *    within 20% of the original to ensure the dynamic character
 *    (lag-dominant vs. delay-dominant) is preserved.
 *
 * A large discrepancy in property 3 suggests the half-rule may be
 * inappropriate for the given process (e.g., highly oscillatory
 * or very high-order processes).
 * ========================================================================= */

int simc_validate_model_reduction(double original_dominant_tau,
                                   const simc_fopdt_t *reduced)
{
    if (reduced == NULL) return -1;

    if (reduced->tau <= 0.0) {
        fprintf(stderr, "simc_validate_model_reduction: "
                "effective tau=%g <= 0\n", reduced->tau);
        return -1;
    }

    if (reduced->theta < 0.0) {
        fprintf(stderr, "simc_validate_model_reduction: "
                "effective theta=%g < 0\n", reduced->theta);
        return -1;
    }

    /* Check slowness ratio preservation */
    double original_ratio;
    if (original_dominant_tau > 0.0) {
        original_ratio = original_dominant_tau /
                         (original_dominant_tau + reduced->theta);
    } else {
        original_ratio = 0.5;
    }

    double reduced_ratio = reduced->tau / (reduced->tau + reduced->theta);

    if (fabs(original_ratio - reduced_ratio) > 0.20) {
        fprintf(stderr, "simc_validate_model_reduction: WARNING - "
                "slowness ratio changed significantly (%.3f -> %.3f)\n",
                original_ratio, reduced_ratio);
        /* Not a hard error, but a warning */
    }

    return 0;
}

/* =========================================================================
 * L5: Frequency-Domain FOPDT Fitting
 *
 * Alternative to the half-rule: find FOPDT parameters that best match
 * the frequency response of the original model in the crossover region.
 *
 * Given frequency response data (|G|, arg(G)) at multiple frequencies,
 * find tau and theta that minimize the phase error at frequencies where
 * |G| is near 1 (the crossover region, most critical for control).
 *
 * From the phase equation: arg(G) = -omega*theta - atan(omega*tau)
 *
 * This is a nonlinear least-squares problem. We solve it using a
 * simple grid search over tau, with theta computed by closed-form:
 *   theta = -(arg(G) + atan(omega*tau)) / omega   [for each omega]
 *
 * The best tau minimizes the variance of the theta estimates across
 * the frequency range of interest.
 * ========================================================================= */

int simc_fit_fopdt_freq(double (*original_tf)(double omega,
                          double *mag, double *phase, void *user),
                          void *user, double omega_min, double omega_max,
                          int n_freq, double k, simc_fopdt_t *fopdt)
{
    if (original_tf == NULL || fopdt == NULL || n_freq < 5) {
        return -1;
    }

    /* Evaluate original TF at frequency grid */
    double *omega = (double *)malloc((size_t)n_freq * sizeof(double));
    double *mag   = (double *)malloc((size_t)n_freq * sizeof(double));
    double *phase = (double *)malloc((size_t)n_freq * sizeof(double));

    if (omega == NULL || mag == NULL || phase == NULL) {
        free(omega); free(mag); free(phase);
        return -1;
    }

    double log_min = log10(omega_min);
    double log_max = log10(omega_max);
    double d_log = (log_max - log_min) / (double)(n_freq - 1);

    int i;
    for (i = 0; i < n_freq; i++) {
        omega[i] = pow(10.0, log_min + d_log * i);
        original_tf(omega[i], &mag[i], &phase[i], user);
    }

    /* Grid search for best tau */
    double best_tau = 1.0;
    double best_var = INFINITY;
    double tau_vals[50];
    int n_tau;

    /* Generate tau candidates: log-uniform from omega_min to omega_max */
    n_tau = 50;
    for (i = 0; i < n_tau; i++) {
        tau_vals[i] = pow(10.0, log10(1.0 / omega_max) +
                          (log10(1.0 / omega_min) - log10(1.0 / omega_max))
                          * i / (n_tau - 1));
    }

    /* Also try tau from magnitude roll-off */
    for (i = 0; i < n_tau && i < 50; i++) {
        double tau_test = tau_vals[i];
        double sum_theta = 0.0;
        double sum_theta_sq = 0.0;
        int count = 0;

        int j;
        for (j = 0; j < n_freq; j++) {
            if (omega[j] <= 0.0) continue;

            /* Estimate theta from phase equation */
            double theta_est = -(phase[j] + atan(omega[j] * tau_test)) / omega[j];

            /* Weight by magnitude (emphasis on crossover region) */
            double weight = mag[j] / (1.0 + mag[j]); /* Weight ~ 1 near |G|=1 */

            if (theta_est >= 0.0) {
                sum_theta     += weight * theta_est;
                sum_theta_sq  += weight * theta_est * theta_est;
                count++;
            }
        }

        if (count > 3) {
            double mean_theta = sum_theta / (double)count;
            double var_theta = sum_theta_sq / (double)count - mean_theta * mean_theta;
            if (var_theta < best_var) {
                best_var = var_theta;
                best_tau = tau_test;

                /* Compute average theta */
                double avg_theta = 0.0;
                int cnt2 = 0;
                for (j = 0; j < n_freq; j++) {
                    if (omega[j] <= 0.0) continue;
                    double te = -(phase[j] + atan(omega[j] * best_tau)) / omega[j];
                    if (te >= 0.0) {
                        avg_theta += te;
                        cnt2++;
                    }
                }
                fopdt->theta = (cnt2 > 0) ? avg_theta / cnt2 : 0.0;
            }
        }
    }

    fopdt->k   = k;
    fopdt->tau = best_tau;
    if (fopdt->tau <= 0.0) fopdt->tau = 1.0;

    free(omega); free(mag); free(phase);
    return 0;
}

/* =========================================================================
 * L5: FOPDT to Integrating Process Approximation
 *
 * When tau is very large (tau >> observation time), the FOPDT behaves
 * like an integrating process. The approximation:
 *
 *   k_prime = k / tau
 *   theta_eff = theta
 *
 * This is derived from the limit:
 *   lim(tau -> inf) k * e^(-theta*s) / (tau*s + 1) = (k/tau) * e^(-theta*s) / s
 *
 * The approximation is valid when tau > 10 * (observation_time).
 * For control purposes, tau > 10 / omega_gc suffices.
 *
 * Common in: level control (large tanks), temperature control of
 * large reactors, and any process where the dominant time constant
 * far exceeds the control-relevant time scale.
 * ========================================================================= */

void simc_fopdt_to_integrating(const simc_fopdt_t *fopdt,
                                simc_integ_t *integ)
{
    if (fopdt == NULL || integ == NULL) return;

    if (fopdt->tau <= 0.0) {
        integ->k_prime = 1.0;
        integ->theta   = fopdt->theta;
        return;
    }

    integ->k_prime = fopdt->k / fopdt->tau;
    integ->theta   = fopdt->theta;
}
