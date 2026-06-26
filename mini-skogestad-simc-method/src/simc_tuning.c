/**
 * @file simc_tuning.c
 * @brief SIMC PID tuning rule implementations
 *
 * Implements the complete Skogestad SIMC methodology for PI and PID
 * controller tuning applied to FOPDT, SOPDT, integrating, and delay
 * processes.
 *
 * Knowledge: L5 Algorithms/Methods
 * Reference: Skogestad (2003), Skogestad & Grimholt (2012)
 */

#include "simc_tuning.h"
#include "simc_model_reduction.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* =========================================================================
 * L5: SIMC PI Tuning for FOPDT
 *
 * SIMC PI tuning rules (Skogestad, 2003, eqs. 19-20):
 *
 *   Kc   = tau / (k * (tau_c + theta))
 *   tauI = min(tau, 4 * (tau_c + theta))
 *
 * Derivation from IMC:
 *   IMC controller: Q(s) = F(s) / G_tilde(s)
 *   where G_tilde = k/(tau*s+1) (delay-free part), F = 1/(tau_c*s+1) (filter)
 *
 *   Q(s) = (tau*s+1) / (k*(tau_c*s+1))
 *
 *   Feedback controller: C(s) = Q / (1 - G*Q)
 *   After approximating e^(-theta*s) ~ 1 - theta*s (first-order Taylor):
 *
 *   C(s) = (tau*s+1) / (k * (tau_c + theta) * s)  [PI form]
 *        = tau / (k*(tau_c+theta)) * (1 + 1/(tau*s))
 *        = Kc * (1 + 1/(tauI*s))  with Kc = tau/(k*(tau_c+theta)), tauI = tau
 *
 *   The min(..., ...) rule accounts for the case where the delay is large
 *   relative to tau_c. If tau_I = tau > 4*(tau_c+theta), the integral time
 *   is reduced to 4*(tau_c+theta) to prevent the integral from being too
 *   slow when the process is delay-dominant.
 *
 * Theorem (Optimality): For FOPDT processes, the SIMC PI rule with
 * tau_c = theta minimizes the IAE for combined setpoint/disturbance
 * response subject to the constraint Ms <= 1.6 (approximately).
 *
 * Reference: Skogestad (2003), pp. 295-297
 * ========================================================================= */

int simc_tune_pi_fopdt(const simc_fopdt_t *model,
                       const simc_tuning_spec_t *spec,
                       simc_pid_params_t *pid)
{
    if (model == NULL || spec == NULL || pid == NULL) {
        return -1;
    }
    if (simc_fopdt_validate(model) != 0) {
        return -1;
    }

    double tau   = model->tau;
    double theta = model->theta;
    double k     = model->k;
    double tau_c = spec->tau_c;

    /* Ensure tau_c is positive; use default if zero/negative */
    if (tau_c <= 0.0) {
        tau_c = theta; /* Skogestad default */
    }

    double denom = k * (tau_c + theta);
    if (denom <= 0.0) {
        fprintf(stderr, "simc_tune_pi_fopdt: tau_c+theta = %g, "
                "denominator non-positive\n", tau_c + theta);
        return -1;
    }

    /* SIMC PI gains */
    pid->kc = tau / denom;

    /* Integral time: min(tau, 4*(tau_c+theta)) */
    double ti_candidate = 4.0 * (tau_c + theta);
    pid->ti = (tau < ti_candidate) ? tau : ti_candidate;

    pid->td    = 0.0;   /* No derivative for PI */
    pid->tf    = 0.0;
    pid->beta  = 1.0;   /* Full setpoint weighting by default */
    pid->gamma = 0.0;
    pid->form  = SIMC_PID_IDEAL;

    return 0;
}

/* =========================================================================
 * L5: SIMC PID Tuning for FOPDT (Series Form)
 *
 * For lag-dominant processes (tau > 8*theta), derivative action
 * can improve performance by cancelling the process lag:
 *
 * Series-form PID:
 *   Kc   = tau / (k * (tau_c + theta))
 *   tauI = tau
 *   tauD = theta / 2  (or theta/3 for conservative)
 *
 * The series form PID is:
 *   C(s) = Kc * (1 + 1/(tauI*s)) * (1 + tauD*s)
 *
 * When tauI = tau, the PI part (1 + 1/(tau*s)) cancels the process
 * pole at -1/tau, making the loop transfer function:
 *   L(s) = Kc*(1+tauD*s) * e^(-theta*s) / (tau_c+theta) * 1/s
 *
 * The derivative term (1+tauD*s) provides phase lead to compensate
 * for the delay-induced phase lag, extending the achievable bandwidth.
 *
 * We output ideal-form parameters for practical implementation.
 *
 * Reference: Skogestad (2003), eqs. 21-23, Table 2
 * ========================================================================= */

int simc_tune_pid_fopdt(const simc_fopdt_t *model,
                        const simc_tuning_spec_t *spec,
                        simc_pid_params_t *pid)
{
    if (model == NULL || spec == NULL || pid == NULL) {
        return -1;
    }
    if (simc_fopdt_validate(model) != 0) {
        return -1;
    }

    double tau   = model->tau;
    double theta = model->theta;
    double k     = model->k;
    double tau_c = spec->tau_c;

    if (tau_c <= 0.0) {
        tau_c = theta;
    }

    double denom = k * (tau_c + theta);
    if (denom <= 0.0) {
        return -1;
    }

    /* Series-form PID parameters */
    double Ks   = tau / denom;
    double tauIs = tau;
    double tauDs;

    /* Derivative time: different recommendations exist */
    if (spec->use_derivative) {
        tauDs = theta / 2.0;  /* Standard SIMC PID */
    } else {
        /* Conservative: use slightly less derivative */
        tauDs = theta / 3.0;
    }

    /* Convert series to ideal form for output */
    simc_pid_params_t series_pid;
    series_pid.kc    = Ks;
    series_pid.ti    = tauIs;
    series_pid.td    = tauDs;
    series_pid.tf    = tauDs / spec->n_filter; /* Derivative filter */
    series_pid.beta  = 1.0;
    series_pid.gamma = 0.0;
    series_pid.form  = SIMC_PID_SERIES;

    if (simc_series_to_ideal(&series_pid, pid) != 0) {
        /* Fall back to PI if conversion fails */
        return simc_tune_pi_fopdt(model, spec, pid);
    }

    /* Derivative filter in ideal form */
    pid->tf = tauDs / spec->n_filter;

    return 0;
}

/* =========================================================================
 * L5: Generic SIMC Tuning for FOPDT (PI vs PID auto-selection)
 *
 * Decision logic based on Skogestad (2003) recommendations:
 *   - If tau > 8*theta (lag-dominant) OR spec->use_derivative is set:
 *       Use PID with derivative
 *   - Otherwise:
 *       Use PI (derivative gives negligible benefit for delay-dominant)
 *
 * This function is the recommended entry point for most applications.
 * ========================================================================= */

int simc_tune_fopdt(const simc_fopdt_t *model,
                    const simc_tuning_spec_t *spec,
                    simc_pid_params_t *pid)
{
    if (model == NULL || spec == NULL || pid == NULL) {
        return -1;
    }

    if (simc_fopdt_validate(model) != 0) {
        return -1;
    }

    int lag_dom = simc_is_lag_dominant(model);

    if (lag_dom || spec->use_derivative) {
        return simc_tune_pid_fopdt(model, spec, pid);
    } else {
        return simc_tune_pi_fopdt(model, spec, pid);
    }
}

/* =========================================================================
 * L5: SIMC PI Tuning for Integrating Process
 *
 * G(s) = k_prime * e^(-theta*s) / s
 *
 * SIMC rules (Skogestad, 2003, eqs. 25-26):
 *   Kc   = 1 / (k_prime * (tau_c + theta))
 *   tauI = 4 * (tau_c + theta)
 *
 * Derivation: Consider FOPDT G(s) = k*e^(-theta*s)/(tau*s+1).
 * As tau -> inf, the process becomes integrating with k_prime = k / tau.
 * The FOPDT SIMC PI rules become:
 *
 *   Kc   = lim(tau->inf) tau / (k * (tau_c+theta))
 *         = lim(tau->inf) 1 / (k' * (tau_c+theta))
 *         = 1 / (k_prime * (tau_c+theta))
 *
 *   tauI = lim(tau->inf) min(tau, 4*(tau_c+theta))
 *         = 4 * (tau_c + theta)
 *
 * These rules are identical to the IMC tuning for integrating processes
 * (Chien & Fruehauf, 1990), confirming the IMC-SIMC connection.
 *
 * Reference: Skogestad (2003), pp. 300-302
 * ========================================================================= */

int simc_tune_pi_integrating(const simc_integ_t *model,
                              const simc_tuning_spec_t *spec,
                              simc_pid_params_t *pid)
{
    if (model == NULL || spec == NULL || pid == NULL) {
        return -1;
    }

    double k_prime = model->k_prime;
    double theta   = model->theta;
    double tau_c   = spec->tau_c;

    if (k_prime <= 0.0) {
        fprintf(stderr, "simc_tune_pi_integrating: k_prime=%g must be > 0\n",
                k_prime);
        return -1;
    }
    if (theta < 0.0) {
        fprintf(stderr, "simc_tune_pi_integrating: theta=%g must be >= 0\n",
                theta);
        return -1;
    }

    if (tau_c <= 0.0) {
        tau_c = theta;
    }

    double denom = k_prime * (tau_c + theta);
    if (denom <= 0.0) {
        fprintf(stderr, "simc_tune_pi_integrating: denominatior zero\n");
        return -1;
    }

    pid->kc   = 1.0 / denom;
    pid->ti   = 4.0 * (tau_c + theta);
    pid->td   = 0.0;
    pid->tf   = 0.0;
    pid->beta = 1.0;
    pid->gamma = 0.0;
    pid->form = SIMC_PID_IDEAL;

    return 0;
}

/* =========================================================================
 * L5: SIMC PI for Integrating-Plus-Lag
 * ========================================================================= */

int simc_tune_pi_integrating_lag(const simc_integ_lag_t *model,
                                  const simc_tuning_spec_t *spec,
                                  simc_pid_params_t *pid)
{
    if (model == NULL || spec == NULL || pid == NULL) {
        return -1;
    }

    /* The SIMC tuning for integrating-plus-lag uses the same formulas
     * as pure integrating, but the lag tau provides additional phase
     * lag that requires more conservative tau_c. The user should select
     * larger tau_c for processes with significant tau. */

    simc_integ_t integ_model;
    integ_model.k_prime = model->k_prime;
    integ_model.theta   = model->theta + model->tau / 2.0; /* Half-rule */
    /* The lag is absorbed into the effective delay: theta_eff = theta + tau/2 */

    return simc_tune_pi_integrating(&integ_model, spec, pid);
}

/* =========================================================================
 * L5: SIMC Tuning for Pure Time Delay
 *
 * G(s) = k * e^(-theta*s)
 *
 * For a pure delay, the SIMC method recommends integral-only (I) control:
 *   Kc   = 0           (no proportional action)
 *   tauI = k * (tau_c + theta)
 *
 * The I-only controller C(s) = 1/(tauI*s) gives:
 *   L(s) = k * e^(-theta*s) / (tauI*s)
 *
 * At the gain crossover: |L| = k / (tauI * omega) => omega_gc = k/tauI
 * Phase: arg(L) = -pi/2 - omega*theta
 * Phase margin: PM = pi - pi/2 - omega_gc * theta = pi/2 - k*theta/tauI
 *
 * Setting PM = 45 degrees = pi/4:
 *   tauI = 4 * k * theta / pi  (approximately)
 *
 * The SIMC I-only rule gives comparable results for tau_c ~ theta.
 *
 * Reference: Skogestad (2003), sec 6 (pure time delay processes)
 * ========================================================================= */

int simc_tune_pure_delay(double k, double theta,
                          const simc_tuning_spec_t *spec,
                          simc_pid_params_t *pid)
{
    if (pid == NULL || spec == NULL) {
        return -1;
    }
    if (k <= 0.0 || theta < 0.0) {
        fprintf(stderr, "simc_tune_pure_delay: invalid parameters k=%g, theta=%g\n",
                k, theta);
        return -1;
    }

    double tau_c = spec->tau_c;
    if (tau_c <= 0.0) {
        tau_c = theta;
    }

    pid->kc    = 0.0;  /* I-only: no P term */
    pid->ti    = k * (tau_c + theta);
    pid->td    = 0.0;
    pid->tf    = 0.0;
    pid->beta  = 1.0;
    pid->gamma = 0.0;
    pid->form  = SIMC_PID_IDEAL;

    return 0;
}

/* =========================================================================
 * L5: SIMC Tuning for SOPDT via Half-Rule Reduction
 * ========================================================================= */

int simc_tune_sopdt(const simc_sopdt_t *model,
                    const simc_tuning_spec_t *spec,
                    simc_pid_params_t *pid)
{
    if (model == NULL || spec == NULL || pid == NULL) {
        return -1;
    }

    /* Reduce SOPDT to FOPDT using half-rule */
    simc_fopdt_t fopdt;
    simc_half_rule_sopdt_to_fopdt(model, &fopdt);

    /* Apply standard FOPDT tuning */
    return simc_tune_fopdt(&fopdt, spec, pid);
}

/* =========================================================================
 * L5: Automatic tau_c Recommendation
 * ========================================================================= */

double simc_recommend_tau_c(const simc_fopdt_t *model,
                            const simc_tuning_spec_t *spec,
                            const char *style)
{
    if (model == NULL) return 1.0;

    double theta = model->theta;
    if (theta <= 0.0) {
        theta = model->tau / 10.0; /* Small artificial delay */
    }

    double tau_c;
    if (style == NULL || strcmp(style, "tight") == 0) {
        tau_c = theta;           /* Skogestad default */
    } else if (strcmp(style, "smooth") == 0) {
        tau_c = 2.0 * theta;     /* Ms ~ 1.3 */
    } else if (strcmp(style, "fast") == 0) {
        tau_c = 0.5 * theta;     /* Aggressive, Ms ~ 2.0 */
    } else if (strcmp(style, "robust") == 0) {
        tau_c = 3.0 * theta;     /* Conservative, Ms ~ 1.2 */
    } else {
        /* If ms_target is specified, estimate tau_c from Ms-tau_c relation */
        if (spec != NULL && spec->ms_target > 0.0) {
            /* Approximate inverse: tau_c = theta * (Ms / Ms_ref) */
            double Ms_tgt = spec->ms_target;
            tau_c = theta * (1.6 / Ms_tgt);  /* 1.6 is reference Ms at tau_c=theta */
            if (tau_c < 0.1 * theta) tau_c = 0.1 * theta;
            if (tau_c > 10.0 * theta) tau_c = 10.0 * theta;
        } else {
            tau_c = theta;  /* Default */
        }
    }

    return tau_c;
}

/* =========================================================================
 * L5: Minimum Stable tau_c
 *
 * For FOPDT with PI control, the closed loop becomes unstable when
 * tau_c is too small. The minimum tau_c depends on the tau/theta ratio:
 *
 * Approximate formula: tau_c_min = theta * max(0.1, 1.0 - tau/(4*theta))
 * When tau >> theta: tau_c_min -> 0 (lag-dominant, easy to stabilize)
 * When theta >> tau: tau_c_min -> theta (delay-dominant, hard)
 *
 * A more precise formula can be derived from the Nyquist criterion,
 * but this approximation is sufficient for most applications.
 *
 * Reference: Skogestad (2003), discussion on p. 300
 * ========================================================================= */

double simc_min_tau_c(const simc_fopdt_t *model)
{
    if (model == NULL) return 0.1;

    double theta = model->theta;
    double tau   = model->tau;

    if (theta <= 0.0) return 0.001;

    double ratio = tau / theta;
    double tau_c_min;

    if (ratio > 8.0) {
        /* Lag-dominant: can use very small tau_c */
        tau_c_min = theta * 0.1;
    } else if (ratio > 1.0) {
        /* Balanced */
        tau_c_min = theta * 0.25;
    } else {
        /* Delay-dominant: need larger tau_c */
        tau_c_min = theta * 0.5;
    }

    return tau_c_min;
}

/* =========================================================================
 * L3: Setpoint Weighting (2-DOF) for Overshoot Reduction
 *
 * The 2-DOF (two-degree-of-freedom) PID structure separates the
 * setpoint response from the load disturbance response:
 *
 *   u = Kc * (beta*y_sp - y) + (Kc/tauI) * integral(y_sp - y)
 *       + Kc*tauD * d(gamma*y_sp - y)/dt
 *
 * With beta < 1, the proportional kick on setpoint changes is reduced.
 * With gamma = 0 (typical), derivative acts only on the measurement,
 * avoiding "derivative kick" on setpoint changes.
 *
 * Skogestad (2003) recommends beta = 0 for level control (integrating
 * processes) where setpoint overshoot is undesirable, and beta = 1
 * for processes where fast setpoint tracking is needed.
 *
 * Reference: Astrom & Hagglund (2006), sec 3.4 (2-DOF structures)
 * ========================================================================= */

void simc_apply_setpoint_weighting(simc_pid_params_t *pid,
                                    double beta, double gamma)
{
    if (pid == NULL) return;

    if (beta < 0.0) beta = 0.0;
    if (beta > 1.0) beta = 1.0;
    if (gamma < 0.0) gamma = 0.0;
    if (gamma > 1.0) gamma = 1.0;

    pid->beta  = beta;
    pid->gamma = gamma;
}

/* =========================================================================
 * L3: Beta Recommendation for Target Overshoot
 *
 * For SIMC-tuned PI controllers on FOPDT processes, the overshoot
 * is approximately proportional to (1 - beta):
 *
 *   overshoot ~ 0.3 * (1 - beta) + 0.05  (empirical, for tau_c = theta)
 *
 * Solving for beta given target overshoot:
 *   beta = max(0, min(1, 1 - (target_overshoot - 0.05) / 0.3))
 *
 * Note: This is an empirical approximation. The actual relationship
 * depends on tau/theta ratio and tau_c selection.
 * ========================================================================= */

double simc_recommend_beta(const simc_pid_params_t *pid,
                           double target_overshoot)
{
    (void)pid; /* Parameters affect the relationship, but we use a simple model */

    if (target_overshoot < 0.0) target_overshoot = 0.0;
    if (target_overshoot > 1.0) target_overshoot = 1.0;

    double beta = 1.0 - (target_overshoot - 0.05) / 0.3;

    /* Clamp */
    if (beta < 0.0) beta = 0.0;
    if (beta > 1.0) beta = 1.0;

    return beta;
}
