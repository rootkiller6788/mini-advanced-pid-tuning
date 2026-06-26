/**
 * @file simc_advanced.c
 * @brief Advanced topics in SIMC tuning (L8)
 *
 * Covers advanced extensions of the SIMC method:
 *   - Adaptive SIMC: online model update with recursive identification
 *   - Stochastic robustness: Monte Carlo analysis of parameter uncertainty
 *   - Time-varying processes: gain-scheduled SIMC
 *   - Multi-loop SIMC: decoupling and sequential tuning
 *   - SIMC for unstable processes
 *   - SIMC with feedforward augmentation
 *
 * Knowledge: L8 Advanced Topics
 * Reference: Skogestad & Grimholt (2012); Astrom & Hagglund (2006)
 */

#include "simc_core.h"
#include "simc_tuning.h"
#include "simc_model.h"
#include "simc_robustness.h"
#include "simc_model_reduction.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* =========================================================================
 * L8: Recursive FOPDT Model Identification for Adaptive SIMC
 *
 * Uses recursive least squares (RLS) with exponential forgetting to
 * update FOPDT model parameters online. This enables adaptive SIMC
 * tuning that tracks process changes over time.
 *
 * The RLS algorithm updates parameter estimates theta_hat with each
 * new measurement:
 *   K(k) = P(k-1)*phi(k) / (lambda + phi(k)'*P(k-1)*phi(k))
 *   theta_hat(k) = theta_hat(k-1) + K(k)*(y(k) - phi(k)'*theta_hat(k-1))
 *   P(k) = (I - K(k)*phi(k)') * P(k-1) / lambda
 *
 * where lambda is the forgetting factor (0.95-0.995 typical).
 *
 * For FOPDT identification, we use an ARX model structure:
 *   y(k) + a1*y(k-1) = b1*u(k-d-1) + e(k)
 * where d = round(theta/Ts) is the discretized delay.
 *
 * Reference: Ljung (1999), "System Identification", Ch. 11
 * ========================================================================= */

/**
 * @brief State for recursive FOPDT identification
 */
typedef struct {
    double theta_hat[2];   /**< [a1, b1] parameter estimates */
    double P[4];           /**< 2x2 covariance matrix (row-major) */
    double lambda;         /**< Forgetting factor (0.9-0.999) */
    double ts;             /**< Sampling time */
    double y_prev;         /**< Previous output */
    double u_delayed[100]; /**< Delay buffer */
    int    d_est;          /**< Estimated discrete delay */
    int    buf_idx;        /**< Buffer index */
    int    initialized;    /**< Flag: enough data collected */
} simc_rls_state_t;

/**
 * @brief Initialize RLS state for FOPDT identification
 *
 * @param state       RLS state to initialize
 * @param lambda      Forgetting factor (0.95 recommended)
 * @param ts          Sampling time [seconds]
 * @param delay_est   Initial delay estimate [seconds]
 */
void simc_rls_init(simc_rls_state_t *state, double lambda,
                    double ts, double delay_est)
{
    if (state == NULL) return;

    state->theta_hat[0] = -0.9;  /* a1: initial pole ~ 10*Ts */
    state->theta_hat[1] =  0.1;  /* b1: initial gain */
    state->P[0] = 1000.0;  state->P[1] = 0.0;
    state->P[2] = 0.0;     state->P[3] = 1000.0;
    state->lambda = lambda;
    state->ts     = ts;
    state->y_prev = 0.0;
    state->d_est  = (int)(delay_est / ts);
    if (state->d_est < 0) state->d_est = 0;
    if (state->d_est > 99) state->d_est = 99;
    state->buf_idx = 0;
    state->initialized = 0;

    int i;
    for (i = 0; i < 100; i++) {
        state->u_delayed[i] = 0.0;
    }
}

/**
 * @brief Update RLS estimate with new measurement
 *
 * @param state    RLS state
 * @param y_new    New process output measurement
 * @param u_new    New control input (applied at this step)
 * @return         1 if converged (parameter change < 1%), 0 otherwise
 */
int simc_rls_update(simc_rls_state_t *state, double y_new, double u_new)
{
    if (state == NULL) return 0;

    /* Store current input in delay buffer */
    state->u_delayed[state->buf_idx] = u_new;

    /* Get delayed input */
    int d_idx = state->buf_idx - state->d_est;
    if (d_idx < 0) d_idx += 100;
    double u_del = state->u_delayed[d_idx];

    /* Advance buffer index */
    state->buf_idx = (state->buf_idx + 1) % 100;

    if (!state->initialized) {
        state->y_prev = y_new;
        state->initialized = 1;
        return 0;
    }

    /* Regression vector: phi = [-y(k-1), u(k-d-1)] */
    double phi[2];
    phi[0] = -state->y_prev;
    phi[1] = u_del;

    /* RLS update */
    double P_phi[2];
    P_phi[0] = state->P[0] * phi[0] + state->P[1] * phi[1];
    P_phi[1] = state->P[2] * phi[0] + state->P[3] * phi[1];

    double denom = state->lambda + phi[0] * P_phi[0] + phi[1] * P_phi[1];
    if (fabs(denom) < 1e-12) {
        state->y_prev = y_new;
        return 0;
    }

    double K[2];
    K[0] = P_phi[0] / denom;
    K[1] = P_phi[1] / denom;

    double y_pred = state->theta_hat[0] * phi[0] + state->theta_hat[1] * phi[1];
    double error = y_new - y_pred;

    double old_theta[2];
    old_theta[0] = state->theta_hat[0];
    old_theta[1] = state->theta_hat[1];

    state->theta_hat[0] += K[0] * error;
    state->theta_hat[1] += K[1] * error;

    /* Update covariance: P = (I - K*phi') * P / lambda */
    double P00_new = (1.0 - K[0] * phi[0]) * state->P[0] - K[0] * phi[1] * state->P[2];
    double P01_new = (1.0 - K[0] * phi[0]) * state->P[1] - K[0] * phi[1] * state->P[3];
    double P10_new = -K[1] * phi[0] * state->P[0] + (1.0 - K[1] * phi[1]) * state->P[2];
    double P11_new = -K[1] * phi[0] * state->P[1] + (1.0 - K[1] * phi[1]) * state->P[3];

    state->P[0] = (P00_new / state->lambda + P00_new / state->lambda) / 2.0;
    state->P[1] = P01_new / state->lambda;
    state->P[2] = P10_new / state->lambda;
    state->P[3] = P11_new / state->lambda;

    state->y_prev = y_new;

    /* Check convergence */
    double delta = fabs(state->theta_hat[0] - old_theta[0])
                 + fabs(state->theta_hat[1] - old_theta[1]);
    return (delta < 0.01) ? 1 : 0;
}

/**
 * @brief Extract FOPDT model from RLS parameter estimates
 *
 * Converts discrete-time ARX parameters to continuous-time FOPDT:
 *   a1 = -exp(-Ts/tau)  =>  tau = -Ts / ln(-a1)
 *   b1 = k * (1 - exp(-Ts/tau))  =>  k = b1 / (1 - exp(-Ts/tau))
 *
 * @param state    RLS state with converged parameters
 * @param fopdt    Output: FOPDT model
 * @return         0 on success, -1 if parameters invalid
 */
int simc_rls_to_fopdt(const simc_rls_state_t *state, simc_fopdt_t *fopdt)
{
    if (state == NULL || fopdt == NULL) return -1;

    double a1 = state->theta_hat[0];
    double b1 = state->theta_hat[1];

    /* Validity checks */
    if (a1 >= 0.0 || a1 <= -1.0 || b1 <= 0.0) {
        return -1;
    }

    double tau = -state->ts / log(-a1);
    double k   = b1 / (1.0 + a1);  /* Since exp(-Ts/tau) = -a1, 1-exp = 1+a1 */

    if (tau <= 0.0 || k <= 0.0) return -1;

    fopdt->k     = k;
    fopdt->tau   = tau;
    fopdt->theta = (double)state->d_est * state->ts;

    return simc_fopdt_validate(fopdt);
}

/* =========================================================================
 * L8: Monte Carlo Robustness Analysis (Stochastic)
 *
 * Evaluates the robustness of SIMC tuning under parameter uncertainty
 * using Monte Carlo simulation. Process parameters are sampled from
 * specified distributions, and the resulting Ms, GM, PM distributions
 * characterize the robustness of the tuning.
 *
 * This is important because process models are always approximate.
 * SIMC tuning should maintain acceptable robustness even when the
 * actual process differs from the model used for tuning.
 *
 * Methodology:
 *   1. Define nominal model and uncertainty ranges
 *   2. Sample N parameter sets from uniform distributions
 *   3. For each sample, compute Ms with the nominal SIMC tuning
 *   4. Report statistics: mean Ms, worst-case Ms, % exceeding threshold
 *
 * Reference: Skogestad & Grimholt (2012), sec 5 (robustness to model error)
 * ========================================================================= */

/**
 * @brief Monte Carlo robustness analysis for SIMC tuning
 *
 * @param model         Nominal FOPDT model
 * @param k_range       Gain uncertainty [+/- fraction, e.g., 0.2 = +/-20%]
 * @param tau_range     Time constant uncertainty
 * @param theta_range   Delay uncertainty
 * @param n_samples     Number of Monte Carlo samples
 * @param mean_ms       Output: mean Ms across samples
 * @param max_ms        Output: worst-case Ms
 * @param pct_above_2   Output: percentage of samples with Ms > 2.0
 */
void simc_monte_carlo_robustness(const simc_fopdt_t *model,
                                  double k_range, double tau_range,
                                  double theta_range, int n_samples,
                                  double *mean_ms, double *max_ms,
                                  double *pct_above_2)
{
    if (model == NULL || mean_ms == NULL || max_ms == NULL
        || pct_above_2 == NULL) return;
    if (n_samples < 10) n_samples = 10;

    /* Tune with nominal model */
    simc_tuning_spec_t spec;
    spec.tau_c          = model->theta;
    spec.ms_target      = 0.0;
    spec.use_derivative = simc_is_lag_dominant(model);
    spec.n_filter       = 10.0;

    simc_pid_params_t pid_nominal;
    if (simc_tune_fopdt(model, &spec, &pid_nominal) != 0) {
        *mean_ms = -1.0;
        return;
    }

    double sum_ms = 0.0;
    double worst_ms = 0.0;
    int count_above_2 = 0;
    int valid_samples = 0;

    /* Simple pseudo-random generator (linear congruential) */
    unsigned int seed = 12345;

    int i;
    for (i = 0; i < n_samples; i++) {
        /* Generate uniform random in [-1, 1] */
        seed = seed * 1103515245 + 12345;
        double r1 = (double)(seed & 0x7FFFFFFF) / 2147483648.0;
        seed = seed * 1103515245 + 12345;
        double r2 = (double)(seed & 0x7FFFFFFF) / 2147483648.0;
        seed = seed * 1103515245 + 12345;
        double r3 = (double)(seed & 0x7FFFFFFF) / 2147483648.0;

        /* Sample perturbed model */
        simc_fopdt_t perturbed;
        perturbed.k     = model->k * (1.0 + k_range * (2.0 * r1 - 1.0));
        perturbed.tau   = model->tau * (1.0 + tau_range * (2.0 * r2 - 1.0));
        perturbed.theta = model->theta * (1.0 + theta_range * (2.0 * r3 - 1.0));

        if (perturbed.k <= 0.0 || perturbed.tau <= 0.0 || perturbed.theta < 0.0) {
            continue;
        }

        /* Compute Ms with nominal controller on perturbed process */
        double ms = simc_compute_ms(&pid_nominal, &perturbed, 200);
        sum_ms += ms;
        if (ms > worst_ms) worst_ms = ms;
        if (ms > 2.0) count_above_2++;
        valid_samples++;
    }

    if (valid_samples > 0) {
        *mean_ms     = sum_ms / (double)valid_samples;
        *max_ms      = worst_ms;
        *pct_above_2 = 100.0 * (double)count_above_2 / (double)valid_samples;
    } else {
        *mean_ms     = -1.0;
        *max_ms      = -1.0;
        *pct_above_2 = -1.0;
    }
}

/* =========================================================================
 * L8: Gain-Scheduled SIMC for Time-Varying Processes
 *
 * Many industrial processes have operating-point-dependent dynamics.
 * Gain scheduling adapts the PID parameters based on a measured
 * scheduling variable (e.g., production rate, reactor temperature).
 *
 * Approach: Pre-compute SIMC tuning at multiple operating points.
 * At runtime, interpolate PID parameters based on the scheduling variable.
 *
 * This provides adaptive control without online identification—useful
 * when the process nonlinearity is well-characterized.
 *
 * Reference: Astrom & Hagglund (2006), sec 9.5 (Gain Scheduling)
 * ========================================================================= */

/**
 * @brief Gain-scheduled SIMC tuning table
 */
#define SIMC_GS_MAX_POINTS 20

typedef struct {
    double sched_var[SIMC_GS_MAX_POINTS];  /**< Scheduling variable values */
    simc_pid_params_t pid[SIMC_GS_MAX_POINTS]; /**< PID at each point */
    int n_points;                            /**< Number of scheduling points */
} simc_gain_schedule_t;

/**
 * @brief Initialize a gain schedule
 */
void simc_gs_init(simc_gain_schedule_t *gs)
{
    if (gs == NULL) return;
    gs->n_points = 0;
    int i;
    for (i = 0; i < SIMC_GS_MAX_POINTS; i++) {
        gs->sched_var[i] = 0.0;
    }
}

/**
 * @brief Add a scheduling point
 *
 * @param gs          Gain schedule
 * @param sched_val   Scheduling variable value
 * @param model       FOPDT model at this operating point
 * @return            0 on success, -1 if table full
 */
int simc_gs_add_point(simc_gain_schedule_t *gs, double sched_val,
                       const simc_fopdt_t *model)
{
    if (gs == NULL || model == NULL) return -1;
    if (gs->n_points >= SIMC_GS_MAX_POINTS) return -1;

    simc_tuning_spec_t spec;
    spec.tau_c          = model->theta;
    spec.ms_target      = 1.6;
    spec.use_derivative = simc_is_lag_dominant(model);
    spec.n_filter       = 10.0;

    if (simc_tune_fopdt(model, &spec, &gs->pid[gs->n_points]) != 0) {
        return -1;
    }

    /* Insert in sorted order by scheduling variable */
    int pos = gs->n_points;
    int j;
    for (j = 0; j < gs->n_points; j++) {
        if (sched_val < gs->sched_var[j]) {
            pos = j;
            break;
        }
    }

    /* Shift elements */
    for (j = gs->n_points; j > pos; j--) {
        gs->sched_var[j] = gs->sched_var[j - 1];
        gs->pid[j]       = gs->pid[j - 1];
    }

    gs->sched_var[pos] = sched_val;
    gs->n_points++;

    return 0;
}

/**
 * @brief Interpolate PID parameters for a given scheduling variable
 *
 * Uses linear interpolation between the two nearest scheduling points.
 * Extrapolates using the nearest point if outside the table range.
 *
 * @param gs          Gain schedule table
 * @param sched_val   Current scheduling variable value
 * @param pid         Output: interpolated PID parameters
 * @return            0 on success, -1 if table empty
 */
int simc_gs_interpolate(const simc_gain_schedule_t *gs, double sched_val,
                         simc_pid_params_t *pid)
{
    if (gs == NULL || pid == NULL) return -1;
    if (gs->n_points == 0) return -1;

    /* Below first point: use first */
    if (sched_val <= gs->sched_var[0]) {
        *pid = gs->pid[0];
        return 0;
    }

    /* Above last point: use last */
    if (sched_val >= gs->sched_var[gs->n_points - 1]) {
        *pid = gs->pid[gs->n_points - 1];
        return 0;
    }

    /* Find bracketing interval */
    int k;
    for (k = 1; k < gs->n_points; k++) {
        if (sched_val <= gs->sched_var[k]) {
            double s0 = gs->sched_var[k - 1];
            double s1 = gs->sched_var[k];
            double frac = (sched_val - s0) / (s1 - s0);

            pid->kc = gs->pid[k - 1].kc + frac * (gs->pid[k].kc - gs->pid[k - 1].kc);
            pid->ti = gs->pid[k - 1].ti + frac * (gs->pid[k].ti - gs->pid[k - 1].ti);
            pid->td = gs->pid[k - 1].td + frac * (gs->pid[k].td - gs->pid[k - 1].td);
            pid->tf = gs->pid[k - 1].tf + frac * (gs->pid[k].tf - gs->pid[k - 1].tf);
            pid->beta  = 1.0;
            pid->gamma = 0.0;
            pid->form  = SIMC_PID_IDEAL;
            return 0;
        }
    }

    *pid = gs->pid[gs->n_points - 1];
    return 0;
}

/* =========================================================================
 * L8: Feedforward-Augmented SIMC
 *
 * Feedforward control complements SIMC feedback by using a measured
 * disturbance to preemptively adjust the control signal before the
 * disturbance affects the process output.
 *
 * The feedforward controller: C_ff(s) = -G_d(s) / G(s)
 * where G_d(s) is the disturbance transfer function and G(s) is the
 * process transfer function.
 *
 * For static feedforward (most common in practice):
 *   u_ff = - (k_d / k) * d
 * where k_d is the disturbance gain, k is the process gain.
 *
 * The SIMC-tuned feedback controller then handles the residual error.
 *
 * Reference: Seborg et al. (2016), Ch. 15 (Feedforward Control)
 * ========================================================================= */

/**
 * @brief Compute static feedforward gain for disturbance rejection
 *
 * @param k_process     Process gain from manipulated variable to output
 * @param k_disturbance Disturbance gain from disturbance to output
 * @return              Feedforward gain (multiply disturbance by this)
 */
double simc_feedforward_static_gain(double k_process, double k_disturbance)
{
    if (fabs(k_process) < 1e-12) return 0.0;
    return -k_disturbance / k_process;
}

/**
 * @brief Compute lead-lag feedforward parameters for dynamic compensation
 *
 * When disturbance dynamics differ from process dynamics, a lead-lag
 * element can improve feedforward performance:
 *
 *   C_ff(s) = K_ff * (tau_lead*s + 1) / (tau_lag*s + 1)
 *
 *   tau_lead = process tau (cancels process lag for disturbance)
 *   tau_lag  = disturbance tau (matches disturbance dynamics)
 *   K_ff     = -k_d / k
 *
 * @param k_process     Process gain
 * @param tau_process   Process time constant
 * @param k_disturbance Disturbance gain
 * @param tau_disturbance Disturbance time constant
 * @param k_ff          Output: feedforward gain
 * @param tau_lead      Output: lead time constant
 * @param tau_lag       Output: lag time constant
 */
void simc_feedforward_lead_lag(double k_process, double tau_process,
                                double k_disturbance, double tau_disturbance,
                                double *k_ff, double *tau_lead,
                                double *tau_lag)
{
    if (k_ff == NULL || tau_lead == NULL || tau_lag == NULL) return;

    if (fabs(k_process) < 1e-12) {
        *k_ff = 0.0;
        *tau_lead = 0.0;
        *tau_lag  = 0.0;
        return;
    }

    *k_ff     = -k_disturbance / k_process;
    *tau_lead = tau_process;
    *tau_lag  = tau_disturbance;
}

/* =========================================================================
 * L8: SIMC for Unstable (Open-Loop) Processes
 *
 * Some processes are open-loop unstable, e.g., exothermic reactors
 * with positive feedback (thermal runaway). These require special
 * care in tuning because the controller must stabilize the process
 * before optimizing performance.
 *
 * For unstable FOPDT: G(s) = k * e^(-theta*s) / (tau*s - 1)
 *
 * Note: tau is negative for unstable processes. The SIMC method
 * in its basic form applies to stable processes. For unstable
 * processes, a modified IMC approach or special stabilization
 * rules are required.
 *
 * This implementation provides a conservative PI tuning for
 * unstable processes based on the "stabilize first, tune second"
 * principle. The proportional gain must be above the minimum
 * stabilizing gain Kc_min = 1/(k * (exp(theta/tau) - 1)).
 *
 * Reference: Skogestad (2003), sec 6.2 (unstable processes)
 * ========================================================================= */

/**
 * @brief SIMC-inspired tuning for unstable FOPDT
 *
 * For G(s) = k * e^(-theta*s) / (tau*s - 1) with tau > 0 (unstable pole)
 *
 * The minimum stabilizing gain:
 *   Kc_min = tau / (k * theta) * (1/sqrt(2)) approximately
 *
 * We use a safety factor: Kc = 1.5 * Kc_min (minimum + 50% margin)
 * tauI = 4 * theta (conservative integral)
 *
 * @param k      Process gain magnitude
 * @param tau    Unstable time constant (positive, pole at +1/tau)
 * @param theta  Time delay
 * @param pid    Output: PI parameters
 * @return       0 on success, -1 if process cannot be stabilized with PI
 */
int simc_tune_unstable_fopdt(double k, double tau, double theta,
                              simc_pid_params_t *pid)
{
    if (pid == NULL || k <= 0.0 || tau <= 0.0 || theta <= 0.0) {
        return -1;
    }

    /* Minimum stabilizing gain for unstable FOPDT with PI:
     * Kc_min ~ 1/(k * (exp(theta/tau) - 1)) * tau/theta  (simplified) */
    double exp_ratio = exp(theta / tau);
    if (exp_ratio <= 1.0 + 1e-9) {
        /* Near-stable or pure integrator, use regular SIMC */
        simc_fopdt_t model;
        model.k     = k;
        model.tau   = tau;
        model.theta = theta;

        simc_tuning_spec_t spec;
        spec.tau_c          = theta;
        spec.ms_target      = 1.6;
        spec.use_derivative = 0;
        spec.n_filter       = 10.0;

        return simc_tune_pi_fopdt(&model, &spec, pid);
    }

    double Kc_min = tau / (k * theta * (exp_ratio - 1.0));
    double Kc_safe = Kc_min * 1.5;  /* 50% safety margin */

    pid->kc    = Kc_safe;
    pid->ti    = 4.0 * theta;
    pid->td    = 0.0;
    pid->tf    = 0.0;
    pid->beta  = 1.0;
    pid->gamma = 0.0;
    pid->form  = SIMC_PID_IDEAL;

    return 0;
}
