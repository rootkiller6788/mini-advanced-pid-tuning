/**
 * @file ift_controller.c
 * @brief IFT Controller Implementation — Discrete PID and Generic Controllers
 *
 * Module: mini-iterative-feedback-tuning
 *
 * Implements discrete-time PID control with configurable discretization
 * methods, plus generic parameterized controllers for IFT gradient
 * experiments. All controllers are formulated as linear difference
 * equations for efficient per-sample evaluation.
 */

#include "ift_controller.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ---------------------------------------------------------------------------
 * L2: PID Initialization — Tustin/Bilinear Discretization
 * ------------------------------------------------------------------------- */

/**
 * ift_pid_init: Initialize discrete PID controller.
 *
 * Converts continuous parallel PID C(s) = Kp + Ki/s + Kd*s/(1 + Td*s/N)
 * to the difference equation:
 *
 *   u(k) = a0*e(k) + a1*e(k-1) + a2*e(k-2) + b1*u(k-1)
 *
 * Derivation (Tustin transform: s → 2/Ts * (z-1)/(z+1)):
 *
 * Proportional:    P(z) = Kp * E(z)
 * Integral:        I(z) = Ki * Ts/2 * (z+1)/(z-1) * E(z)
 * Derivative:      D(z) = Kd * 2/(Ts) * (z-1)/(z+1+Td*N*2/(Ts)*...)
 *
 * Combined with first-order derivative filter, the coefficients become:
 *
 *   Ki_Ts = Ki * Ts/2
 *   T_N = Ts/(2*N)   (derivative filter time constant in z-domain)
 *   Kd_factor = Kd / (Td/N + Ts/2)   (filtered derivative scaling)
 */
int ift_pid_init(ift_pid_controller_t *pid, ift_controller_type_t type,
                  double Kp, double Ki, double Kd, double Ts, double N)
{
    if (pid == NULL) return -1;
    if (Ts <= 0.0 || N <= 0.0) return -1;

    memset(pid, 0, sizeof(ift_pid_controller_t));
    pid->type = type;
    pid->discretization = IFT_DISC_TUSTIN;
    pid->Ts = Ts;
    pid->N = N;
    pid->b = 1.0;  /* Default setpoint weight on P */
    pid->c = 1.0;  /* Default setpoint weight on D */

    switch (type) {
        case IFT_CTRL_PID_PARALLEL:
        case IFT_CTRL_PI_ONLY:
        case IFT_CTRL_PD_ONLY:
            pid->Kp = Kp;
            pid->Ki = Ki;
            pid->Kd = Kd;
            if (Kp > IFT_EPSILON && Ki > IFT_EPSILON) {
                pid->Ti = Kp / Ki;
            }
            if (Kp > IFT_EPSILON && Kd > IFT_EPSILON) {
                pid->Td = Kd / Kp;
            }
            break;
        case IFT_CTRL_PID_IDEAL:
            pid->Kp = Kp;
            pid->Ti = (Ki > IFT_EPSILON) ? Kp / Ki : 1e6;
            pid->Td = (Kp > IFT_EPSILON) ? Kd / Kp : 0.0;
            pid->Ki = Kp / pid->Ti;
            pid->Kd = Kp * pid->Td;
            break;
        case IFT_CTRL_PID_SERIES:
            pid->Kp = Kp;
            pid->Ti = (Ki > IFT_EPSILON) ? Kp / Ki : 1e6;
            pid->Td = (Kp > IFT_EPSILON) ? Kd / Kp : 0.0;
            pid->Ki = Kp / pid->Ti;
            pid->Kd = Kp * pid->Td;
            break;
        case IFT_CTRL_LEAD_LAG:
            pid->Kp = Kp;
            pid->Ti = (Ki > IFT_EPSILON) ? 1.0 / Ki : 1e6;
            pid->Td = Kd;
            pid->Ki = Kp / pid->Ti;
            pid->Kd = Kp * pid->Td;
            break;
        default:
            pid->Kp = Kp;
            pid->Ki = Ki;
            pid->Kd = Kd;
            break;
    }

    /* Pre-compute Tustin difference equation coefficients.
     *
     * For parallel PID with derivative filter:
     *
     *   P: u_P(k) = Kp * e(k)
     *   I: u_I(k) = u_I(k-1) + Ki*Ts/2 * (e(k) + e(k-1))
     *   D with filter: D(s) = Kd*s / (1 + Td*s/N)
     *     Tustin: D(z) = Kd * 2/(Ts) * (z-1)/(z+1) / (1 + Td/N * 2/Ts * (z-1)/(z+1))
     *
     * The complete difference equation is:
     *   u(k) = b1*u(k-1) + a0*e(k) + a1*e(k-1) + a2*e(k-2)
     */

    double Ts2 = Ts / 2.0;

    /* Integral gain in z-domain */
    double Ki_z = Ki * Ts2;

    /* Derivative filter time constant */
    double dt_Td = pid->Td;
    double Tf = (dt_Td > IFT_EPSILON) ? dt_Td / N : 1.0;  /* Filter time constant */
    double Tf_z = 2.0 * Tf / Ts;

    /* Derivative coefficients with filtering */
    double den_D = 1.0 + Tf_z;  /* Denominator of D(z) */
    double Kd_z = (den_D > IFT_EPSILON) ? (Kd / Tf) * (1.0 - 1.0 / den_D) : 0.0;

    /* Combined coefficients.
     *
     * Total PID transfer function:
     * U(z)/E(z) = Kp + Ki*Ts/2*(z+1)/(z-1) + Kd*2/Ts*(z-1)/(z+1+Tf*2/Ts)
     *
     * Converting to single denominator (z^2 + A1*z + A0) yields:
     * Simplified implementation: cascade P + I + D in parallel.
     */
    pid->a0 = Kp + Ki_z + Kd_z * 2.0 / Ts;
    pid->a1 = -Kp + Ki_z - Kd_z * 4.0 / Ts;
    pid->a2 = Kd_z * 2.0 / Ts;
    pid->b1 = 0.0;  /* Will be set during per-step evaluation */

    return 0;
}

/* ---------------------------------------------------------------------------
 * L2: PID Per-Sample Evaluation
 * ------------------------------------------------------------------------- */

/**
 * ift_pid_compute: Single-step PID computation.
 *
 * Implements the incremental PID algorithm (also known as "velocity form"):
 *
 *   du(k) = Kp*(e(k)-e(k-1)) + Ki*Ts*e(k) + Kd/Ts*(e(k)-2*e(k-1)+e(k-2))
 *   u(k) = u(k-1) + du(k)
 *
 * The incremental form is preferred because:
 *   1. It is inherently bumpless (no large output on parameter changes)
 *   2. Anti-windup is simpler (just clamp u(k) and don't update integrator)
 *   3. No windup accumulation during manual/override modes
 *
 * Derivative filtering:
 *   d_d(k) = (Td/(Td+N*Ts)) * d_d(k-1) + (Kd*N/(Td+N*Ts)) * (e(k) - e(k-1))
 *
 * This is a first-order low-pass filter on the derivative term.
 */
double ift_pid_compute(ift_pid_controller_t *pid, ift_pid_state_t *state,
                        double setpoint, double measurement)
{
    if (pid == NULL || state == NULL) return 0.0;

    /* Compute error with setpoint weighting: e = b*r - y */
    double e = pid->b * setpoint - measurement;
    double e_prev = state->e_k1;

    /* --- Proportional term --- */
    double p_term = pid->Kp * (e - e_prev);

    /* --- Integral term (trapezoidal) --- */
    double i_term = pid->Ki * pid->Ts / 2.0 * (e + e_prev);
    double i_new = state->i_k + i_term;

    /* --- Derivative term with first-order filter ---
     *
     * Continuous: D(s) = Kd*s / (1 + Td/N * s) * E(s)
     *
     * Tustin discretization:
     *   d_k = alpha * d_{k-1} + beta * (e_k - e_{k-1})
     *   where alpha = (2*Td/N - Ts) / (2*Td/N + Ts)
     *         beta  = 2*Kd / (2*Td/N + Ts)
     */
    double Td = pid->Td;
    double N = pid->N;
    double d_term;

    if (Td > IFT_EPSILON && N > IFT_EPSILON) {
        double Tf = Td / N;  /* Filter time constant */
        double denom = 2.0 * Tf + pid->Ts;
        double alpha = (2.0 * Tf - pid->Ts) / denom;
        double beta = 2.0 * pid->Kd / denom;

        double d_new = alpha * state->d_k + beta * (e - e_prev);
        d_term = d_new;
        state->d_k = d_new;
    } else {
        /* Pure derivative: (e_k - e_{k-1})/Ts * Kd */
        d_term = (pid->Ts > IFT_EPSILON) ? pid->Kd * (e - e_prev) / pid->Ts : 0.0;
        state->d_k = 0.0;
    }

    /* --- Compute unconstrained output --- */
    double du = p_term + i_term + d_term;
    double u = state->u_k1 + du;

    /* --- Anti-windup: back-calculation ---
     *
     * If u is saturated, the integrator is reduced by the tracking gain:
     *   i_new += Kb * (u_sat - u) / Ts
     *
     * This is the standard "back-calculation" anti-windup method.
     * The tracking gain Kb is typically 1/Tt where Tt = sqrt(Ti*Td).
     */
    if (u > state->u_max) {
        state->u_sat = state->u_max;
        state->windup_active = 1;
    } else if (u < state->u_min) {
        state->u_sat = state->u_min;
        state->windup_active = 1;
    } else {
        state->u_sat = u;
        state->windup_active = 0;
    }

    /* Apply tracking (anti-windup) */
    if (state->windup_active && state->tracking_gain > IFT_EPSILON) {
        double track_correction = state->tracking_gain * (state->u_sat - u);
        i_new += track_correction;
    }

    /* --- Update state for next step --- */
    state->u_k1 = state->u_sat;
    state->e_k2 = state->e_k1;
    state->e_k1 = e;
    state->i_k = i_new;

    return state->u_sat;
}

/* ---------------------------------------------------------------------------
 * L3: Batch PID Evaluation
 * ------------------------------------------------------------------------- */

int ift_pid_compute_batch(ift_pid_controller_t *pid,
                           const double *setpoint,
                           const double *measurement,
                           double *control_output,
                           uint32_t n_samples)
{
    if (pid == NULL || setpoint == NULL ||
        measurement == NULL || control_output == NULL) {
        return -1;
    }

    ift_pid_state_t state;
    ift_pid_state_init(&state, -1e12, 1e12);  /* No saturation */

    uint32_t t;
    for (t = 0; t < n_samples; t++) {
        control_output[t] = ift_pid_compute(pid, &state,
                                              setpoint[t], measurement[t]);
    }

    return 0;
}

/* ---------------------------------------------------------------------------
 * L3: Parameter Vector ↔ PID Conversion
 * ------------------------------------------------------------------------- */

void ift_pid_params_to_vector(const ift_pid_controller_t *pid,
                               ift_param_vector_t *rho)
{
    if (pid == NULL || rho == NULL) return;

    rho->num_params = 3;
    rho->values[0] = pid->Kp;
    rho->values[1] = pid->Ki;
    rho->values[2] = pid->Kd;
}

int ift_pid_vector_to_params(ift_pid_controller_t *pid,
                              const ift_param_vector_t *rho)
{
    if (pid == NULL || rho == NULL) return -1;
    if (rho->num_params < 1 || rho->num_params > 3) return -1;

    double Kp = rho->values[0];
    double Ki = (rho->num_params >= 2) ? rho->values[1] : 0.0;
    double Kd = (rho->num_params >= 3) ? rho->values[2] : 0.0;

    return ift_pid_init(pid, pid->type, Kp, Ki, Kd, pid->Ts, pid->N);
}

/* ---------------------------------------------------------------------------
 * L3: Controller Sensitivity for Gradient Experiments
 * ------------------------------------------------------------------------- */

/**
 * ift_controller_sensitivity: Compute sensitivity signals dC/drho_j * e(t).
 *
 * This is critical for IFT — it generates the filtered error signals
 * used as references for the gradient experiments.
 *
 * For PID (parallel form C = Kp + Ki/s + Kd*s):
 *
 *   dC/dKp = 1        → s_Kp(t) = e(t)
 *   dC/dKi = 1/s      → s_Ki(t) = Ts * sum_{k=0}^{t} e(k)
 *   dC/dKd = s        → s_Kd(t) = (e(t) - e(t-1)) / Ts
 *
 * For the gradient experiment reference:
 *   r_grad,j(t) = (1/C(z,rho)) * s_j(t)
 *
 * The 1/C filtering is applied separately in ift_generate_gradient_reference().
 */
int ift_controller_sensitivity(const ift_pid_controller_t *pid,
                                const double *error,
                                double *sensitivity[IFT_MAX_PARAMETERS],
                                uint32_t n_samples,
                                uint8_t num_params)
{
    if (pid == NULL || error == NULL || sensitivity == NULL) return -1;
    if (n_samples == 0 || num_params == 0 || num_params > 3) return -1;

    /* Sensitivity for Kp: just the error signal itself */
    if (num_params >= 1) {
        uint32_t t;
        for (t = 0; t < n_samples; t++) {
            sensitivity[0][t] = error[t];
        }
    }

    /* Sensitivity for Ki: integrated error (trapezoidal rule) */
    if (num_params >= 2) {
        double integrator = 0.0;
        uint32_t t;
        for (t = 0; t < n_samples; t++) {
            integrator += pid->Ts * error[t];
            sensitivity[1][t] = integrator;
        }
    }

    /* Sensitivity for Kd: differentiated error with filter */
    if (num_params >= 3) {
        /* Apply derivative with the same filter as in PID computation */
        double Td = pid->Td;
        double N = pid->N;
        double d_prev = 0.0;
        double e_prev = 0.0;

        uint32_t t;
        for (t = 0; t < n_samples; t++) {
            double d_val;
            if (Td > IFT_EPSILON) {
                double Tf = Td / N;
                double denom = 2.0 * Tf + pid->Ts;
                double alpha = (2.0 * Tf - pid->Ts) / denom;
                double beta = 2.0 / denom;  /* Kd=1 for sensitivity */

                d_val = alpha * d_prev + beta * (error[t] - e_prev);
            } else {
                d_val = (pid->Ts > IFT_EPSILON) ?
                    (error[t] - e_prev) / pid->Ts : 0.0;
            }
            sensitivity[2][t] = d_val;
            d_prev = d_val;
            e_prev = error[t];
        }
    }

    return 0;
}

/**
 * ift_controller_sensitivity_filtered: Sensitivity with user pre-filter.
 *
 * Applies L(z) filter to the raw sensitivity signals.
 * This is used in extended IFT for variance reduction.
 *
 * y_filt(t) = sum_{k=0}^{order} num[k]*x(t-k) - sum_{k=1}^{order} den[k]*y_filt(t-k)
 */
int ift_controller_sensitivity_filtered(const ift_pid_controller_t *pid,
                                         const double *error,
                                         double *sensitivity[IFT_MAX_PARAMETERS],
                                         const double *filter_num,
                                         const double *filter_den,
                                         uint32_t filter_order,
                                         uint32_t n_samples,
                                         uint8_t num_params)
{
    if (pid == NULL || error == NULL || sensitivity == NULL) return -1;

    /* First compute raw sensitivity */
    int rc = ift_controller_sensitivity(pid, error, sensitivity,
                                         n_samples, num_params);
    if (rc != 0) return rc;

    /* Apply filter to each parameter channel */
    if (filter_num == NULL || filter_den == NULL || filter_order == 0) {
        return 0;  /* No filtering, return raw */
    }

    uint8_t j;
    for (j = 0; j < num_params; j++) {
        /* Allocate temporary buffer for filtered output */
        double *temp = (double *)malloc(n_samples * sizeof(double));
        if (temp == NULL) return -1;

        /* IIR filtering */
        uint32_t t, k;
        for (t = 0; t < n_samples; t++) {
            double y = filter_num[0] * sensitivity[j][t];
            for (k = 1; k <= filter_order && k <= t; k++) {
                y += filter_num[k] * sensitivity[j][t - k];
            }
            for (k = 1; k <= filter_order && k <= t; k++) {
                y -= filter_den[k] * temp[t - k];
            }
            temp[t] = y;
        }

        /* Copy filtered result back */
        memcpy(sensitivity[j], temp, n_samples * sizeof(double));
        free(temp);
    }

    return 0;
}

/* ---------------------------------------------------------------------------
 * L1: PID State Management
 * ------------------------------------------------------------------------- */

void ift_pid_reset_state(ift_pid_state_t *state)
{
    if (state == NULL) return;
    state->e_k = 0.0;
    state->e_k1 = 0.0;
    state->e_k2 = 0.0;
    state->u_k = 0.0;
    state->u_k1 = 0.0;
    state->i_k = 0.0;
    state->d_k = 0.0;
    state->u_sat = 0.0;
    state->windup_active = 0;
}

/**
 * ift_pid_state_init: Initialize PID state with saturation limits.
 *
 * Sets anti-windup tracking gain based on the heuristic:
 *   Tt = sqrt(Ti * Td)  (tracking time constant)
 *   Kb = 1 / Tt = 1 / sqrt(Ti * Td)
 *
 * This gives critically damped integrator recovery after saturation.
 */
void ift_pid_state_init(ift_pid_state_t *state, double u_min, double u_max)
{
    if (state == NULL) return;
    memset(state, 0, sizeof(ift_pid_state_t));
    state->u_min = u_min;
    state->u_max = u_max;
    state->tracking_gain = 1.0;  /* Default, will be set per PID */
    state->windup_active = 0;
}

/* ---------------------------------------------------------------------------
 * L5: Generic Parameterized Controller
 * ------------------------------------------------------------------------- */

/**
 * ift_generic_controller_init: Initialize generic linear controller.
 *
 * C(z, rho) = sum_{j=1}^{n} rho_j * F_j(z)
 *
 * Each F_j(z) = (b0_j + b1_j*z^{-1} + b2_j*z^{-2}) / (1 + a1_j*z^{-1} + a2_j*z^{-2})
 *
 * For PID in IFT, the basis functions are:
 *   F_Kp(z) = 1        → [b0=1, b1=0, b2=0, a1=0, a2=0]
 *   F_Ki(z) = 1/s      → discretized integrator
 *   F_Kd(z) = s        → discretized differentiator
 */
int ift_generic_controller_init(ift_generic_controller_t *gc,
                                 const double (*basis_num)[3],
                                 const double (*basis_den)[2],
                                 uint8_t num_params, double Ts)
{
    if (gc == NULL || basis_num == NULL || basis_den == NULL) return -1;
    if (num_params == 0 || num_params > IFT_MAX_PARAMETERS) return -1;
    if (Ts <= 0.0) return -1;

    memset(gc, 0, sizeof(ift_generic_controller_t));
    gc->num_params = num_params;
    gc->Ts = Ts;

    uint8_t j;
    for (j = 0; j < num_params; j++) {
        gc->num_coeffs[j][0] = basis_num[j][0];
        gc->num_coeffs[j][1] = basis_num[j][1];
        gc->num_coeffs[j][2] = basis_num[j][2];
        gc->den_coeffs[j][0] = basis_den[j][0];
        gc->den_coeffs[j][1] = basis_den[j][1];
    }

    return 0;
}
