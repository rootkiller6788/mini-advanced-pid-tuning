/**
 * @file lambda_pid.c
 * @brief Lambda-tuned PID Controller Implementation
 *
 * Digital PID controller with anti-windup, bumpless transfer,
 * setpoint weighting (2DOF), and derivative filtering.
 * Supports ISA, parallel, and series computation forms.
 *
 * Knowledge Levels: L2 Core Concepts, L3 Engineering Structures,
 *                   L5 Algorithms
 */

#include "lambda_pid.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/*===========================================================================
 * L2/L3: PID Controller Initialization
 *===========================================================================*/

int lambda_pid_init(pid_state_t *state,
                    double Kc, double Ti, double Td, double Ts,
                    double manual_output, double sp, double pv)
{
    /* L3 Engineering Structure: Proper PID initialization.
     *
     * Initialize all state variables so that the first compute()
     * call produces a bumpless output at the manual_output level.
     *
     * The key insight: set the integral term I such that
     *   P + I + D = manual_output  at t=0
     *
     * With PV = SP (no initial error), P = D = 0, so I = manual_output.
     * With PV != SP, P = Kc*(b*SP - PV), so I = manual_output - P.
     */
    if (!state) return -1;
    if (Kc < 0.0) return -1;   /* Negative gain is valid (reverse acting) */
    if (Ti <= 0.0) return -1;  /* Integral time must be positive */
    if (Td < 0.0) return -1;   /* Derivative time must be non-negative */
    if (Ts <= 0.0) return -1;

    /* Set parameters */
    state->Kc = Kc;
    state->Ti = Ti;
    state->Td = Td;
    state->N  = 8.0;            /* Default derivative filter */
    state->Tf = (Td > 0.0) ? Td / state->N : 0.0;
    state->b  = 1.0;            /* Default: no setpoint weighting */
    state->c  = 0.0;            /* Default: derivative on measurement */
    state->Tt = sqrt(Ti * (Td > 0.0 ? Td : Ti * 0.1)); /* Optimal Tt */

    /* Sampling */
    state->Ts = Ts;
    state->Ts_recip = 1.0 / Ts;

    /* Initialize state variables for bumpless start */
    state->y_prev = pv;
    state->u_prev = manual_output;
    state->D = 0.0;

    /* Set integral term for bumpless transfer:
     * Current proportional contribution:
     *   P = Kc * (b * sp - pv)
     * We want P + I + D = manual_output, and D = 0 initially.
     * So: I = manual_output - P
     */
    double P0 = Kc * (state->b * sp - pv);
    state->I = manual_output - P0;
    state->v = manual_output;
    state->u_sat = manual_output;

    /* Anti-windup and mode */
    state->aw_method = AW_BACK_CALCULATION;
    state->tracking_input = 0.0;
    state->mode = MODE_AUTO;
    state->initialized = 1;

    /* Output limits (wide open by default) */
    state->u_max = 100.0;
    state->u_min = 0.0;
    state->rate_limit = 0.0;  /* No rate limiting */
    state->u_prev_final = manual_output;

    return 0;
}

int lambda_pid_set_params(pid_state_t *state,
                           double Kc, double Ti, double Td)
{
    /* L3 Engineering Structure: Online parameter change.
     *
     * When Kc changes, the integral term must be adjusted to
     * keep the controller output continuous. The adjustment is:
     *
     *   I_new = I_old + (Kc_old - Kc_new) * (b*SP - PV)
     *
     * This accounts for the change in the proportional term.
     * Ti and Td changes don't require I adjustment since
     * they act on e and de/dt respectively, not on P.
     */
    if (!state) return -1;
    if (Kc < 0.0 || Ti <= 0.0 || Td < 0.0) return -1;

    /* Adjust integral for gain change */
    double dP = (state->Kc - Kc) * (state->b * state->y_prev - state->y_prev);
    state->I += dP;

    state->Kc = Kc;
    state->Ti = Ti;
    state->Td = Td;
    state->Tf = (Td > 0.0) ? Td / state->N : 0.0;
    state->Tt = sqrt(Ti * (Td > 0.0 ? Td : Ti * 0.1));

    return 0;
}

void lambda_pid_set_anti_windup(pid_state_t *state,
                                 anti_windup_method_t method, double Tt)
{
    if (!state) return;
    state->aw_method = method;
    state->Tt = (Tt > 0.0) ? Tt : state->Tt;
}

void lambda_pid_set_limits(pid_state_t *state,
                            double u_min, double u_max,
                            double rate_limit)
{
    if (!state) return;
    state->u_min = u_min;
    state->u_max = u_max;
    state->rate_limit = rate_limit;
}

void lambda_pid_set_setpoint_weights(pid_state_t *state, double b, double c)
{
    if (!state) return;
    state->b = (b < 0.0) ? 0.0 : ((b > 1.0) ? 1.0 : b);
    state->c = (c < 0.0) ? 0.0 : ((c > 1.0) ? 1.0 : c);
}

void lambda_pid_set_mode(pid_state_t *state, pid_mode_t mode,
                          double track_val)
{
    if (!state) return;
    state->mode = mode;
    if (mode == MODE_TRACKING) {
        state->tracking_input = track_val;
    }
}

void lambda_pid_reset_integrator(pid_state_t *state, double bias_value)
{
    if (!state) return;
    state->I = bias_value;
}

double lambda_pid_get_integral(const pid_state_t *state)
{
    return state ? state->I : 0.0;
}

double lambda_pid_get_derivative(const pid_state_t *state)
{
    return state ? state->D : 0.0;
}

/*===========================================================================
 * L5: PID Computation - ISA Form
 *===========================================================================*/

double lambda_pid_compute_isa(pid_state_t *state, double sp, double pv,
                               double dt_actual)
{
    /* L5 Algorithm: ISA (Standard) form PID computation.
     *
     * Algorithm (pseudocode from Astrom & Hagglund 1995, Ch.3):
     *
     *   e = SP - PV
     *
     *   // Proportional with setpoint weight (2DOF)
     *   P = Kc * (b * SP - PV)
     *
     *   // Filtered derivative on measurement to avoid derivative kick
     *   // D_filt = (Td * dPV/dt + Tf * D_filt_prev) / (Tf + Ts)
     *   // Discrete: D_filt = (Td*(PV_prev-PV)/Ts + Tf*D_prev/Ts) / (Tf + Ts)/Ts
     *   //         D_filt = (Td*(PV_prev-PV) + Tf*D_prev) / (Tf + Ts)
     *
     *   if Td == 0: D = 0
     *   else:
     *     D_raw = (c*SP - PV - (c*SP_prev - PV_prev)) / Ts  [with setpoint weight]
     *     D = (Td*D_raw + Tf*D_prev) / (Tf + Ts)
     *
     *   // Controller output before saturation
     *   v = P + I + D
     *
     *   // Saturation
     *   u = clamp(v, u_min, u_max)
     *
     *   // Anti-windup: Back-calculation
     *   // I += Kc*Ts/Ti * e + Ts/Tt * (u - v)
     *
     *   // Update state
     *   PV_prev = PV
     *   D_prev = D
     *
     * Complexity: O(1) per call.
     */
    if (!state || !state->initialized) return 0.0;

    /* Use specified dt or default to Ts */
    double Ts = (dt_actual > 0.0) ? dt_actual : state->Ts;

    /* Mode handling */
    if (state->mode == MODE_MANUAL) {
        return state->u_sat;
    }
    if (state->mode == MODE_TRACKING) {
        /* Track external signal */
        state->I = state->tracking_input;
        state->y_prev = pv;
        state->u_sat = state->tracking_input;
        return state->u_sat;
    }

    /* Error */
    double e = sp - pv;

    /* Proportional with setpoint weight */
    double P = state->Kc * (state->b * sp - pv);

    /* Derivative with filter (derivative-on-measurement to avoid kick) */
    double D = 0.0;
    if (state->Td > 0.0 && state->Tf > 0.0) {
        /* Derivative-on-measurement: D_raw = d(PV)/dt ~ (PV_prev - PV) / Ts
         * This avoids derivative kick on setpoint changes. Setpoint weight c
         * is applied by the caller through setpoint pre-filtering. */
        double D_raw = (state->y_prev - pv) / Ts;
        /* Filtered derivative */
        double alpha = Ts / (state->Tf + Ts);
        D = (1.0 - alpha) * state->D + alpha * state->Kc * state->Td * D_raw;
    } else {
        D = 0.0;
    }

    /* Unsaturated output */
    state->v = P + state->I + D;

    /* Apply output limits */
    double u = state->v;
    if (u > state->u_max) u = state->u_max;
    if (u < state->u_min) u = state->u_min;

    /* Rate limiting */
    if (state->rate_limit > 0.0 && state->initialized) {
        double max_step = state->rate_limit * Ts;
        double du = u - state->u_prev_final;
        if (du > max_step)  u = state->u_prev_final + max_step;
        if (du < -max_step) u = state->u_prev_final - max_step;
    }

    /* Anti-windup: Back-calculation */
    if (state->aw_method == AW_BACK_CALCULATION) {
        /* I += Kc*Ts/Ti*e + Ts/Tt*(u - v)
         *
         * The term Ts/Tt*(u - v) feeds back the difference between
         * saturated and unsaturated output. When u != v (saturation),
         * this term reduces I to bring v back into range.
         */
        if (state->Ti > 0.0) {
            double dI_control = state->Kc * Ts / state->Ti * e;
            double dI_aw = Ts / state->Tt * (u - state->v);
            state->I += dI_control + dI_aw;
        }
    } else if (state->aw_method == AW_CLAMPING) {
        /* Conditional integration: only integrate when not saturated
         * or when integration would reduce saturation. */
        int sat_hi = (u >= state->u_max && e > 0.0);
        int sat_lo = (u <= state->u_min && e < 0.0);
        if (!sat_hi && !sat_lo && state->Ti > 0.0) {
            state->I += state->Kc * Ts / state->Ti * e;
        }
    } else {
        /* No anti-windup or external reset */
        if (state->Ti > 0.0) {
            state->I += state->Kc * Ts / state->Ti * e;
        }
    }

    /* Update state */
    state->D = D;
    state->y_prev = pv;
    state->u_prev = u;
    state->u_sat = u;
    state->u_prev_final = u;

    return u;
}

/*===========================================================================
 * L5: PID Computation - Parallel Form
 *===========================================================================*/

double lambda_pid_compute_parallel(pid_state_t *state, double sp, double pv,
                                    double dt_actual)
{
    /* L5 Algorithm: Parallel form computation.
     *
     * C(s) = Kp + Ki/s + Kd*s
     *
     * Discrete (Euler backward for I, Euler forward for D):
     *   P = Kp * (b*SP - PV)
     *   I += Ki * Ts * e
     *   D = Kd / Ts * (PV_prev - PV)   [derivative on measurement]
     *   v = P + I + D
     *   u = clamp(v)
     *
     * Anti-windup: Back-calculation on parallel form:
     *   I += Ki*Ts*e + Ts/Tt*(u - v)
     * Note: Tt must be converted: Tt_parallel = Kp*Tt_isa/Ki
     */
    if (!state || !state->initialized) return 0.0;

    double Ts = (dt_actual > 0.0) ? dt_actual : state->Ts;

    if (state->mode == MODE_MANUAL) return state->u_sat;
    if (state->mode == MODE_TRACKING) {
        state->I = state->tracking_input;
        state->y_prev = pv;
        state->u_sat = state->tracking_input;
        return state->u_sat;
    }

    double e = sp - pv;

    /* Convert to parallel gains */
    double Kp = state->Kc;
    double Ki = (state->Ti > 0.0) ? state->Kc / state->Ti : 0.0;
    double Kd = state->Kc * state->Td;

    /* Proportional */
    double P = Kp * (state->b * sp - pv);

    /* Derivative on measurement */
    double D = 0.0;
    if (Kd > 0.0) {
        D = Kd * (state->y_prev - pv) / Ts;
    }

    /* Unsaturated output */
    double v = P + state->I + D;

    /* Clamp */
    double u = v;
    if (u > state->u_max) u = state->u_max;
    if (u < state->u_min) u = state->u_min;

    /* Rate limiting */
    if (state->rate_limit > 0.0) {
        double max_step = state->rate_limit * Ts;
        double du = u - state->u_prev_final;
        if (du > max_step)  u = state->u_prev_final + max_step;
        if (du < -max_step) u = state->u_prev_final - max_step;
    }

    /* Anti-windup */
    if (state->aw_method == AW_BACK_CALCULATION && Ki > 0.0) {
        double Tt_parallel = Kp / Ki * state->Tt;
        state->I += Ki * Ts * e + Ts / Tt_parallel * (u - v);
    } else if (Ki > 0.0) {
        state->I += Ki * Ts * e;
    }

    state->D = D;
    state->y_prev = pv;
    state->u_prev = u;
    state->u_sat = u;
    state->u_prev_final = u;

    return u;
}

/*===========================================================================
 * L5: PID Computation - Series Form
 *===========================================================================*/

double lambda_pid_compute_series(pid_state_t *state, double sp, double pv,
                                  double dt_actual)
{
    /* L5 Algorithm: Series (interacting) form PID.
     *
     * C(s) = Kc' * (1 + 1/(Ti'*s)) * (1 + Td'*s)
     *
     * Implementation: Cascade of PI and PD controllers.
     *   PI part:  u_pi = Kc' * (e + 1/Ti' * integral(e))
     *   PD part:  u = u_pi + Td' * du_pi/dt
     *
     * Discrete implementation:
     *   e = SP - PV
     *   P_pi = Kc' * e
     *   I_pi += Kc' * Ts/Ti' * e
     *   u_pi = P_pi + I_pi
     *   D_series = Kc' * Td' / Ts * (u_pi - u_pi_prev)
     *   v = u_pi + D_series
     *   u = clamp(v)
     *
     * Anti-windup: Back-calculation on PI output.
     */
    if (!state || !state->initialized) return 0.0;

    double Ts = (dt_actual > 0.0) ? dt_actual : state->Ts;

    if (state->mode == MODE_MANUAL) return state->u_sat;
    if (state->mode == MODE_TRACKING) {
        state->I = state->tracking_input;
        state->y_prev = pv;
        state->u_sat = state->tracking_input;
        return state->u_sat;
    }

    /* Use series parameters if available, else convert from ISA */
    double Kc_s = (state->Kc > 0.0) ? state->Kc : 1.0;
    double Ti_s = (state->Ti > 0.0) ? state->Ti : 60.0;
    double Td_s = state->Td;

    double e = sp - pv;

    /* PI part */
    double P_pi = Kc_s * e;
    double I_prev = state->I;
    double u_pi = P_pi + I_prev;

    /* PD part (derivative on PI output, or on PV in modern practice) */
    double D_series = 0.0;
    if (Td_s > 0.0 && state->Tf > 0.0) {
        /* Filtered derivative of PV */
        double D_raw = (state->y_prev - pv) / Ts;
        double alpha = Ts / (state->Tf + Ts);
        D_series = (1.0 - alpha) * state->D +
                     alpha * Kc_s * Td_s * D_raw;
    }

    /* Unsaturated output */
    double v = u_pi + D_series;

    /* Clamp */
    double u = v;
    if (u > state->u_max) u = state->u_max;
    if (u < state->u_min) u = state->u_min;

    /* Rate limiting */
    if (state->rate_limit > 0.0) {
        double max_step = state->rate_limit * Ts;
        double du = u - state->u_prev_final;
        if (du > max_step)  u = state->u_prev_final + max_step;
        if (du < -max_step) u = state->u_prev_final - max_step;
    }

    /* Anti-windup on PI part */
    if (state->aw_method == AW_BACK_CALCULATION && Ti_s > 0.0) {
        state->I = I_prev + Kc_s * Ts / Ti_s * e +
                    Ts / state->Tt * (u - v);
    } else if (Ti_s > 0.0) {
        state->I = I_prev + Kc_s * Ts / Ti_s * e;
    }

    state->D = D_series;
    state->y_prev = pv;
    state->u_prev = u;
    state->u_sat = u;
    state->u_prev_final = u;

    return u;
}
