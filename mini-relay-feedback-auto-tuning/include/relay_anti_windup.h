#ifndef RELAY_ANTI_WINDUP_H
#define RELAY_ANTI_WINDUP_H

/**
 * @file    relay_anti_windup.h
 * @brief   Anti-Windup and Bumpless Transfer L3/L5
 *
 * Implements anti-windup strategies for PID controllers tuned via
 * relay feedback. When the controller output saturates (hits the
 * actuator limit), the integrator continues to accumulate error,
 * causing "windup." Anti-windup prevents this.
 *
 * Bumpless transfer ensures smooth switching between manual mode
 * and auto (PID) mode after auto-tuning completes.
 *
 * Knowledge Mapping:
 *   L3 (Structures):   Back-calculation, clamping, conditional integration,
 *                       tracking mode (TR), saturation detection
 *   L5 (Algorithms):   Anti-windup tracking time constant Tt,
 *                       bumpless transfer ramping, setpoint rate limiting
 *
 * References:
 *   Astrom & Hagglund, PID Controllers, 1995, Ch.3.5.
 *   Peng, Vrancic & Hanus, "Anti-Windup, Bumpless, and Conditioned
 *     Transfer Techniques for PID Controllers", IEEE CSM, 1996.
 *   Visioli, "Practical PID Control", Springer, 2006, Ch.3.
 */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L3  Anti-Windup Method Enumeration
 * ========================================================================= */

typedef enum {
    AW_METHOD_NONE               = 0,
    AW_METHOD_BACK_CALCULATION   = 1,
    AW_METHOD_CLAMPING           = 2,
    AW_METHOD_CONDITIONAL_INTEG  = 3,
    AW_METHOD_INCREMENTAL        = 4,
    AW_METHOD_COMBINED           = 5
} anti_windup_method_t;

/* =========================================================================
 * L3  PID Controller with Anti-Windup State
 * ========================================================================= */

typedef struct {
    double Kp;
    double Ti;
    double Td;
    double N;
    double b;
    double c;
    double Tt;
    double u_min;
    double u_max;
    anti_windup_method_t aw_method;

    double I;
    double D;
    double y_old;
    double u_unsat;
    double u_sat;
    double e_old;
    double Df;

    bool   in_saturation;
    uint32_t sat_counter;
    bool   tracking_mode;
    double tracking_input;
    double manual_output;
    bool   manual_mode;
    double Ts;
} pid_aw_state_t;

/* =========================================================================
 * L3  Core Anti-Windup API
 * ========================================================================= */

/**
 * Initialize PID controller state with anti-windup.
 * Complexity: O(1)
 */
void pid_aw_init(pid_aw_state_t *pid,
                 double Kp, double Ti, double Td,
                 double N, double b, double c,
                 double Tt, double u_min, double u_max,
                 double Ts, anti_windup_method_t method);

/**
 * Update PID parameters (for gain scheduling or auto-tuning result).
 * Preserves integrator state for bumpless parameter change.
 * Complexity: O(1)
 */
void pid_aw_update_params(pid_aw_state_t *pid,
                          double Kp, double Ti, double Td);

/**
 * Execute one PID iteration with anti-windup protection.
 *
 * Implements the ISA standard PID form:
 *   P = Kp * (b*SP - PV)
 *   I += Kp/Ti * e * Ts + (1/Tt)*(u_sat - u_unsat)*Ts  [back-calc]
 *   D = (Td/(Td+N*Ts)) * D_old - Kp*Td*N/(Td+N*Ts)*(PV-PV_old)
 *   u = P + I + D
 *   u_sat = clamp(u, u_min, u_max)
 *
 * Complexity: O(1)
 */
double pid_aw_step(pid_aw_state_t *pid, double sp, double pv);

/**
 * Reset integrator to zero (useful on mode transitions).
 * Complexity: O(1)
 */
void pid_aw_reset_integrator(pid_aw_state_t *pid);

/**
 * Put PID into tracking mode (for bumpless manual→auto transfer).
 * In tracking mode, the integrator is set so that u = tracking_input.
 * Complexity: O(1)
 */
void pid_aw_set_tracking(pid_aw_state_t *pid, double tracking_input);

/**
 * Switch PID to manual mode (output held at manual_output).
 * Complexity: O(1)
 */
void pid_aw_set_manual(pid_aw_state_t *pid, double manual_output);

/**
 * Switch PID to automatic mode with bumpless transfer.
 * Complexity: O(1)
 */
void pid_aw_set_auto(pid_aw_state_t *pid);

/**
 * Check if the PID output is currently saturated.
 * Complexity: O(1)
 */
bool pid_aw_is_saturated(const pid_aw_state_t *pid);

/* =========================================================================
 * L5  Bumpless Transfer between Relay and PID
 * ========================================================================= */

/**
 * Transition from relay output to PID output smoothly over
 * a configurable time T_ramp.
 *
 * During transition, the output is a weighted blend:
 *   u(t) = alpha(t) * u_pid + (1 - alpha(t)) * u_relay
 *
 * where alpha(t) ramps from 0 to 1 over T_ramp seconds.
 * The PID tracking mode is engaged before transition so that
 * u_pid matches u_relay at t=0.
 *
 * Complexity: O(1)
 */
double bumpless_transition(double u_relay, double u_pid,
                           double t_elapsed, double T_ramp,
                           double *alpha_out);

/**
 * Compute the tracking time constant Tt for back-calculation
 * anti-windup from the PID parameters.
 *
 * Recommendation (Astrom 1995): Tt = sqrt(Ti * Td)
 *   or Tt = Ti (conservative, for dominant dead-time processes)
 *   or Tt = Td (aggressive)
 *
 * Complexity: O(1)
 */
double aw_tracking_time_constant(double Ti, double Td,
                                 const char *rule);

/**
 * Setpoint rate limiter to prevent derivative kick on
 * large setpoint changes.
 *
 * The setpoint changes at a maximum rate of rate_max units/sec:
 *   sp_filtered += sign(sp - sp_filtered) * min(|sp - sp_filtered|, rate_max * Ts)
 *
 * Complexity: O(1)
 */
double setpoint_rate_limit(double sp_raw, double sp_filtered,
                           double rate_max, double Ts);

/**
 * Setpoint filter (first-order low-pass) to smooth step changes.
 *
 *   sp_filtered = alpha * sp_raw + (1-alpha) * sp_filtered_prev
 *   where alpha = Ts / (Tau_sp + Ts)
 *
 * Complexity: O(1)
 */
double setpoint_lowpass_filter(double sp_raw, double sp_filtered_prev,
                               double Tau_sp, double Ts);

#ifdef __cplusplus
}
#endif

#endif /* RELAY_ANTI_WINDUP_H */