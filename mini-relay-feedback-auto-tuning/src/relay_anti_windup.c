/** @file relay_anti_windup.c
 * @brief Anti-Windup and Bumpless Transfer L3/L5
 */
#include "relay_anti_windup.h"
#include <math.h>
#include <string.h>

void pid_aw_init(pid_aw_state_t *pid, double Kp, double Ti, double Td,
    double N, double b, double c, double Tt, double u_min, double u_max,
    double Ts, anti_windup_method_t method) {
    if (!pid) return;
    memset(pid, 0, sizeof(*pid));
    pid->Kp = Kp; pid->Ti = Ti; pid->Td = Td;
    pid->N = N; pid->b = b; pid->c = c; pid->Tt = Tt;
    pid->u_min = u_min; pid->u_max = u_max;
    pid->Ts = Ts; pid->aw_method = method;
    pid->I = 0.0; pid->D = 0.0; pid->y_old = 0.0;
    pid->u_unsat = 0.0; pid->u_sat = 0.0; pid->e_old = 0.0;
    pid->Df = 0.0; pid->in_saturation = false;
    pid->sat_counter = 0; pid->tracking_mode = false;
    pid->tracking_input = 0.0; pid->manual_output = 0.0;
    pid->manual_mode = false;
}

void pid_aw_update_params(pid_aw_state_t *pid, double Kp, double Ti, double Td) {
    if (!pid) return;
    pid->Kp = Kp; pid->Ti = Ti; pid->Td = Td;
}

double pid_aw_step(pid_aw_state_t *pid, double sp, double pv) {
    if (!pid) return 0.0;
    if (pid->manual_mode) return pid->manual_output;
    if (pid->tracking_mode) {
        pid->I = pid->tracking_input;
        pid->Df = 0.0;
        pid->y_old = pv;
        return pid->tracking_input;
    }
    double e = sp - pv;
    double P = pid->Kp * (pid->b * sp - pv);
    if (pid->Ti > 0.0) {
        pid->I += pid->Kp / pid->Ti * e * pid->Ts;
        double tracking_correction = 0.0;
        if (pid->aw_method == AW_METHOD_BACK_CALCULATION && pid->Tt > 0.0)
            tracking_correction = (pid->u_sat - pid->u_unsat) / pid->Tt * pid->Ts;
        pid->I += tracking_correction;
    }
    if (pid->Td > 0.0) {
        double Tf = pid->Td / pid->N;
        double alpha = pid->Ts / (Tf + pid->Ts);
        pid->Df = (1.0 - alpha) * pid->Df - pid->Kp * pid->Td * alpha / pid->Ts * (pv - pid->y_old);
    }
    pid->u_unsat = P + pid->I + pid->Df;
    double u = pid->u_unsat;
    if (u > pid->u_max) { u = pid->u_max; pid->sat_counter++; }
    else if (u < pid->u_min) { u = pid->u_min; pid->sat_counter++; }
    else { pid->sat_counter = 0; }
    pid->in_saturation = (u != pid->u_unsat);
    pid->u_sat = u; pid->e_old = e; pid->y_old = pv;
    return u;
}

void pid_aw_reset_integrator(pid_aw_state_t *pid) {
    if (!pid) return;
    pid->I = 0.0; pid->Df = 0.0; pid->sat_counter = 0;
}

void pid_aw_set_tracking(pid_aw_state_t *pid, double tracking_input) {
    if (!pid) return;
    pid->tracking_mode = true; pid->tracking_input = tracking_input;
}

void pid_aw_set_manual(pid_aw_state_t *pid, double manual_output) {
    if (!pid) return;
    pid->manual_mode = true; pid->manual_output = manual_output;
}

void pid_aw_set_auto(pid_aw_state_t *pid) {
    if (!pid) return;
    pid->manual_mode = false; pid->tracking_mode = false;
}

bool pid_aw_is_saturated(const pid_aw_state_t *pid) {
    return pid ? pid->in_saturation : false;
}
double bumpless_transition(double u_relay, double u_pid,
    double t_elapsed, double T_ramp, double *alpha_out) {
    double alpha;
    if (T_ramp <= 0.0) { alpha = 1.0; }
    else { alpha = t_elapsed / T_ramp; if (alpha > 1.0) alpha = 1.0; }
    if (alpha_out) *alpha_out = alpha;
    return alpha * u_pid + (1.0 - alpha) * u_relay;
}

double aw_tracking_time_constant(double Ti, double Td, const char *rule) {
    if (!rule) return sqrt(Ti * (Td > 0.0 ? Td : Ti * 0.1));
    if (strcmp(rule, "sqrt") == 0) return sqrt(Ti * (Td > 0.0 ? Td : Ti * 0.1));
    if (strcmp(rule, "Ti") == 0) return Ti;
    if (strcmp(rule, "Td") == 0) return Td;
    return sqrt(Ti * (Td > 0.0 ? Td : Ti * 0.1));
}

double setpoint_rate_limit(double sp_raw, double sp_filtered,
    double rate_max, double Ts) {
    if (rate_max <= 0.0 || Ts <= 0.0) return sp_raw;
    double delta = sp_raw - sp_filtered;
    double max_step = rate_max * Ts;
    if (fabs(delta) <= max_step) return sp_raw;
    return sp_filtered + (delta > 0.0 ? max_step : -max_step);
}

double setpoint_lowpass_filter(double sp_raw, double sp_filtered_prev,
    double Tau_sp, double Ts) {
    if (Tau_sp <= 0.0 || Ts <= 0.0) return sp_raw;
    double alpha = Ts / (Tau_sp + Ts);
    return alpha * sp_raw + (1.0 - alpha) * sp_filtered_prev;
}