/** @file relay_pid_tuning_rules.c
 * @brief PID Tuning Rules from Relay Experiment L4/L5
 *
 * Converts Ku, Pu into PID parameters using classical tuning rules.
 */
#include "relay_pid_tuning_rules.h"
#include "relay_feedback_core.h"
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

pid_params_t zn_classic_pid(double Ku, double Pu, double Ts) {
    pid_params_t p; memset(&p, 0, sizeof(p));
    p.Kp = 0.6 * Ku; p.Ti = 0.5 * Pu; p.Td = 0.125 * Pu;
    p.Ki = (p.Ti > 0.0) ? p.Kp / p.Ti : 0.0;
    p.Kd = p.Kp * p.Td; p.N = 10.0; p.b = 1.0; p.c = 1.0;
    p.Tt = sqrt(p.Ti * p.Td); p.u_min = 0.0; p.u_max = 100.0;
    (void)Ts; return p;
}

pid_params_t zn_some_overshoot_pi(double Ku, double Pu, double Ts) {
    pid_params_t p; memset(&p, 0, sizeof(p));
    p.Kp = 0.45 * Ku; p.Ti = 0.83 * Pu; p.Td = 0.0;
    p.Ki = (p.Ti > 0.0) ? p.Kp / p.Ti : 0.0;
    p.Kd = 0.0; p.N = 10.0; p.b = 1.0; p.c = 1.0;
    p.Tt = p.Ti; p.u_min = 0.0; p.u_max = 100.0;
    (void)Ts; return p;
}

pid_params_t zn_no_overshoot_p(double Ku, double Pu, double Ts) {
    pid_params_t p; memset(&p, 0, sizeof(p));
    p.Kp = 0.5 * Ku; p.Ti = 1e10; p.Td = 0.0;
    p.Ki = 0.0; p.Kd = 0.0; p.N = 10.0; p.b = 1.0; p.c = 1.0;
    p.Tt = 1.0; p.u_min = 0.0; p.u_max = 100.0;
    (void)Pu; (void)Ts; return p;
}

pid_params_t tyreus_luyben_pi(double Ku, double Pu, double Ts) {
    pid_params_t p; memset(&p, 0, sizeof(p));
    p.Kp = 0.45 * Ku; p.Ti = 2.2 * Pu; p.Td = 0.0;
    p.Ki = p.Kp / p.Ti; p.Kd = 0.0; p.N = 10.0;
    p.b = 1.0; p.c = 1.0; p.Tt = p.Ti;
    p.u_min = 0.0; p.u_max = 100.0;
    (void)Ts; return p;
}

pid_params_t tyreus_luyben_pid(double Ku, double Pu, double Ts) {
    pid_params_t p; memset(&p, 0, sizeof(p));
    p.Kp = 0.3 * Ku; p.Ti = 2.2 * Pu; p.Td = Pu / 6.3;
    p.Ki = p.Kp / p.Ti; p.Kd = p.Kp * p.Td;
    p.N = 10.0; p.b = 1.0; p.c = 0.0;
    p.Tt = sqrt(p.Ti * p.Td); p.u_min = 0.0; p.u_max = 100.0;
    (void)Ts; return p;
}

pid_params_t amigo_pi(double Ku, double Pu, double Ts) {
    pid_params_t p; memset(&p, 0, sizeof(p));
    p.Kp = 0.16 * Ku; p.Ti = 0.44 * Pu; p.Td = 0.0;
    p.Ki = p.Kp / p.Ti; p.Kd = 0.0;
    p.N = 10.0; p.b = 1.0; p.c = 1.0;
    p.Tt = p.Ti; p.u_min = 0.0; p.u_max = 100.0;
    (void)Ts; return p;
}

pid_params_t amigo_pid(double Ku, double Pu, double Ts) {
    pid_params_t p; memset(&p, 0, sizeof(p));
    p.Kp = 0.2 * Ku; p.Ti = 0.55 * Pu; p.Td = 0.15 * Pu;
    p.Ki = p.Kp / p.Ti; p.Kd = p.Kp * p.Td;
    p.N = 10.0; p.b = 1.0; p.c = 0.0;
    p.Tt = sqrt(p.Ti * p.Td); p.u_min = 0.0; p.u_max = 100.0;
    (void)Ts; return p;
}

pid_params_t cohen_coon_pi(double Ku, double Pu, double Ts) {
    pid_params_t p; memset(&p, 0, sizeof(p));
    p.Kp = 0.45 * Ku; p.Ti = 0.83 * Pu; p.Td = 0.0;
    p.Ki = p.Kp / p.Ti; p.Kd = 0.0;
    p.N = 10.0; p.b = 1.0; p.c = 1.0;
    p.Tt = p.Ti; p.u_min = 0.0; p.u_max = 100.0;
    (void)Ts; return p;
}

pid_params_t cohen_coon_pid(double Ku, double Pu, double Ts) {
    pid_params_t p; memset(&p, 0, sizeof(p));
    p.Kp = 0.6 * Ku; p.Ti = 0.5 * Pu; p.Td = 0.125 * Pu;
    p.Ki = p.Kp / p.Ti; p.Kd = p.Kp * p.Td;
    p.N = 10.0; p.b = 1.0; p.c = 1.0;
    p.Tt = sqrt(p.Ti * p.Td); p.u_min = 0.0; p.u_max = 100.0;
    (void)Ts; return p;
}
pid_params_t chr_servo_0_pi(double Ku, double Pu, double Ts) {
    pid_params_t p; memset(&p, 0, sizeof(p));
    p.Kp = 0.35 * Ku; p.Ti = 1.2 * Pu; p.Td = 0.0;
    p.Ki = p.Kp / p.Ti; p.Kd = 0.0;
    p.N = 10.0; p.b = 1.0; p.c = 1.0;
    p.Tt = p.Ti; p.u_min = 0.0; p.u_max = 100.0;
    (void)Ts; return p;
}

pid_params_t chr_servo_20_pid(double Ku, double Pu, double Ts) {
    pid_params_t p; memset(&p, 0, sizeof(p));
    p.Kp = 0.6 * Ku; p.Ti = 0.95 * Pu; p.Td = 0.47 * Pu;
    p.Ki = p.Kp / p.Ti; p.Kd = p.Kp * p.Td;
    p.N = 10.0; p.b = 1.0; p.c = 1.0;
    p.Tt = sqrt(p.Ti * p.Td); p.u_min = 0.0; p.u_max = 100.0;
    (void)Ts; return p;
}

pid_params_t chr_regulatory_pid(double Ku, double Pu, double Ts) {
    pid_params_t p; memset(&p, 0, sizeof(p));
    p.Kp = 0.95 * Ku; p.Ti = 2.4 * Pu; p.Td = 0.42 * Pu;
    p.Ki = p.Kp / p.Ti; p.Kd = p.Kp * p.Td;
    p.N = 10.0; p.b = 1.0; p.c = 0.0;
    p.Tt = sqrt(p.Ti * p.Td); p.u_min = 0.0; p.u_max = 100.0;
    (void)Ts; return p;
}

pid_params_t imc_pid_fopdt(const fopdt_model_t *model, double lambda,
                           double Ts, bool use_derivative) {
    pid_params_t p; memset(&p, 0, sizeof(p));
    if (!model || model->T <= 0.0) { p.Kp = 0.0; return p; }
    double K = model->K, T = model->T, L = model->L;
    double Tc = lambda;
    p.Kp = T / (K * (Tc + L));
    p.Ti = (T < 4.0 * (Tc + L)) ? T : 4.0 * (Tc + L);
    p.Ki = (p.Ti > 0.0) ? p.Kp / p.Ti : 0.0;
    if (use_derivative) {
        p.Td = 0.5 * L; p.Kd = p.Kp * p.Td;
    } else { p.Td = 0.0; p.Kd = 0.0; }
    p.N = 10.0; p.b = 1.0; p.c = 0.0;
    p.Tt = sqrt(p.Ti * (p.Td > 0 ? p.Td : L));
    p.u_min = 0.0; p.u_max = 100.0;
    (void)Ts; return p;
}

pid_params_t simc_pid_fopdt(const fopdt_model_t *model, double Tc, double Ts) {
    pid_params_t p; memset(&p, 0, sizeof(p));
    if (!model || model->T <= 0.0) { p.Kp = 0.0; return p; }
    double K = model->K, T = model->T, L = model->L;
    p.Kp = T / (K * (Tc + L));
    p.Ti = (T < 4.0 * (Tc + L)) ? T : 4.0 * (Tc + L);
    p.Ki = (p.Ti > 0.0) ? p.Kp / p.Ti : 0.0;
    p.Td = 0.0; p.Kd = 0.0;
    p.N = 10.0; p.b = 1.0; p.c = 0.0;
    p.Tt = p.Ti; p.u_min = 0.0; p.u_max = 100.0;
    (void)Ts; return p;
}

pid_params_t astrom_conservative_pid(double Ku, double Pu,
                                     double L_over_T, double Ts) {
    pid_params_t p; memset(&p, 0, sizeof(p));
    if (L_over_T < 0.1) { p = zn_classic_pid(Ku, Pu, Ts); p.b = 0.5; }
    else {
        p.Kp = 0.3 * Ku; p.Ti = 0.8 * Pu; p.Td = 0.2 * Pu;
        p.Ki = p.Kp / p.Ti; p.Kd = p.Kp * p.Td;
        p.N = 10.0; p.b = 0.3; p.c = 0.0;
        p.Tt = sqrt(p.Ti * p.Td);
        p.u_min = 0.0; p.u_max = 100.0;
    }
    (void)Ts; return p;
}
pid_params_t tuning_rule_apply(tuning_rule_t rule,
    double Ku, double Pu, const fopdt_model_t *model, double Ts) {
    switch (rule) {
    case TUNING_RULE_ZN_CLASSIC:        return zn_classic_pid(Ku, Pu, Ts);
    case TUNING_RULE_ZN_SOME_OVERSHOOT:  return zn_some_overshoot_pi(Ku, Pu, Ts);
    case TUNING_RULE_ZN_NO_OVERSHOOT:    return zn_no_overshoot_p(Ku, Pu, Ts);
    case TUNING_RULE_TYREUS_LUYBEN:     return tyreus_luyben_pid(Ku, Pu, Ts);
    case TUNING_RULE_AMIGO:             return amigo_pid(Ku, Pu, Ts);
    case TUNING_RULE_COHEN_COON:        return cohen_coon_pid(Ku, Pu, Ts);
    case TUNING_RULE_CHR_SERVO_0:       return chr_servo_0_pi(Ku, Pu, Ts);
    case TUNING_RULE_CHR_SERVO_20:      return chr_servo_20_pid(Ku, Pu, Ts);
    case TUNING_RULE_CHR_REGULATORY:    return chr_regulatory_pid(Ku, Pu, Ts);
    case TUNING_RULE_IMC_AGGRESSIVE:
        return imc_pid_fopdt(model, model ? model->L : 1.0, Ts, true);
    case TUNING_RULE_IMC_MODERATE:
        return imc_pid_fopdt(model, model ? 2.0 * model->L : 2.0, Ts, false);
    case TUNING_RULE_IMC_CONSERVATIVE:
        return imc_pid_fopdt(model, model ? 3.0 * model->L : 3.0, Ts, false);
    case TUNING_RULE_SIMC:
        return simc_pid_fopdt(model, model ? model->L : 1.0, Ts);
    case TUNING_RULE_ASTROM_CONSERV:
        return astrom_conservative_pid(Ku, Pu, 0.5, Ts);
    default:
        return zn_classic_pid(Ku, Pu, Ts);
    }
}

void tuning_rule_get_info(tuning_rule_t rule, tuning_rule_info_t *info) {
    if (!info) return;
    memset(info, 0, sizeof(*info));
    info->rule = rule;
    switch (rule) {
    case TUNING_RULE_ZN_CLASSIC:
        info->name = "Ziegler-Nichols Classic PID";
        info->reference = "Ziegler & Nichols, Trans. ASME, 1942";
        info->description = "Quarter-decay ratio, ~25% overshoot";
        info->target_Ms = 2.0; info->setpoint_vs_load = false; break;
    case TUNING_RULE_ZN_SOME_OVERSHOOT:
        info->name = "Z-N Some Overshoot PI";
        info->reference = "Ziegler & Nichols, Trans. ASME, 1942";
        info->description = "Moderate overshoot, faster than no-overshoot";
        info->target_Ms = 2.2; info->setpoint_vs_load = false; break;
    case TUNING_RULE_ZN_NO_OVERSHOOT:
        info->name = "Z-N No Overshoot P";
        info->reference = "Ziegler & Nichols, Trans. ASME, 1942";
        info->description = "P-only, conservative, steady-state error";
        info->target_Ms = 2.5; info->setpoint_vs_load = false; break;
    case TUNING_RULE_TYREUS_LUYBEN:
        info->name = "Tyreus-Luyben PID";
        info->reference = "Tyreus & Luyben, IECR, 1992";
        info->description = "Conservative tuning for chemical processes";
        info->target_Ms = 1.7; info->setpoint_vs_load = true; break;
    case TUNING_RULE_AMIGO:
        info->name = "AMIGO PID";
        info->reference = "Astrom & Hagglund, CEP, 2004";
        info->description = "Ms-constrained optimization, Ms=1.4";
        info->target_Ms = 1.4; info->setpoint_vs_load = false; break;
    case TUNING_RULE_COHEN_COON:
        info->name = "Cohen-Coon PID";
        info->reference = "Cohen & Coon, Trans. ASME, 1953";
        info->description = "FOPDT-based, good for dead-time processes";
        info->target_Ms = 1.9; info->setpoint_vs_load = true; break;
    case TUNING_RULE_CHR_SERVO_0:
        info->name = "CHR Servo 0% Overshoot PI";
        info->reference = "Chien, Hrones & Reswick, Trans. ASME, 1952";
        info->description = "Setpoint tracking, no overshoot";
        info->target_Ms = 1.8; info->setpoint_vs_load = false; break;
    case TUNING_RULE_CHR_SERVO_20:
        info->name = "CHR Servo 20% Overshoot PID";
        info->reference = "Chien, Hrones & Reswick, Trans. ASME, 1952";
        info->description = "Setpoint tracking, 20% overshoot allowed";
        info->target_Ms = 1.6; info->setpoint_vs_load = false; break;
    case TUNING_RULE_CHR_REGULATORY:
        info->name = "CHR Regulatory PID";
        info->reference = "Chien, Hrones & Reswick, Trans. ASME, 1952";
        info->description = "Load disturbance rejection optimized";
        info->target_Ms = 1.5; info->setpoint_vs_load = true; break;
    case TUNING_RULE_IMC_AGGRESSIVE:
        info->name = "IMC Aggressive PID";
        info->reference = "Rivera, Morari & Skogestad, IECC, 1986";
        info->description = "Lambda=L, fast response, lower robustness";
        info->target_Ms = 1.3; info->setpoint_vs_load = false; break;
    case TUNING_RULE_IMC_MODERATE:
        info->name = "IMC Moderate PID";
        info->reference = "Rivera, Morari & Skogestad, IECC, 1986";
        info->description = "Lambda=2L, balanced speed/robustness";
        info->target_Ms = 1.6; info->setpoint_vs_load = false; break;
    case TUNING_RULE_IMC_CONSERVATIVE:
        info->name = "IMC Conservative PID";
        info->reference = "Rivera, Morari & Skogestad, IECC, 1986";
        info->description = "Lambda=3L, slow, robust to model error";
        info->target_Ms = 1.9; info->setpoint_vs_load = true; break;
    case TUNING_RULE_SIMC:
        info->name = "SIMC PI";
        info->reference = "Skogestad, JPC, 2003";
        info->description = "Simple IMC, good for integrating processes";
        info->target_Ms = 1.6; info->setpoint_vs_load = true; break;
    case TUNING_RULE_ASTROM_CONSERV:
        info->name = "Astrom Conservative PID";
        info->reference = "Astrom & Hagglund, PID Controllers, 1995";
        info->description = "Dead-time dominant, setpoint weighting b<1";
        info->target_Ms = 1.4; info->setpoint_vs_load = true; break;
    default:
        info->name = "Custom Tuning Rule";
        info->reference = "User Defined";
        info->description = "User-specified tuning parameters";
        info->target_Ms = 2.0; info->setpoint_vs_load = false; break;
    }
}

double tuning_rule_iae_servo(pid_params_t *params,
    const fopdt_model_t *model, double Ts, double sim_time,
    double sp_change) {
    if (!params || !model || Ts <= 0.0 || sim_time <= 0.0)
        return 1e300;
    int n = (int)(sim_time / Ts);
    if (n < 10) return 1e300;
    double y = 0.0, u = 0.0, I = 0.0, Df = 0.0;
    double iae = 0.0;
    int delay_steps = (int)ceil(model->L / Ts);
    double u_delayed = 0.0;
    int i;
    for (i = 0; i < n; i++) {
        if (i >= delay_steps) u_delayed = u;
        double a = exp(-Ts / model->T);
        y = a * y + model->K * (1.0 - a) * u_delayed;
        double sp = (i < n/4) ? 0.0 : sp_change;
        double e = sp - y;
        iae += fabs(e) * Ts;
        double P = params->Kp * (params->b * sp - y);
        I += params->Kp / params->Ti * e * Ts;
        if (I > params->u_max) I = params->u_max;
        if (I < params->u_min) I = params->u_min;
        double Df_new = params->Td/(params->Td+params->N*Ts)*Df
                      - params->Kp*params->Td*params->N/(params->Td+params->N*Ts)*(0.0);
        Df = Df_new;
        u = P + I + Df;
        if (u > params->u_max) u = params->u_max;
        if (u < params->u_min) u = params->u_min;
        /* e_old removed */
    }
    return iae;
}
double tuning_rule_iae_load(pid_params_t *params, const fopdt_model_t *model,
    double Ts, double sim_time, double load_step) {
    if (!params || !model || Ts <= 0.0) return 1e300;
    int n = (int)(sim_time / Ts); if (n < 100) return 1e300;
    double y = 0.0, u = 0.0, I = 0.0, Df = 0.0;
    double iae = 0.0;
    int delay_steps = (int)ceil(model->L / Ts);
    double *ubuf = (double *)calloc(delay_steps + 2, sizeof(double));
    if (!ubuf) return 1e300;
    int dptr = 0, i;
    for (i = 0; i < n; i++) {
        double u_delayed = ubuf[dptr];
        ubuf[dptr] = u; dptr = (dptr + 1) % (delay_steps + 2);
        double a = exp(-Ts / model->T);
        y = a * y + model->K * (1.0 - a) * u_delayed;
        if (i == n/2) u += load_step;
        double e = 0.0 - y;
        iae += fabs(e) * Ts;
        double P = params->Kp * (params->b * 0.0 - y);
        I += params->Kp / params->Ti * e * Ts;
        if (I > params->u_max) I = params->u_max;
        if (I < params->u_min) I = params->u_min;
        u = P + I;
        if (u > params->u_max) u = params->u_max;
        if (u < params->u_min) u = params->u_min;
        (void)Df;
    }
    free(ubuf); return iae;
}

void tuning_rule_recommend(const tuning_rule_t *rules, int n_rules,
    const fopdt_model_t *model, double Ts, bool minimize_load,
    tuning_rule_t *best_rule, double *best_iae) {
    if (!rules || n_rules <= 0 || !model || !best_rule || !best_iae) return;
    *best_iae = 1e300; *best_rule = TUNING_RULE_ZN_CLASSIC;
    int i;
    for (i = 0; i < n_rules; i++) {
        pid_params_t params = tuning_rule_apply(rules[i], 1.0, 10.0, model, Ts);
        double iae;
        if (minimize_load)
            iae = tuning_rule_iae_load(&params, model, Ts, 100.0, 5.0);
        else
            iae = tuning_rule_iae_servo(&params, model, Ts, 100.0, 1.0);
        if (iae < *best_iae) { *best_iae = iae; *best_rule = rules[i]; }
    }
}