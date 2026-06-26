#ifndef RELAY_PID_TUNING_RULES_H
#define RELAY_PID_TUNING_RULES_H

/**
 * @file    relay_pid_tuning_rules.h
 * @brief   PID Tuning Rules from Relay Experiment L4/L5
 *
 * Converts the relay feedback experiment results (Ku, Pu) into PID
 * controller parameters (Kp, Ti, Td) using various tuning rules.
 * Each rule represents a different trade-off between performance
 * and robustness.
 *
 * Knowledge Mapping:
 *   L4 (Standards):  Ziegler-Nichols (1942), Tyreus-Luyben (1992),
 *                     Cohen-Coon (1953), Astrom-Hagglund (1995),
 *                     Chien-Hrones-Reswick (1952)
 *   L5 (Algorithms): PID parameter calculation, setpoint weighting,
 *                     derivative filter, anti-windup configuration
 *
 * References:
 *   Ziegler & Nichols, Trans. ASME, 1942.
 *   Tyreus & Luyben, IECR, 1992.
 *   Astrom & Hagglund, PID Controllers, 1995, Ch.4-5.
 *   O'Dwyer, "Handbook of PI and PID Controller Tuning Rules", 3rd Ed., 2009.
 */

#include <stdbool.h>
#include <stddef.h>
#include "relay_feedback_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1  PID Parameter Structure
 * ========================================================================= */

typedef struct {
    double Kp;
    double Ti;
    double Td;
    double Ki;
    double Kd;
    double N;
    double b;
    double c;
    double Tt;
    double u_min;
    double u_max;
} pid_params_t;

/* =========================================================================
 * L1  Tuning Rule Enumeration
 * ========================================================================= */

typedef enum {
    TUNING_RULE_ZN_CLASSIC       = 0,
    TUNING_RULE_ZN_SOME_OVERSHOOT = 1,
    TUNING_RULE_ZN_NO_OVERSHOOT  = 2,
    TUNING_RULE_TYREUS_LUYBEN    = 3,
    TUNING_RULE_AMIGO            = 4,
    TUNING_RULE_COHEN_COON       = 5,
    TUNING_RULE_CHR_SERVO_0      = 6,
    TUNING_RULE_CHR_SERVO_20     = 7,
    TUNING_RULE_CHR_REGULATORY   = 8,
    TUNING_RULE_IMC_AGGRESSIVE   = 9,
    TUNING_RULE_IMC_MODERATE     = 10,
    TUNING_RULE_IMC_CONSERVATIVE = 11,
    TUNING_RULE_SIMC             = 12,
    TUNING_RULE_ASTROM_CONSERV   = 13,
    TUNING_RULE_CUSTOM           = 14
} tuning_rule_t;

typedef struct {
    tuning_rule_t rule;
    const char   *name;
    const char   *reference;
    const char   *description;
    double        target_Ms;
    bool          setpoint_vs_load;
} tuning_rule_info_t;

/* =========================================================================
 * L4/L5  Ziegler-Nichols Tuning Rules
 *
 * Ziegler & Nichols (1942) derived their rules empirically from
 * the ultimate sensitivity method:
 *   1. Set Ti = inf, Td = 0 (P-only control)
 *   2. Increase Kp until sustained oscillation at Ku, period Pu
 *   3. Set PID parameters from table
 *
 * The relay feedback method replaces step 1-2 with an automated
 * relay experiment that directly yields Ku and Pu.
 * ========================================================================= */

/**
 * Classic Ziegler-Nichols PID tuning (quarter-decay ratio).
 *
 *   Kp = 0.6 * Ku
 *   Ti = 0.5 * Pu
 *   Td = 0.125 * Pu
 *
 * Characteristics: Fast response, ~25% overshoot, quarter-decay ratio.
 * This is the most widely known and used tuning rule.
 *
 * Reference: Ziegler & Nichols 1942, Table III
 * Complexity: O(1)
 */
pid_params_t zn_classic_pid(double Ku, double Pu, double Ts);

/**
 * Ziegler-Nichols "some overshoot" PI tuning.
 *
 *   Kp = 0.45 * Ku,  Ti = 0.83 * Pu
 *
 * Characteristics: No overshoot but slower response.
 *
 * Reference: Ziegler & Nichols 1942, Table I
 * Complexity: O(1)
 */
pid_params_t zn_some_overshoot_pi(double Ku, double Pu, double Ts);

/**
 * Ziegler-Nichols "no overshoot" P control.
 *
 *   Kp = 0.5 * Ku
 *
 * Characteristics: Conservative, no overshoot, steady-state error.
 *
 * Reference: Ziegler & Nichols 1942, Table II
 * Complexity: O(1)
 */
pid_params_t zn_no_overshoot_p(double Ku, double Pu, double Ts);

/* =========================================================================
 * L4/L5  Tyreus-Luyben Tuning (1992)
 *
 * Tyreus & Luyben proposed more conservative tuning for chemical
 * process control, emphasizing robustness over speed.
 *
 *   Kp = 0.45 * Ku  (PI)
 *   Ti = 2.2 * Pu
 *
 *   Kp = 0.3 * Ku   (PID with D on PV)
 *   Ti = 2.2 * Pu
 *   Td = Pu / 6.3
 *
 * These settings yield less oscillatory responses suitable for
 * processes with long dead times or integrating character.
 *
 * Reference: Tyreus & Luyben, IECR 31, 1992.
 * ========================================================================= */

/**
 * Tyreus-Luyben PI tuning (more conservative than Z-N).
 *
 * Reference: Tyreus & Luyben, IECR 1992
 * Complexity: O(1)
 */
pid_params_t tyreus_luyben_pi(double Ku, double Pu, double Ts);

/**
 * Tyreus-Luyben PID tuning with derivative on PV.
 *
 * Reference: Tyreus & Luyben, IECR 1992
 * Complexity: O(1)
 */
pid_params_t tyreus_luyben_pid(double Ku, double Pu, double Ts);

/* =========================================================================
 * L4/L5  AMIGO Tuning (Astrom-Hagglund, 2004)
 *
 * Approximate M-constrained Integral Gain Optimization (AMIGO)
 * tunes for a specified maximum sensitivity Ms, typically Ms=1.4.
 * The tuning rules are derived from extensive optimization over
 * a test batch of representative processes.
 *
 * Reference: Astrom & Hagglund, Control Engineering Practice, 2004.
 * ========================================================================= */

/**
 * AMIGO PI tuning.
 *
 * Uses Ms=1.4 as default trade-off between performance and robustness.
 *
 * Reference: Astrom & Hagglund, CEP 2004
 * Complexity: O(1)
 */
pid_params_t amigo_pi(double Ku, double Pu, double Ts);

/**
 * AMIGO PID tuning.
 *
 * Reference: Astrom & Hagglund, CEP 2004
 * Complexity: O(1)
 */
pid_params_t amigo_pid(double Ku, double Pu, double Ts);

/* =========================================================================
 * L4/L5  Cohen-Coon Tuning (1953)
 *
 * Cohen & Coon derived tuning rules based on FOPDT model parameters
 * (K, T, L) rather than Ku/Pu. Since the relay experiment yields
 * Ku/Pu directly, we provide the conversion:
 *   Ku ≈ 2 / (K * sqrt(1 + (omega_u*T)^2))  →  iterative solution
 *
 * If a FOPDT model is available, use the FOPDT-based Cohen-Coon rules
 * directly; otherwise the Ku/Pu-based rules here are approximate.
 *
 * Reference: Cohen & Coon, Trans. ASME, 1953.
 * ========================================================================= */

/**
 * Cohen-Coon PI tuning from Ku/Pu (approximate conversion).
 *
 * Complexity: O(1)
 */
pid_params_t cohen_coon_pi(double Ku, double Pu, double Ts);

/**
 * Cohen-Coon PID tuning from Ku/Pu (approximate conversion).
 *
 * Complexity: O(1)
 */
pid_params_t cohen_coon_pid(double Ku, double Pu, double Ts);

/* =========================================================================
 * L4/L5  Chien-Hrones-Reswick (CHR) Tuning (1952)
 *
 * CHR provides separate rules for setpoint tracking (servo) and
 * load disturbance rejection (regulatory), with 0% and 20% overshoot
 * variants.
 *
 * Reference: Chien, Hrones & Reswick, Trans. ASME, 1952.
 * ========================================================================= */

/**
 * CHR setpoint tracking with 0% overshoot (PI).
 *
 * Complexity: O(1)
 */
pid_params_t chr_servo_0_pi(double Ku, double Pu, double Ts);

/**
 * CHR setpoint tracking with 20% overshoot (PID).
 *
 * Complexity: O(1)
 */
pid_params_t chr_servo_20_pid(double Ku, double Pu, double Ts);

/**
 * CHR regulatory (load disturbance) PID.
 *
 * Complexity: O(1)
 */
pid_params_t chr_regulatory_pid(double Ku, double Pu, double Ts);

/* =========================================================================
 * L5  IMC-Based Tuning
 * ========================================================================= */

/**
 * IMC-based PID tuning at three aggressiveness levels.
 * Requires FOPDT model parameters (K, T, L).
 *
 * IMC filter time constant lambda:
 *   Aggressive:   lambda = L        (fast, less robust)
 *   Moderate:     lambda = 2*L      (balanced)
 *   Conservative: lambda = 3*L      (slow, very robust)
 *
 * Reference: Rivera, Morari & Skogestad, IECC 1986.
 * Complexity: O(1)
 */
pid_params_t imc_pid_fopdt(const fopdt_model_t *model, double lambda,
                           double Ts, bool use_derivative);

/* =========================================================================
 * L5  SIMC Tuning (Skogestad, 2003)
 * ========================================================================= */

/**
 * SIMC (Simple Internal Model Control) tuning for FOPDT processes.
 *
 *   Kp = T / (K * (Tc + L))
 *   Ti = min(T, 4*(Tc+L))
 *   Td = 0 for PI; Td = T2 for cascade PID
 *
 * where Tc = L (tight) to 2*L (smooth), typically Tc = L.
 *
 * Reference: Skogestad, JPC 2003.
 * Complexity: O(1)
 */
pid_params_t simc_pid_fopdt(const fopdt_model_t *model, double Tc, double Ts);

/* =========================================================================
 * L5  Astrom Conservative Tuning
 * ========================================================================= */

/**
 * Astrom-Hagglund conservative tuning for dominant dead-time processes.
 *
 * Designed for processes where L/T > 0.5 (dead-time dominant).
 * Uses setpoint weighting (b < 1) to reduce overshoot.
 *
 * Reference: Astrom & Hagglund 1995, Section 5.4
 * Complexity: O(1)
 */
pid_params_t astrom_conservative_pid(double Ku, double Pu,
                                     double L_over_T, double Ts);

/* =========================================================================
 * L5  Tuning Rule Selector and Comparator
 * ========================================================================= */

/**
 * Apply a specific tuning rule to compute PID parameters from Ku/Pu.
 *
 * Complexity: O(1)
 */
pid_params_t tuning_rule_apply(tuning_rule_t rule,
                               double Ku, double Pu,
                               const fopdt_model_t *model,
                               double Ts);

/**
 * Get metadata for a tuning rule (name, reference, description).
 *
 * Complexity: O(1)
 */
void tuning_rule_get_info(tuning_rule_t rule, tuning_rule_info_t *info);

/**
 * Compute the integrated absolute error (IAE) index for a given
 * tuning rule applied to a FOPDT process (simulated).
 *
 * IAE = integral(|SP - PV| dt), lower is better for servo.
 *
 * Complexity: O(n_sim_steps)
 */
double tuning_rule_iae_servo(pid_params_t *params,
                             const fopdt_model_t *model,
                             double Ts, double sim_time, double sp_change);

/**
 * Compute the integrated absolute error for load disturbance.
 * Disturbance step applied to process input after settling.
 *
 * Complexity: O(n_sim_steps)
 */
double tuning_rule_iae_load(pid_params_t *params,
                            const fopdt_model_t *model,
                            double Ts, double sim_time, double load_step);

/**
 * Recommend the best tuning rule among tested rules for a given
 * process model, minimizing IAE_servo or IAE_load.
 *
 * @param rules        Array of tuning rules to evaluate
 * @param n_rules      Number of rules in array
 * @param model        Process model for simulation
 * @param Ts           Sample period
 * @param minimize_load If true, minimize IAE_load; else minimize IAE_servo
 * @param best_rule    [out] Best performing rule
 * @param best_iae     [out] IAE of the best rule
 *
 * Complexity: O(n_rules * n_sim_steps)
 */
void tuning_rule_recommend(const tuning_rule_t *rules, int n_rules,
                           const fopdt_model_t *model, double Ts,
                           bool minimize_load,
                           tuning_rule_t *best_rule, double *best_iae);

#ifdef __cplusplus
}
#endif

#endif /* RELAY_PID_TUNING_RULES_H */