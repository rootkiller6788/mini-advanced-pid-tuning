#ifndef MIMO_PID_CONTROLLER_H
#define MIMO_PID_CONTROLLER_H

/**
 * @file    mimo_pid_controller.h
 * @brief   MIMO PID Controller with Decoupling — L2/L3/L5
 *
 * Implements a multi-loop PID controller for MIMO systems with
 * integrated decoupling. Each loop runs an independent ISA-form
 * PID algorithm, and the outputs are transformed through the
 * decoupling matrix before being applied to the plant.
 *
 * Control Architecture:
 *
 *   r[k] ──→[ PID₁ ]──→ u_c1 ──╮
 *   r[k] ──→[ PID₂ ]──→ u_c2 ──┼──→[ D ]──→ u₁ ──→[ Plant ]──→ y₁
 *   r[k] ──→[ PID₃ ]──→ u_c3 ──╯            u₂            y₂
 *   ...                                      ...           ...
 *                                             uₙ            yₙ
 *
 * Knowledge Mapping:
 *   L2 (Concepts):  Multi-loop control, decoupled PID, anti-windup for
 *                    MIMO, bumpless transfer, loop interaction handling
 *   L3 (Structures): ISA-form PID discretization, MIMO control structure,
 *                    decoupling integration
 *   L5 (Algorithms): Discrete-time PID with anti-windup, back-calculation
 *                    tracking, setpoint weighting, derivative filtering
 *                    for MIMO applications
 *
 * PID Algorithm (ISA Standard Form, discrete-time, velocity form):
 *   Δu[n] = Kp * ( (e[n] - e[n-1]) + (Ts/Ti)*e[n] + (Td/Ts)*(y_f[n] - 2*y_f[n-1] + y_f[n-2]) )
 *
 * with:
 *   - Setpoint weighting: e[n] = β*r[n] - y[n]  (β ∈ [0,1])
 *   - Derivative on PV: d_filtered uses γ*r[n] - y[n] (γ ∈ [0,1])
 *   - Anti-windup (back-calculation): I term limited by (u_lim - u_calc)/Tt
 *   - Output rate limiting: |u[n] - u[n-1]| ≤ rate_limit * Ts
 *
 * References:
 *   Åström, K.J. & Hägglund, T. (1995) "PID Controllers: Theory,
 *     Design, and Tuning", 2nd ed., ISA.
 *   Seborg, D.E. et al. (2016), Ch. 8, 17
 *   Luyben, W.L. (1990), Ch. 13 "Multivariable Control"
 */

#include "decoupling_core.h"
#include "decoupling_matrix.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * MIMO PID Controller Configuration Options
 * ========================================================================= */

/** PID form selection. */
typedef enum {
    PID_FORM_ISA_STANDARD   = 0,  /** ISA standard (non-interacting): Kp(1+1/Ti s+Td s) */
    PID_FORM_PARALLEL       = 1,  /** Parallel/ideal: Kp + Ki/s + Kd s */
    PID_FORM_SERIES         = 2   /** Series/interacting: Kp'(1+1/Ti's)(1+Td's) */
} pid_form_t;

/** Anti-windup method. */
typedef enum {
    AW_METHOD_CLAMPING      = 0,  /** Simple output clamping */
    AW_METHOD_BACK_CALC     = 1,  /** Back-calculation (Åström-Hägglund) */
    AW_METHOD_CONDITIONAL   = 2   /** Conditional integration (only when saturating) */
} anti_windup_method_t;

/** MIMO PID controller configuration. */
typedef struct {
    int        n_loops;
    double     sample_time;              /** Controller sample time Ts (seconds) */
    pid_form_t pid_form;                 /** PID algorithm form */
    anti_windup_method_t aw_method;      /** Anti-windup strategy */
    double     default_beta;             /** Default setpoint weight (0-1) */
    double     default_gamma;            /** Default derivative setpoint weight (0-1) */
    double     default_n_filter;         /** Default derivative filter coefficient N */
    double     default_tracking_time;    /** Default back-calc tracking time Tt */
    bool       enable_decoupling;        /** Enable decoupling matrix application */
    bool       enable_pairing;           /** Enable pairing (permutation) */
} mimo_pid_config_t;

/* =========================================================================
 * MIMO PID Runtime State
 * ========================================================================= */

/** Runtime state for a single PID loop (per-sample storage). */
typedef struct {
    double prev_error;            /** e[k-1] */
    double integral;              /** I[k] (accumulated integral) */
    double prev_filtered_d;       /** Filtered derivative from previous sample */
    double prev_pv;               /** y[k-1] for derivative computation */
    double prev_output;           /** u[k-1] (for rate limiting) */
    double tracking_term;         /** Back-calculation tracking accumulator */
    bool   is_saturated_high;     /** Output was at upper limit */
    bool   is_saturated_low;      /** Output was at lower limit */
} pid_runtime_t;

/** Full MIMO PID runtime state for all loops. */
typedef struct {
    pid_runtime_t loop_state[MIMO_MAX_SIZE];
    double        decoupled_u[MIMO_MAX_SIZE];  /** u after decoupling */
    double        raw_u[MIMO_MAX_SIZE];        /** u before decoupling (PID output) */
} mimo_pid_runtime_t;

/* =========================================================================
 * MIMO PID Control API
 * ========================================================================= */

/**
 * Initialize the MIMO PID controller with default configuration.
 *
 * Defaults:
 *   - PID form: ISA Standard
 *   - Anti-windup: Back-calculation with Tt = max(Ti, Td)
 *   - Sample time: 0.1 seconds
 *   - Setpoint weight β = 1.0, γ = 0.0 (D on PV only)
 *   - Derivative filter N = 8
 *
 * Complexity: O(1) + O(n_loops) for loop init
 */
void mimo_pid_config_init(mimo_pid_config_t *cfg, int n_loops, double sample_time);

/**
 * Configure an individual PID loop with tuning parameters.
 *
 * The loop is assigned to control output output_index using input
 * input_index (based on RGA pairing).
 *
 * Complexity: O(1)
 */
void mimo_pid_set_loop(mimo_pid_controller_t *mpc, int loop_idx,
                       int output_index, int input_index,
                       double kp, double ti, double td,
                       double setpoint, double out_min, double out_max);

/**
 * Set the I/O pairing for the MIMO controller (results of RGA analysis).
 *
 * Complexity: O(n_loops)
 */
void mimo_pid_set_pairing(mimo_pid_controller_t *mpc, const pairing_config_t *pc);

/**
 * Set the decoupling matrix for the MIMO controller.
 *
 * Complexity: O(n²) — copies matrix
 */
void mimo_pid_set_decoupler(mimo_pid_controller_t *mpc,
                            const decoupling_matrix_t *dm);

/**
 * Perform one sample of the MIMO PID control computation.
 *
 * For each loop i:
 *   1. Compute error e_i[k] = r_i[k] - y_i[k]
 *   2. Compute PID output u_c,i[k] using discrete PID algorithm
 *   3. Apply anti-windup
 *   4. Rate-limit the output
 *
 * Then, if decoupling is enabled:
 *   5. u[k] = D × u_c[k]  (decoupling transformation)
 *   6. Apply output limits to the decoupled outputs
 *
 * Finally, if pairing is enabled:
 *   7. Permute u[k] to match the physical input ordering
 *
 * Complexity: O(n_loops) for PID + O(n²) for decoupling
 * @param mpc      MIMO PID controller
 * @param runtime  Runtime state (persistent across calls)
 * @param setpoints Current setpoints r[k] (length = n_loops)
 * @param measurements Current measurements y[k] (length = n_loops)
 * @param outputs  Output: plant inputs u[k] (length = n_inputs)
 */
void mimo_pid_control(mimo_pid_controller_t *mpc,
                      mimo_pid_runtime_t *runtime,
                      const double *setpoints,
                      const double *measurements,
                      double *outputs);

/**
 * Reset the runtime state of the MIMO PID controller.
 * All integrators are reset to zero.
 *
 * Complexity: O(n_loops)
 */
void mimo_pid_reset(mimo_pid_runtime_t *runtime);

/**
 * Perform a single PID loop computation (SISO fallback).
 *
 * ISA standard discrete PID algorithm:
 *   P[n] = Kp * (β * r[n] - y[n])
 *   I[n] = I[n-1] + (Kp * Ts / Ti) * e[n]
 *   D[n] = Kp * Td * (γ*r[n] - y[n] - γ*r[n-1] + y[n-1]) / Ts
 *   u[n] = P[n] + I[n] + D[n]
 *
 * With derivative filtering (N):
 *   D_f[n] = (Td/(Td+N*Ts)) * D_f[n-1] + (Kp*Td*N/(Td+N*Ts)) * (d[n] - d[n-1])
 *
 * Anti-windup (back-calculation):
 *   if u_sat ≠ u:  I[n] = I[n] + (Ts/Tt) * (u_sat - u)
 *
 * Complexity: O(1) per loop
 * @param loop     Loop configuration
 * @param state    Runtime state (persistent)
 * @param setpoint Current setpoint r[k]
 * @param measurement Current measurement y[k]
 * @param output   Output computed plant input
 */
void mimo_pid_single_loop(mimo_pid_loop_t *loop, pid_runtime_t *state,
                          double setpoint, double measurement, double *output);

/**
 * Tune all loops simultaneously using the BLT (Biggest Log-Modulus) method.
 *
 * The BLT method (Luyben 1986) provides a systematic approach to detuning
 * individual Ziegler-Nichols tuned loops to ensure multi-loop stability.
 *
 * Algorithm:
 *   1. Design each loop independently using ZN tuning
 *   2. Define detuning factor F (start with F=2)
 *   3. For each loop: Kc = Kc_zn / F, Ti = F * Ti_zn
 *   4. Compute the multivariable closed-loop log modulus L_cm
 *   5. Adjust F until L_cm ≈ 2N dB (N = number of loops)
 *
 * Complexity: O(n_loops × n_iterations)
 * @param blt       BLT tuning state and result
 * @param mpc       MIMO controller (loops modified in place)
 * @param K         Plant steady-state gain
 * @param max_iter  Maximum iterations for F search
 */
void mimo_pid_blt_tune(blt_tuning_result_t *blt,
                       mimo_pid_controller_t *mpc,
                       const gain_matrix_t *K,
                       int max_iter);

/**
 * Design loops sequentially (Sequential Loop Closing method).
 *
 * Algorithm:
 *   for i = 1 to n:
 *     1. Close loop i (design PID for effective transfer function)
 *     2. For remaining loops j > i: recompute effective transfer
 *        function G_j_eff incorporating the effect of closed loop i
 *     3. Continue to next loop
 *
 * Advantage: Directly accounts for loop interactions as loops close.
 * Disadvantage: Loop ordering matters.
 *
 * Complexity: O(n_loops × (n_loops-i) × n³)
 * Reference: Hovd & Skogestad (1994), Automatica, 30(1):65-78
 */
void mimo_pid_sequential_design(mimo_pid_controller_t *mpc,
                                sequential_loop_state_t *sls,
                                const gain_matrix_t *K);

/**
 * Bumpless transfer: smoothly transition the MIMO PID controller from
 * manual to automatic mode. The integral terms are adjusted so that
 * the controller output matches the current manual output.
 *
 * Complexity: O(n_loops)
 * @param manual_outputs  Current manual outputs
 */
void mimo_pid_bumpless_transfer(mimo_pid_controller_t *mpc,
                                mimo_pid_runtime_t *runtime,
                                const double *manual_outputs);

/**
 * Print the current state of the MIMO PID controller for diagnostics.
 * Complexity: O(n_loops)
 */
void mimo_pid_print_state(const mimo_pid_controller_t *mpc,
                          const mimo_pid_runtime_t *runtime);

#ifdef __cplusplus
}
#endif

#endif /* MIMO_PID_CONTROLLER_H */
