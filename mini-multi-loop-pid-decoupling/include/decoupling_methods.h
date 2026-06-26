#ifndef DECOUPLING_METHODS_H
#define DECOUPLING_METHODS_H

/**
 * @file    decoupling_methods.h
 * @brief   Decoupling Method Implementations — L5/L6/L7
 *
 * Complete implementations of all major decoupling techniques for
 * multi-loop PID control systems, including canonical applications
 * to industrial processes.
 *
 * Knowledge Mapping:
 *   L5 (Algorithms):  Static, simplified dynamic, ideal dynamic,
 *                     inverted, SVD-based, IMC-based, and partial
 *                     decoupling algorithms
 *   L6 (Problems):    Application to Wood-Berry column, chemical reactor,
 *                     and HVAC multi-zone
 *   L7 (Applications): Industrial implementation considerations
 *
 * Decoupling Methods Taxonomy:
 *   1. Static Decoupling — D = K^{-1} (DC inverse)
 *   2. Simplified Dynamic — Diagonal = 1, off-diagonal = -G_ij/G_ii
 *   3. Ideal Dynamic — D(s) = G(s)^{-1} (full inverse)
 *   4. Inverted Decoupling — Feedback structure (Wade 1997)
 *   5. SVD Decoupling — Minimum norm pseudo-inverse
 *   6. IMC Decoupling — Internal model control framework
 *   7. Partial Decoupling — Decouple only the worst interactions
 *
 * References:
 *   Bristol, E.H. (1966) IEEE Trans. AC
 *   Wade, H.L. (1997) ISA Transactions
 *   Skogestad & Postlethwaite (2005), Ch. 10
 *   Luyben (1990), Ch. 13
 */

#include "decoupling_core.h"
#include "decoupling_matrix.h"
#include "relative_gain_array.h"
#include "mimo_pid_controller.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * Step-Response Simulation — L5
 * ========================================================================= */

/**
 * Simulate one time step of a FOPDT model response.
 *   y = K * (1 - exp(-(t-θ)/τ)) for t >= θ
 *
 * Uses discrete-time approximation:
 *   y[k] = exp(-Ts/τ) * y[k-1] + K * (1 - exp(-Ts/τ)) * u[k - θ/Ts]
 *
 * Complexity: O(1)
 * @param model  FOPDT model parameters
 * @param u      Current input
 * @param y_prev Previous output y[k-1]
 * @param Ts     Sample time (seconds)
 * @param t      Current time (seconds)
 * @return       New output y[k]
 */
double decoupling_fopdt_step(const fopdt_model_t *model,
                             double u, double y_prev,
                             double Ts, double t);

/**
 * Simulate one time step of the full MIMO plant response.
 *
 * Complexity: O(n_outputs × n_inputs)
 * @param mimo       MIMO TF model
 * @param u          Input vector (length n_inputs)
 * @param y_prev     Previous output vector (length n_outputs)
 * @param y_out      Output: new output vector
 * @param Ts         Sample time
 * @param t          Current time
 * @param dead_buf   Dead-time buffer (persistent, caller allocates)
 */
void decoupling_mimo_step(const mimo_tf_model_t *mimo,
                          const double *u, const double *y_prev,
                          double *y_out, double Ts, double t,
                          double *dead_buf);

/**
 * Run a closed-loop simulation of the MIMO system with decoupling.
 * Returns performance metrics.
 *
 * Complexity: O(n_steps × (n_loops + n²))
 * @param mpc      Configured MIMO PID controller
 * @param G        Plant model
 * @param runtime  PID runtime state (will be modified)
 * @param setpoints Setpoint trajectory [n_loops × n_steps]
 * @param T        Total simulation time
 * @param Ts       Sample time
 * @param perf     Output: decoupling performance record
 * @return         Number of steps simulated
 */
int decoupling_closed_loop_sim(mimo_pid_controller_t *mpc,
                               const mimo_tf_model_t *G,
                               mimo_pid_runtime_t *runtime,
                               const double *setpoints,
                               double T, double Ts,
                               decoupling_performance_t *perf);

/* =========================================================================
 * Decoupling Method Selection — L5
 * ========================================================================= */

/**
 * Automatically select the best decoupling method based on system
 * characteristics:
 *
 * Decision Criteria:
 *   - RGA condition number κ_Λ determines need for decoupling
 *   - κ_Λ < 2: No decoupling needed (diagonal pairing sufficient)
 *   - 2 ≤ κ_Λ < 10: Simplified static decoupling
 *   - 10 ≤ κ_Λ < 50: Static + dynamic decoupling
 *   - κ_Λ ≥ 50: SVD-based or IMC decoupling (robust)
 *   - If condition number γ > 100: IMC for robustness
 *
 * Complexity: O(n³) — computes RGA and condition number
 * @param recommended Output: recommended decoupling type
 * @param K            Plant steady-state gain
 * @return             Severity score (0 = no interaction, 100 = severe)
 */
double decoupling_method_select(const gain_matrix_t *K,
                                decoupling_type_t *recommended);

/**
 * Apply the recommended decoupling method to a MIMO controller.
 * This performs the full decoupling design pipeline:
 *   1. Analyze interactions (RGA)
 *   2. Select optimal pairing
 *   3. Select decoupling method
 *   4. Design decoupling matrix
 *   5. Configure MIMO controller
 *
 * Complexity: O(n³)
 * @param mpc    MIMO controller (modified in place)
 * @param G      Plant TF model
 * @return       Interaction severity before decoupling
 */
double decoupling_auto_design(mimo_pid_controller_t *mpc,
                              const mimo_tf_model_t *G);

/* =========================================================================
 * Wood-Berry Column Decoupling — L6
 * ========================================================================= */

/**
 * Configure a MIMO PID controller for the Wood-Berry distillation column.
 *
 * The Wood-Berry column has RGA elements λ_11 = λ_22 = 2.01,
 * indicating moderate interaction. The recommended pairing is
 * y1-u1 (reflux→overhead), y2-u2 (steam→bottoms).
 *
 * Default tuning (based on BLT with F ≈ 2.5):
 *   Loop 1 (overhead):  Kc = 0.37, Ti = 10.0
 *   Loop 2 (bottoms):   Kc = -0.075, Ti = 9.2
 *
 * Complexity: O(1) — uses pre-computed optimal parameters
 * Reference: Luyben (1990), Table 13.1
 */
void decoupling_wood_berry_configure(mimo_pid_controller_t *mpc,
                                     decoupling_type_t method);

/**
 * Run a standard Wood-Berry column simulation:
 *   - t ∈ [0, 200] minutes
 *   - Setpoint change in overhead composition at t=10: +1%
 *   - Setpoint change in bottoms composition at t=100: -1%
 *
 * Complexity: O(n_steps)
 * @return Decoupling performance metrics
 */
decoupling_performance_t decoupling_wood_berry_simulate(void);

/* =========================================================================
 * Chemical Reactor Decoupling — L6
 * ========================================================================= */

/**
 * Configure a MIMO PID controller for the chemical reactor with jacket
 * temperature control.
 *
 * The reactor typically has stronger interaction than the Wood-Berry
 * column, making decoupling more critical.
 *
 * Complexity: O(1) — uses pre-computed optimal parameters
 */
void decoupling_reactor_configure(mimo_pid_controller_t *mpc,
                                  decoupling_type_t method);

/**
 * Run a standard reactor temperature control simulation.
 * Setpoint changes in reactor temperature.
 */
decoupling_performance_t decoupling_reactor_simulate(void);

/* =========================================================================
 * HVAC Multi-Zone Decoupling — L6
 * ========================================================================= */

/**
 * Configure a MIMO PID controller for the 3×3 HVAC multi-zone system.
 * Three zones share a common AHU supply air temperature.
 *
 * Complexity: O(1)
 */
void decoupling_hvac_configure(mimo_pid_controller_t *mpc,
                               decoupling_type_t method);

/**
 * Run a standard 3×3 HVAC simulation with zone temperature setpoint changes.
 */
decoupling_performance_t decoupling_hvac_simulate(void);

/* =========================================================================
 * Partial Decoupling — L5/L8
 * ========================================================================= */

/**
 * Design partial decoupling: only decouple the worst N_decouple interactions,
 * leaving the rest as simple PID loops.
 *
 * This is a practical engineering compromise — full decoupling can be
 * too sensitive to model errors, while partial decoupling provides
 * robustness by only attacking the most severe interactions.
 *
 * The worst interactions are identified by the magnitude of RGA elements
 * deviating from the identity matrix.
 *
 * Complexity: O(n³)
 * @param n_decouple  Number of interactions to decouple (1 to n²-n)
 */
bool decoupling_partial_design(decoupling_matrix_t *D,
                               const gain_matrix_t *K,
                               const rga_matrix_t *rga,
                               int n_decouple);

/**
 * Compute the decoupling effort distribution — which pairs require
 * the most decoupling action.
 *
 * Effort_ij = |D_ij - I_ij| when i ≠ j (off-diagonal)
 * Effort_ii = |D_ii - 1| (diagonal gain correction)
 *
 * Complexity: O(n²)
 * @param effort Output effort matrix (flat array, row-major)
 */
void decoupling_effort_distribution(const decoupling_matrix_t *D,
                                    double *effort);

/**
 * Compute the realizability index for a dynamic decoupling matrix.
 * A decoupler is realizable if:
 *   1. No negative deadtimes (no prediction)
 *   2. No improper transfer functions (numerator degree ≤ denominator)
 *   3. All poles are stable
 *
 * Complexity: O(n²)
 * @return Realizability score: 0 (unrealizable) to 1 (fully realizable)
 */
double decoupling_realizability_check(const decoupling_matrix_t *D,
                                      const mimo_tf_model_t *G);

/* =========================================================================
 * Integral Controllability — L4
 * ========================================================================= */

/**
 * Check integral controllability (Grosdidier et al., 1985).
 * A system is integrally controllable if there exists a diagonal
 * PI/PID controller that stabilizes the system.
 *
 * Necessary conditions:
 *   1. det(K) ≠ 0
 *   2. All RGA elements for paired variables are > 0
 *   3. The Niederlinski Index NI > 0
 *
 * For 2×2 systems, conditions 1-3 are also sufficient.
 *
 * Complexity: O(n³)
 * @return true if system passes integral controllability test
 */
bool decoupling_check_integral_controllability(const gain_matrix_t *K,
                                               const pairing_config_t *pairing);

/**
 * Compute the effective relative gain for each loop after decoupling.
 * The effective RGA should approach the identity matrix if decoupling
 * is successful.
 *
 * Complexity: O(n³)
 */
void decoupling_effective_rga(const gain_matrix_t *K,
                              const decoupling_matrix_t *D,
                              rga_matrix_t *eff_rga);

#ifdef __cplusplus
}
#endif

#endif /* DECOUPLING_METHODS_H */
