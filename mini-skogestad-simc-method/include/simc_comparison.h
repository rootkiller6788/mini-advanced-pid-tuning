/**
 * @file simc_comparison.h
 * @brief Comparison of SIMC with other PID tuning methods
 *
 * Provides implementations of alternative tuning methods (Ziegler-Nichols,
 * Cohen-Coon, IMC, AMIGO, Lambda) for comparison with SIMC. This enables
 * quantitative evaluation of the SIMC method's advantages.
 *
 * Knowledge: L4 Engineering Laws, L5 Algorithms
 * Reference: O'Dwyer (2009), "Handbook of PI and PID Controller Tuning Rules"
 */

#ifndef SIMC_COMPARISON_H
#define SIMC_COMPARISON_H

#include <stdio.h>
#include "simc_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L4: Ziegler-Nichols Tuning Methods
 * ========================================================================= */

/**
 * @brief Ziegler-Nichols open-loop (step response) method for PI
 *
 * Uses process reaction curve parameters (a, L) from step response:
 *   Kc = 0.9 / a
 *   tauI = 3 * L
 *
 * where a = k * L / tau (normalized slope), L = theta (apparent dead time)
 *
 * @param model    FOPDT model
 * @param pid      Output: ZN PI parameters (ideal form)
 * @return         0 on success
 *
 * Reference: Ziegler & Nichols (1942), Trans. ASME
 */
int simc_zn_open_loop_pi(const simc_fopdt_t *model,
                          simc_pid_params_t *pid);

/**
 * @brief Ziegler-Nichols open-loop method for PID
 *
 *   Kc = 1.2 / a
 *   tauI = 2 * L
 *   tauD = 0.5 * L
 *
 * Tends to produce oscillatory responses (quarter-decay ratio design).
 * SIMC generally provides better robustness.
 */
int simc_zn_open_loop_pid(const simc_fopdt_t *model,
                           simc_pid_params_t *pid);

/**
 * @brief Ziegler-Nichols closed-loop (ultimate sensitivity) method for PI
 *
 * Uses ultimate gain Ku and ultimate period Pu:
 *   Kc = 0.45 * Ku
 *   tauI = Pu / 1.2
 *
 * @param ku       Ultimate gain
 * @param pu       Ultimate period [seconds]
 * @param pid      Output: ZN PI parameters
 * @return         0 on success
 *
 * Reference: Ziegler & Nichols (1942)
 */
int simc_zn_closed_loop_pi(double ku, double pu, simc_pid_params_t *pid);

/**
 * @brief Ziegler-Nichols closed-loop method for PID
 *
 *   Kc = 0.6 * Ku
 *   tauI = Pu / 2
 *   tauD = Pu / 8
 */
int simc_zn_closed_loop_pid(double ku, double pu, simc_pid_params_t *pid);

/* =========================================================================
 * L4: Cohen-Coon Tuning Method
 * ========================================================================= */

/**
 * @brief Cohen-Coon PI tuning for FOPDT
 *
 * Designed to minimize various error criteria (IAE for load disturbances).
 * Uses the dimensionless ratio r = theta / tau.
 *
 *   a = k * theta / tau
 *   Kc = (1/a) * (0.9 + r/12)
 *   tauI = theta * (30 + 3*r) / (9 + 20*r)
 *
 * More aggressive than ZN for delay-dominant processes. SIMC with
 * tau_c = theta gives comparable or better results for most processes.
 *
 * @param model    FOPDT model
 * @param pid      Output: Cohen-Coon PI parameters
 * @return         0 on success
 *
 * Reference: Cohen & Coon (1953), Trans. ASME
 */
int simc_cohen_coon_pi(const simc_fopdt_t *model,
                        simc_pid_params_t *pid);

/**
 * @brief Cohen-Coon PID tuning for FOPDT
 *
 *   Kc = (1/a) * (4/3 + r/4)
 *   tauI = theta * (32 + 6*r) / (13 + 8*r)
 *   tauD = theta * 4 / (11 + 2*r)
 */
int simc_cohen_coon_pid(const simc_fopdt_t *model,
                         simc_pid_params_t *pid);

/* =========================================================================
 * L5: IMC-Based Tuning (General)
 * ========================================================================= */

/**
 * @brief IMC-PI tuning for FOPDT
 *
 * Direct IMC design (Morari & Zafiriou, 1989) with first-order filter.
 * The IMC filter time constant lambda plays the same role as tau_c in SIMC.
 *
 * For FOPDT with first-order IMC filter 1/(lambda*s+1):
 *   Kc = tau / (k * (lambda + theta))
 *   tauI = tau
 *
 * This is a special case of SIMC when tauI = tau (lag-dominant).
 * SIMC generalizes this with tauI = min(tau, 4*(lambda+theta)).
 *
 * @param model    FOPDT model
 * @param lambda   IMC filter time constant [seconds]
 * @param pid      Output: IMC-PI parameters
 * @return         0 on success
 *
 * Reference: Morari & Zafiriou (1989), "Robust Process Control"
 */
int simc_imc_pi(const simc_fopdt_t *model, double lambda,
                simc_pid_params_t *pid);

/**
 * @brief IMC-PID tuning for FOPDT with second-order filter
 *
 * Uses Pade approximation for delay to obtain PID structure.
 *
 * @param model    FOPDT model
 * @param lambda   IMC filter time constant
 * @param pid      Output: IMC-PID parameters
 */
int simc_imc_pid(const simc_fopdt_t *model, double lambda,
                 simc_pid_params_t *pid);

/* =========================================================================
 * L5: AMIGO Tuning Method
 * ========================================================================= */

/**
 * @brief AMIGO (Approximate M-constrained Integral Gain Optimization) PI tuning
 *
 * Developed by Astrom & Hagglund (2004) to maximize integral gain while
 * respecting an Ms constraint. Provides a good balance of performance
 * and robustness.
 *
 * For FOPDT with Ms = 1.4:
 *   Kc = (1/k) * (0.15 + 0.35*tau/theta - 1.44*theta^2/(tau+theta)^2)
 *   tauI = 0.35*tau + 6.85*theta^2/(tau+theta)
 *
 * AMIGO generally gives larger integral gain (faster disturbance rejection)
 * than SIMC for delay-dominant processes, but SIMC is simpler and more
 * intuitive.
 *
 * @param model    FOPDT model
 * @param pid      Output: AMIGO PI parameters
 * @return         0 on success
 *
 * Reference: Astrom & Hagglund (2004), Control Eng. Practice
 */
int simc_amigo_pi(const simc_fopdt_t *model, simc_pid_params_t *pid);

/* =========================================================================
 * L5: Lambda Tuning Method
 * ========================================================================= */

/**
 * @brief Lambda tuning for PI (Internal Model Control variant)
 *
 * Widely used in pulp & paper industry. Lambda is the desired closed-loop
 * time constant. Similar to SIMC with tauI = tau.
 *
 *   Kc = tau / (k * (lambda + theta))
 *   tauI = tau
 *
 * @param model    FOPDT model
 * @param lambda   Desired closed-loop time constant [seconds]
 * @param pid      Output: Lambda-tuned PI parameters
 * @return         0 on success
 */
int simc_lambda_pi(const simc_fopdt_t *model, double lambda,
                   simc_pid_params_t *pid);

/* =========================================================================
 * L5: Comprehensive Method Comparison
 * ========================================================================= */

/**
 * @brief Compute performance metrics for a set of tuning methods
 *
 * Evaluates SIMC, ZN, Cohen-Coon, IMC, AMIGO, and Lambda tuning on
 * the same process and compares key metrics: IAE, Ms, settling time.
 *
 * @param model       FOPDT process model
 * @param methods     Array of method name strings
 * @param n_methods   Number of methods to compare
 * @param metrics     Output: performance metrics for each method [n_methods]
 * @param n_sim_steps Number of simulation steps for step response
 * @return            0 on success
 *
 * Complexity: O(n_methods * n_sim_steps)
 */
int simc_compare_methods(const simc_fopdt_t *model,
                          const char **methods, int n_methods,
                          simc_perf_metrics_t *metrics,
                          int n_sim_steps);

/**
 * @brief Print a formatted comparison table of tuning methods
 *
 * Outputs a table with columns: Method, Kc, tauI, tauD, IAE, Ms, GM, PM
 *
 * @param model    Process model
 * @param f        Output file stream (stdout or file)
 */
void simc_print_comparison_table(const simc_fopdt_t *model, FILE *f);

#ifdef __cplusplus
}
#endif

#endif /* SIMC_COMPARISON_H */
