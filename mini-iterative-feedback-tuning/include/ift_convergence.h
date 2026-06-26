/**
 * @file ift_convergence.h
 * @brief IFT Convergence Analysis — Step-Size Rules and Convergence Tests
 *
 * Module: mini-iterative-feedback-tuning
 * Knowledge Coverage: L4 Engineering Laws, L5 Algorithms
 *
 * Convergence theory for IFT (Hjalmarsson et al., 1998):
 *
 * Under regularity conditions (plant stability, persistently exciting
 * reference, bounded noise), the IFT algorithm converges to a stationary
 * point of the cost function J(rho) with probability 1:
 *
 *   rho_k → { rho | grad J(rho) = 0 }  as  k → ∞
 *
 * The convergence rate is O(1/sqrt(k)) for stochastic gradient descent
 * with constant step-size, and O(1/k) with decreasing step-size schedules.
 *
 * Key convergence conditions:
 *   1. Plant G(z) is stable
 *   2. Controller C(z,rho) stabilizes G(z) for all rho in the search region
 *   3. Reference signal is persistently exciting of order ≥ n_params
 *   4. Measurement noise has bounded fourth moment
 *   5. Step-size sequence satisfies Robbins-Monro conditions:
 *      sum(gamma_k) = ∞,  sum(gamma_k^2) < ∞
 */

#ifndef IFT_CONVERGENCE_H
#define IFT_CONVERGENCE_H

#include "ift_core.h"
#include "ift_gradient.h"
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L4: Convergence Theory Constants
 * ------------------------------------------------------------------------- */

/** Robbins-Monro step-size schedule parameters */
#define IFT_RM_A                50.0
#define IFT_RM_ALPHA            0.6

/** Line search parameters */
#define IFT_ARMIJO_C             1e-4   /**< Sufficient decrease constant */
#define IFT_ARMIJO_TAU           0.5    /**< Backtracking factor */
#define IFT_ARMIJO_MAX_BACKTRACK 30

/** Bold driver parameters */
#define IFT_BOLD_DRIVER_ETA_PLUS  1.2
#define IFT_BOLD_DRIVER_ETA_MINUS 0.5
#define IFT_BOLD_DRIVER_STEPS     5

/** Barzilai-Borwein safeguards */
#define IFT_BB_GAMMA_MIN        1e-10
#define IFT_BB_GAMMA_MAX        1e6

/* ---------------------------------------------------------------------------
 * L5: Step-Size Computation Functions
 * ------------------------------------------------------------------------- */

/**
 * ift_stepsize_constant: Fixed step-size rule.
 *
 * gamma_k = gamma_0  (constant for all iterations)
 *
 * Simplest rule. Requires careful tuning of gamma_0.
 * Too large → divergence; too small → slow convergence.
 * Recommended: gamma = 1 / (max singular value of Hessian).
 */
double ift_stepsize_constant(double gamma0, uint32_t iteration);

/**
 * ift_stepsize_robbins_monro: Robbins-Monro decreasing step-size.
 *
 * gamma_k = a / (k + A)^alpha
 *
 * This is the classical stochastic approximation step-size schedule
 * that guarantees convergence under mild conditions.
 *
 * Typical values: a = 1.0, A = 50, alpha = 0.6
 *
 * The schedule satisfies:
 *   sum_{k=1}^{∞} gamma_k = ∞  (ensures eventual convergence)
 *   sum_{k=1}^{∞} gamma_k^2 < ∞  (ensures variance goes to zero)
 */
double ift_stepsize_robbins_monro(uint32_t iteration,
                                   double a, double A, double alpha);

/**
 * ift_stepsize_armijo: Armijo backtracking line search.
 *
 * Finds step-size gamma satisfying the Armijo condition:
 *
 *   J(rho + gamma*d) ≤ J(rho) + c * gamma * grad_J^T * d
 *
 * where d = -H^{-1}*grad_J is the search direction and c ∈ (0,1)
 * is the sufficient decrease parameter.
 *
 * Algorithm:
 *   1. Start with gamma = gamma_max
 *   2. While Armijo condition not satisfied:
 *        gamma = tau * gamma
 *   3. Return gamma
 *
 * This guarantees monotonic cost decrease and is a robust general-purpose
 * line search. Requires evaluating J(rho + gamma*d) at each trial.
 */
double ift_stepsize_armijo(double cost_current,
                            const double *params,
                            const ift_gradient_t *gradient,
                            const double *search_direction,
                            uint8_t n,
                            ift_plant_callback_t plant_cb,
                            ift_reference_callback_t reference_cb,
                            void *user_data,
                            const ift_config_t *config);

/**
 * ift_stepsize_barzilai_borwein: Spectral step-size (BB method).
 *
 * Uses information from the last two iterates to estimate the
 * optimal step-size:
 *
 *   gamma_k = ||s_{k-1}||^2 / (s_{k-1}^T * y_{k-1})
 *
 * where s_{k-1} = rho_k - rho_{k-1}  (parameter step)
 *       y_{k-1} = grad_J(rho_k) - grad_J(rho_{k-1})  (gradient difference)
 *
 * This non-monotone method often converges faster than steepest descent
 * without requiring line searches.
 */
double ift_stepsize_barzilai_borwein(const ift_param_vector_t *rho_k,
                                      const ift_param_vector_t *rho_k1,
                                      const ift_gradient_t *grad_k,
                                      const ift_gradient_t *grad_k1);

/**
 * ift_stepsize_bold_driver: Bold driver heuristic.
 *
 * Simple adaptive rule:
 *   - If cost decreases: gamma_{k+1} = eta_plus * gamma_k  (take larger steps)
 *   - If cost increases: gamma_{k+1} = eta_minus * gamma_k (take smaller steps)
 *
 * This is a practical heuristic widely used in neural network training
 * and applicable to IFT when full line search is too expensive.
 */
double ift_stepsize_bold_driver(double gamma_current, double cost_current,
                                 double cost_prev, uint32_t *success_count);

/* ---------------------------------------------------------------------------
 * L5: Convergence Test Functions
 * ------------------------------------------------------------------------- */

/**
 * ift_check_convergence: Comprehensive convergence assessment.
 *
 * Evaluates multiple criteria and returns the first met:
 *   1. Gradient norm: ||grad_J|| < grad_tol → stationary point found
 *   2. Parameter change: ||rho_k - rho_{k-1}|| < param_tol → stagnation
 *   3. Cost improvement: |J_k - J_{k-1}| < cost_tol → flat region
 *   4. Maximum iterations: k >= max_iter → resource limit
 *   5. Stagnation: no improvement for N consecutive iterations
 *
 * @param convergence  [in/out] Updated convergence state
 * @return 1 if converged, 0 if continuing
 */
int ift_check_convergence(ift_convergence_t *convergence,
                           const ift_gradient_t *gradient,
                           const ift_param_vector_t *params,
                           const ift_param_vector_t *params_prev,
                           double cost_current, double cost_prev);

/**
 * ift_convergence_init: Initialize convergence monitor with tolerances.
 */
void ift_convergence_init(ift_convergence_t *conv,
                           double grad_tol, double param_tol,
                           double cost_tol,
                           uint32_t max_iter, uint32_t stag_limit);

/**
 * ift_convergence_reset: Reset convergence monitor for new run.
 */
void ift_convergence_reset(ift_convergence_t *conv);

/* ---------------------------------------------------------------------------
 * L5: Search Direction Computation
 * ------------------------------------------------------------------------- */

/**
 * ift_compute_search_direction: Compute descent direction.
 *
 * Supports multiple methods:
 *   - Steepest descent: d = -grad_J
 *   - Newton: d = -H^{-1} * grad_J (requires Hessian)
 *   - Levenberg-Marquardt: d = -(H + mu*I)^{-1} * grad_J
 *
 * The computed direction is always a descent direction:
 *   grad_J^T * d < 0  (verified and enforced)
 */
int ift_compute_search_direction(const ift_gradient_t *gradient,
                                  const double *hessian,
                                  uint8_t n,
                                  ift_variant_t variant,
                                  double regularization,
                                  double *search_direction);

/* ---------------------------------------------------------------------------
 * L5: Parameter Update
 * ------------------------------------------------------------------------- */

/**
 * ift_update_parameters: Apply parameter update with step-size.
 *
 *   rho_{k+1} = rho_k + gamma_k * search_direction
 *
 * The updated parameters are projected onto the feasible set
 * [param_min, param_max] to enforce constraints.
 */
int ift_update_parameters(ift_param_vector_t *params,
                           const double *search_direction,
                           double step_size,
                           uint8_t n,
                           const double *param_min,
                           const double *param_max);

/**
 * ift_update_parameters_projected_gradient: Projected gradient step.
 *
 * For box-constrained optimization:
 *   rho_{k+1} = P_{feasible}(rho_k - gamma_k * grad_J)
 *
 * where P_{feasible} projects onto [param_min, param_max].
 */
int ift_update_parameters_projected_gradient(ift_param_vector_t *params,
                                              const ift_gradient_t *gradient,
                                              double step_size,
                                              uint8_t n,
                                              const double *param_min,
                                              const double *param_max);

/* ---------------------------------------------------------------------------
 * L5: Convergence Diagnostics
 * ------------------------------------------------------------------------- */

/**
 * ift_estimate_convergence_rate: Approximate empirical convergence rate.
 *
 * Fits a power law to the cost history:
 *   log(J_k - J*) ≈ c - q * log(k)
 *
 * The exponent q estimates the convergence rate.
 * q ≈ 0.5 → O(1/sqrt(k)) sublinear convergence
 * q ≈ 1.0 → O(1/k) linear convergence
 * q ≈ 2.0 → O(1/k^2) quadratic convergence
 */
double ift_estimate_convergence_rate(const double *cost_history,
                                      uint32_t history_length,
                                      double J_star_estimate);

/**
 * ift_parameter_uncertainty: Estimate parameter uncertainty from Hessian.
 *
 * Under Gaussian noise assumptions and asymptotic normality of
 * the gradient estimate, the parameter covariance is:
 *
 *   Cov(rho*) ≈ sigma^2 * H^{-1}
 *
 * where sigma^2 = (1/N) * sum( y_t^2 + lambda*u_t^2 ) / (2*n_params).
 *
 * Diagonal elements of H^{-1} give parameter variance estimates.
 */
int ift_parameter_uncertainty(const double *hessian_inv,
                               uint8_t n, double noise_variance,
                               double *parameter_variance);

#ifdef __cplusplus
}
#endif

#endif /* IFT_CONVERGENCE_H */
