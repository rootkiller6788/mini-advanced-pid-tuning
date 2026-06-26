/**
 * @file ift_gradient.h
 * @brief IFT Gradient Estimation — Unbiased Gradient and Hessian Approximation
 *
 * Module: mini-iterative-feedback-tuning
 * Knowledge Coverage: L4 Engineering Laws, L5 Algorithms
 *
 * The core mathematical result of IFT is the unbiased gradient estimator.
 *
 * Theorem (Hjalmarsson et al., 1998):
 * Given the cost function:
 *   J(rho) = E[ (1/2N) * sum( y_t(rho)^2 + lambda*u_t(rho)^2 ) ]
 *
 * The following is an unbiased estimate of the gradient:
 *   est_dJ/drho_j = (1/N) * sum_t[ y^(1)(t) * y_j^(2)(t)
 *                                 + lambda * u^(1)(t) * u_j^(2)(t) ]
 *
 * where:
 *   - y^(1), u^(1) are from the normal experiment with reference r(t)
 *   - y_j^(2), u_j^(2) are from the gradient experiment for parameter j,
 *     with special reference r_g,j(t) = (1/C(z,rho)) * (dC/drho_j) * y^(1)(t)
 *
 * Proof sketch:
 * The closed-loop output is y = S*G*r where S = 1/(1+GC).
 * The sensitivity derivative is dS/drho = -S^2*G*(dC/drho).
 * The gradient reference injects y^(1) filtered through (1/C)*(dC/drho),
 * which exactly excites the sensitivity derivative, producing the
 * correlation needed for unbiased estimation.
 *
 * Variance of the gradient estimate decreases as O(1/N) and is
 * controlled by the experiment length and signal-to-noise ratio.
 */

#ifndef IFT_GRADIENT_H
#define IFT_GRADIENT_H

#include "ift_core.h"
#include "ift_experiment.h"
#include "ift_controller.h"
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L4: Gradient Estimation Algorithm Constants
 * ------------------------------------------------------------------------- */

/** Default filter orders for gradient preconditioning */
#define IFT_GRAD_FILTER_ORDER_MAX   16
#define IFT_GRAD_MAX_CORRELATION_LAG 64

/* ---------------------------------------------------------------------------
 * L4: Gradient Estimation Core Functions
 * ------------------------------------------------------------------------- */

/**
 * ift_estimate_gradient_basic: Standard IFT gradient estimation.
 *
 * This implements the Hjalmarsson et al. (1998) unbiased gradient estimate:
 *
 *   est_grad[j] = (1/N) * sum_{t=0}^{N-1} [
 *       y^(1)(t) * y_j^(2)(t) + lambda * u^(1)(t) * u_j^(2)(t)
 *   ]
 *
 * where the second experiment signals y_j^(2), u_j^(2) are generated
 * using the gradient reference for parameter j.
 *
 * @param normal_output   [in]  y^(1)(t) from normal experiment
 * @param normal_input    [in]  u^(1)(t) from normal experiment
 * @param gradient_output [in]  Gradient experiment outputs y_j^(2)(t)
 * @param gradient_input  [in]  Gradient experiment inputs u_j^(2)(t)
 * @param n_samples       [in]  Number of samples N
 * @param lambda          [in]  Control penalty weight
 * @param gradient        [out] Estimated gradient vector
 * @param num_params      [in]  Number of parameters
 * @return 0 on success, -1 on failure
 *
 * Complexity: O(N * n_params) time, O(1) extra space
 */
int ift_estimate_gradient_basic(const double *normal_output,
                                 const double *normal_input,
                                 double *const *gradient_output,
                                 double *const *gradient_input,
                                 uint32_t n_samples, double lambda,
                                 ift_gradient_t *gradient,
                                 uint8_t num_params);

/**
 * ift_estimate_gradient_extended: Extended IFT with pre-filtering.
 *
 * Incorporates user-specified filters L_y(z) and L_u(z) on the
 * output and input signals before computing correlations:
 *
 *   est_grad[j] = (1/N) * sum_t[
 *       (L_y*y^(1))(t) * (L_y*y_j^(2))(t)
 *     + lambda * (L_u*u^(1))(t) * (L_u*u_j^(2))(t)
 *   ]
 *
 * Pre-filtering can reduce gradient variance by attenuating
 * frequencies where the plant model is uncertain.
 */
int ift_estimate_gradient_extended(const double *normal_output,
                                    const double *normal_input,
                                    double *const *gradient_output,
                                    double *const *gradient_input,
                                    const double *Ly_num, const double *Ly_den,
                                    const double *Lu_num, const double *Lu_den,
                                    uint32_t filter_order,
                                    uint32_t n_samples, double lambda,
                                    ift_gradient_t *gradient,
                                    uint8_t num_params);

/**
 * ift_estimate_gradient_normalized: Variance-normalized gradient.
 *
 * Normalizes each gradient component by its estimated standard deviation
 * to improve convergence in ill-conditioned parameter spaces:
 *
 *   est_grad_norm[j] = est_grad[j] / sqrt(var_est[j] + epsilon)
 */
int ift_estimate_gradient_normalized(const double *normal_output,
                                      const double *normal_input,
                                      double *const *gradient_output,
                                      double *const *gradient_input,
                                      uint32_t n_samples, double lambda,
                                      ift_gradient_t *gradient,
                                      uint8_t num_params);

/**
 * ift_estimate_gradient_variance: Compute gradient estimate variance.
 *
 * Uses sample splitting (dividing data into M blocks) to estimate
 * the variance of each gradient component:
 *
 *   var(est_grad[j]) = (1/(M-1)) * sum_{m=1}^{M} (g_j^(m) - g_j_mean)^2
 *
 * where g_j^(m) is the gradient computed from the m-th data block.
 * This provides confidence bounds for the gradient direction.
 */
int ift_estimate_gradient_variance(const double *normal_output,
                                    const double *normal_input,
                                    double *const *gradient_output,
                                    double *const *gradient_input,
                                    uint32_t n_samples, double lambda,
                                    uint8_t num_params,
                                    double *variance,
                                    uint32_t num_blocks);

/* ---------------------------------------------------------------------------
 * L5: Hessian Approximation Methods
 * ------------------------------------------------------------------------- */

/**
 * ift_estimate_hessian: Approximate the Hessian for Newton-type updates.
 *
 * From Hjalmarsson (1998), the Gauss-Newton approximation of the Hessian is:
 *
 *   H_GN[j][k] ≈ (1/N) * sum_t[
 *       y_j^(2)(t) * y_k^(2)(t) + lambda * u_j^(2)(t) * u_k^(2)(t)
 *   ]
 *
 * This approximation ignores second-derivative terms that are
 * asymptotically negligible. It is always positive semi-definite,
 * guaranteeing descent directions.
 *
 * The full Newton step is:
 *   rho_{i+1} = rho_i - gamma_i * H^{-1} * grad_J
 *
 * @param gradient_output  [in]  Gradient experiment outputs per parameter
 * @param gradient_input   [in]  Gradient experiment inputs per parameter
 * @param n_samples        [in]  Number of samples
 * @param lambda           [in]  Control penalty weight
 * @param num_params       [in]  Number of parameters
 * @param hessian          [out] num_params × num_params Hessian (row-major)
 * @return 0 on success, -1 on failure
 */
int ift_estimate_hessian(double *const *gradient_output,
                          double *const *gradient_input,
                          uint32_t n_samples, double lambda,
                          uint8_t num_params, double *hessian);

/**
 * ift_hessian_add_regularization: Add Levenberg-Marquardt regularization.
 *
 * H_reg = H + mu * diag(H)
 *
 * where mu > 0 controls the regularization strength. Large mu → gradient
 * descent, small mu → Gauss-Newton. This interpolates between the two
 * methods to handle near-singular Hessians.
 */
void ift_hessian_add_regularization(double *hessian, uint8_t n,
                                     double regularization);

/**
 * ift_hessian_invert_cholesky: Compute inverse via Cholesky decomposition.
 *
 * For positive definite Hessian H = L*L^T, H^{-1} = L^{-T} * L^{-1}.
 *
 * For small matrices (typical n ≤ 6), this is numerically stable.
 * Returns 0 on success, -1 if Cholesky fails (H not positive definite).
 */
int ift_hessian_invert_cholesky(const double *hessian, uint8_t n,
                                 double *hessian_inv);

/* ---------------------------------------------------------------------------
 * L4: Gradient Preconditioning and Diagnostics
 * ------------------------------------------------------------------------- */

/**
 * ift_gradient_precondition: Apply diagonal preconditioning to gradient.
 *
 * P = diag(1/sqrt(diag(H))),  g_precond = P * g
 *
 * This scaling makes all parameter directions have comparable magnitudes,
 * improving convergence for poorly scaled problems.
 */
void ift_gradient_precondition(ift_gradient_t *gradient,
                                const double *hessian, uint8_t n);

/**
 * ift_gradient_norm: Compute Euclidean norm of gradient vector.
 */
double ift_gradient_norm(const ift_gradient_t *gradient);

/**
 * ift_gradient_angle: Cosine of angle between two gradient vectors.
 *
 * cos(theta) = (g1·g2) / (||g1|| * ||g2||)
 *
 * Near convergence, successive gradients should be orthogonal to the
 * search direction. cos(theta) near 0 indicates accurate line search.
 */
double ift_gradient_angle(const ift_gradient_t *g1,
                           const ift_gradient_t *g2);

/**
 * ift_gradient_projection: Project gradient onto feasible parameter set.
 *
 * For box constraints: clips each component to [param_min, param_max].
 */
void ift_gradient_projection(ift_gradient_t *gradient,
                              const double *param_min,
                              const double *param_max,
                              uint8_t n);

/* ---------------------------------------------------------------------------
 * L5: Advanced Gradient Methods
 * ------------------------------------------------------------------------- */

/**
 * ift_estimate_gradient_frequency: Frequency-weighted gradient estimation.
 *
 * Applies frequency-domain filtering to emphasize certain frequency bands:
 *
 *   est_grad[j] = (1/N) * sum_t[ (W_y*y^(1))(t) * (W_y*y_j^(2))(t)
 *                               + lambda * (W_u*u^(1))(t) * (W_u*u_j^(2))(t) ]
 *
 * where W_y, W_u are bandpass filters selecting the frequency range
 * of interest. Useful when the cost should penalize performance in
 * specific frequency bands (e.g., disturbance rejection at omega_d).
 */
int ift_estimate_gradient_frequency(const double *normal_output,
                                     const double *normal_input,
                                     double *const *gradient_output,
                                     double *const *gradient_input,
                                     uint32_t n_samples, double lambda,
                                     double center_freq_hz, double bw_hz,
                                     double Ts,
                                     ift_gradient_t *gradient,
                                     uint8_t num_params);

#ifdef __cplusplus
}
#endif

#endif /* IFT_GRADIENT_H */
