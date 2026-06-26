/**
 * @file ift_gradient.c
 * @brief IFT Gradient Estimation — Unbiased Estimators and Hessian Approximation
 *
 * Module: mini-iterative-feedback-tuning
 *
 * Implements the gradient estimation theory of Hjalmarsson et al. (1998).
 * The key mathematical result is:
 *
 *   E[ est_grad_J ] = grad_J(rho)   (unbiasedness)
 *   Var[ est_grad_J ] = O(1/N)      (consistency)
 *
 * This file provides multiple gradient estimation variants:
 *   - Basic: standard IFT correlation
 *   - Extended: with user pre-filters for variance reduction
 *   - Normalized: per-component variance normalization
 *   - Frequency-domain: band-limited gradient estimation
 */

#include "ift_gradient.h"
#include "ift_frequency.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ---------------------------------------------------------------------------
 * L4: Basic Unbiased Gradient Estimation
 * ------------------------------------------------------------------------- */

/**
 * ift_estimate_gradient_basic: Hjalmarsson's unbiased gradient estimate.
 *
 * Theorem (Hjalmarsson et al., 1998, Theorem 3.1):
 *
 * Let y^(1), u^(1) be from the normal experiment and y_j^(2), u_j^(2) be
 * from the gradient experiment for parameter j. Then:
 *
 *   est_grad[j] = 1/N * sum_{t=0}^{N-1} [
 *       y^(1)(t) * y_j^(2)(t) + lambda * u^(1)(t) * u_j^(2)(t)
 *   ]
 *
 * is an unbiased estimate of dJ/drho_j. The estimator has variance
 * decreasing as O(1/N) under mild regularity conditions.
 *
 * Proof (sketch):
 *   The closed-loop system output is y = T*r + S*v where T = GC/(1+GC) and
 *   S = 1/(1+GC). Under zero initial conditions and using the gradient
 *   reference r_g,j = (1/C)*(dC/drho_j)*y^(1), the second experiment output
 *   y_j^(2) = S * G * r_g,j = T * (1/C)*(dC/drho_j) * y^(1).
 *   Substituting into the correlation formula and taking expectations
 *   yields E[est_grad] = dJ/drho_j exactly.
 */
int ift_estimate_gradient_basic(const double *normal_output,
                                 const double *normal_input,
                                 double *const *gradient_output,
                                 double *const *gradient_input,
                                 uint32_t n_samples, double lambda,
                                 ift_gradient_t *gradient,
                                 uint8_t num_params)
{
    if (normal_output == NULL || normal_input == NULL) return -1;
    if (gradient_output == NULL || gradient_input == NULL) return -1;
    if (gradient == NULL) return -1;
    if (n_samples == 0 || num_params == 0 || num_params > IFT_MAX_PARAMETERS) return -1;

    double invN = 1.0 / (double)n_samples;
    uint8_t j;

    for (j = 0; j < num_params; j++) {
        if (gradient_output[j] == NULL || gradient_input[j] == NULL) return -1;

        double sum = 0.0;
        uint32_t t;
        for (t = 0; t < n_samples; t++) {
            double y_corr = normal_output[t] * gradient_output[j][t];
            double u_corr = normal_input[t] * gradient_input[j][t];
            sum += y_corr + lambda * u_corr;
        }

        gradient->values[j] = invN * sum;
    }

    gradient->num_params = num_params;
    gradient->norm = ift_gradient_norm(gradient);

    return 0;
}

/**
 * ift_estimate_gradient_extended: Extended IFT with user pre-filters.
 *
 * Applies L_y(z) and L_u(z) to the signals before computing correlations.
 *
 * The filtered signals are:
 *   y_f^(1)(t) = L_y(z) * y^(1)(t)
 *   y_f,j^(2)(t) = L_y(z) * y_j^(2)(t)
 *   u_f^(1)(t) = L_u(z) * u^(1)(t)
 *   u_f,j^(2)(t) = L_u(z) * u_j^(2)(t)
 *
 * Then: est_grad[j] = (1/N) * sum[ y_f^(1)(t)*y_f,j^(2)(t) + lambda * u_f^(1)(t)*u_f,j^(2)(t) ]
 *
 * The filters can be used to:
 *   1. Reduce gradient variance (low-pass filtering)
 *   2. Emphasize specific frequency bands (bandpass filtering)
 *   3. Implement frequency-weighted cost functions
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
                                    uint8_t num_params)
{
    if (normal_output == NULL || normal_input == NULL) return -1;
    if (gradient == NULL) return -1;
    if (n_samples == 0 || num_params == 0) return -1;

    /* If no filters specified, use basic estimator */
    if (Ly_num == NULL && Ly_den == NULL && Lu_num == NULL && Lu_den == NULL) {
        return ift_estimate_gradient_basic(normal_output, normal_input,
                                            gradient_output, gradient_input,
                                            n_samples, lambda, gradient,
                                            num_params);
    }

    /* Allocate filtered buffers */
    double *y_filt_norm = (double *)calloc(n_samples, sizeof(double));
    double *u_filt_norm = (double *)calloc(n_samples, sizeof(double));
    if (y_filt_norm == NULL || u_filt_norm == NULL) {
        free(y_filt_norm);
        free(u_filt_norm);
        return -1;
    }

    /* Apply Ly filter to normal output */
    if (Ly_num && Ly_den && filter_order > 0) {
        uint32_t t, k;
        for (t = 0; t < n_samples; t++) {
            double s = Ly_num[0] * normal_output[t];
            for (k = 1; k <= filter_order && k <= t; k++) {
                s += Ly_num[k] * normal_output[t - k];
                s -= Ly_den[k] * y_filt_norm[t - k];
            }
            y_filt_norm[t] = s;
        }
    } else {
        memcpy(y_filt_norm, normal_output, n_samples * sizeof(double));
    }

    /* Apply Lu filter to normal input */
    if (Lu_num && Lu_den && filter_order > 0) {
        uint32_t t, k;
        for (t = 0; t < n_samples; t++) {
            double s = Lu_num[0] * normal_input[t];
            for (k = 1; k <= filter_order && k <= t; k++) {
                s += Lu_num[k] * normal_input[t - k];
                s -= Lu_den[k] * u_filt_norm[t - k];
            }
            u_filt_norm[t] = s;
        }
    } else {
        memcpy(u_filt_norm, normal_input, n_samples * sizeof(double));
    }

    double invN = 1.0 / (double)n_samples;
    uint8_t j;

    for (j = 0; j < num_params; j++) {
        if (gradient_output[j] == NULL || gradient_input[j] == NULL) {
            free(y_filt_norm);
            free(u_filt_norm);
            return -1;
        }

        /* Filter gradient signals with same filters */
        double *y_filt_grad = (double *)calloc(n_samples, sizeof(double));
        double *u_filt_grad = (double *)calloc(n_samples, sizeof(double));
        if (y_filt_grad == NULL || u_filt_grad == NULL) {
            free(y_filt_grad);
            free(u_filt_grad);
            continue;
        }

        if (Ly_num && Ly_den && filter_order > 0) {
            uint32_t t, k;
            for (t = 0; t < n_samples; t++) {
                double s = Ly_num[0] * gradient_output[j][t];
                for (k = 1; k <= filter_order && k <= t; k++) {
                    s += Ly_num[k] * gradient_output[j][t - k];
                    s -= Ly_den[k] * y_filt_grad[t - k];
                }
                y_filt_grad[t] = s;
            }
        } else {
            memcpy(y_filt_grad, gradient_output[j], n_samples * sizeof(double));
        }

        if (Lu_num && Lu_den && filter_order > 0) {
            uint32_t t, k;
            for (t = 0; t < n_samples; t++) {
                double s = Lu_num[0] * gradient_input[j][t];
                for (k = 1; k <= filter_order && k <= t; k++) {
                    s += Lu_num[k] * gradient_input[j][t - k];
                    s -= Lu_den[k] * u_filt_grad[t - k];
                }
                u_filt_grad[t] = s;
            }
        } else {
            memcpy(u_filt_grad, gradient_input[j], n_samples * sizeof(double));
        }

        /* Compute correlation */
        double sum = 0.0;
        uint32_t t;
        for (t = 0; t < n_samples; t++) {
            sum += y_filt_norm[t] * y_filt_grad[t]
                 + lambda * u_filt_norm[t] * u_filt_grad[t];
        }
        gradient->values[j] = invN * sum;

        free(y_filt_grad);
        free(u_filt_grad);
    }

    gradient->num_params = num_params;
    gradient->norm = ift_gradient_norm(gradient);

    free(y_filt_norm);
    free(u_filt_norm);

    return 0;
}

/**
 * ift_estimate_gradient_normalized: Variance-normalized gradient.
 *
 * Normalizes each component by its estimated standard error:
 *   g_norm[j] = g[j] / (sigma_j + epsilon)
 *
 * This helps when different parameters have vastly different scales.
 * For example, Kp might be ~1 while Ki might be ~100, making the raw
 * gradient magnitudes incomparable.
 */
int ift_estimate_gradient_normalized(const double *normal_output,
                                      const double *normal_input,
                                      double *const *gradient_output,
                                      double *const *gradient_input,
                                      uint32_t n_samples, double lambda,
                                      ift_gradient_t *gradient,
                                      uint8_t num_params)
{
    if (gradient == NULL) return -1;

    /* First compute basic gradient */
    int rc = ift_estimate_gradient_basic(normal_output, normal_input,
                                          gradient_output, gradient_input,
                                          n_samples, lambda, gradient,
                                          num_params);
    if (rc != 0) return rc;

    /* Estimate variance of each component using block averaging */
    double *variances = (double *)calloc(num_params, sizeof(double));
    if (variances == NULL) return -1;

    ift_estimate_gradient_variance(normal_output, normal_input,
                                    gradient_output, gradient_input,
                                    n_samples, lambda, num_params,
                                    variances, 10);  /* Use 10 blocks */

    /* Normalize each component */
    uint8_t j;
    for (j = 0; j < num_params; j++) {
        double sigma = sqrt(variances[j] + IFT_EPSILON);
        if (sigma > IFT_EPSILON) {
            gradient->values[j] /= sigma;
        }
    }

    gradient->norm = ift_gradient_norm(gradient);
    free(variances);
    return 0;
}

/**
 * ift_estimate_gradient_variance: Compute gradient estimate variance.
 *
 * Uses sample splitting: divide the N samples into M blocks of size N/M,
 * compute gradient for each block independently, then estimate variance
 * from the between-block variation.
 *
 *   var(g_j) = 1/(M-1) * sum_{m=1}^{M} (g_j^(m) - g_j_bar)^2
 *
 * where g_j^(m) is the gradient estimate from block m.
 */
int ift_estimate_gradient_variance(const double *normal_output,
                                    const double *normal_input,
                                    double *const *gradient_output,
                                    double *const *gradient_input,
                                    uint32_t n_samples, double lambda,
                                    uint8_t num_params,
                                    double *variance,
                                    uint32_t num_blocks)
{
    if (normal_output == NULL || normal_input == NULL) return -1;
    if (variance == NULL) return -1;
    if (num_blocks < 2 || num_blocks > n_samples) return -1;

    uint32_t block_size = n_samples / num_blocks;
    if (block_size < 10) return -1;  /* Need sufficient samples per block */

    /* Allocate space for per-block gradient estimates */
    double **block_gradients = (double **)calloc(num_blocks, sizeof(double *));
    uint32_t m;
    for (m = 0; m < num_blocks; m++) {
        block_gradients[m] = (double *)calloc(num_params, sizeof(double));
    }

    /* Compute gradient for each block */
    for (m = 0; m < num_blocks; m++) {
        uint32_t start = m * block_size;
        uint32_t end = (m == num_blocks - 1) ? n_samples : start + block_size;
        uint32_t block_n = end - start;

        uint8_t j;
        for (j = 0; j < num_params; j++) {
            double sum = 0.0;
            uint32_t t;
            for (t = start; t < end; t++) {
                sum += normal_output[t] * gradient_output[j][t]
                     + lambda * normal_input[t] * gradient_input[j][t];
            }
            block_gradients[m][j] = sum / block_n;
        }
    }

    /* Compute mean gradient across blocks */
    double *g_mean = (double *)calloc(num_params, sizeof(double));
    uint8_t j;
    for (j = 0; j < num_params; j++) {
        for (m = 0; m < num_blocks; m++) {
            g_mean[j] += block_gradients[m][j];
        }
        g_mean[j] /= num_blocks;
    }

    /* Compute variance */
    for (j = 0; j < num_params; j++) {
        double var = 0.0;
        for (m = 0; m < num_blocks; m++) {
            double d = block_gradients[m][j] - g_mean[j];
            var += d * d;
        }
        variance[j] = var / (num_blocks - 1);
    }

    /* Cleanup */
    for (m = 0; m < num_blocks; m++) {
        free(block_gradients[m]);
    }
    free(block_gradients);
    free(g_mean);

    return 0;
}

/* ---------------------------------------------------------------------------
 * L5: Hessian Approximation
 * ------------------------------------------------------------------------- */

/**
 * ift_estimate_hessian: Gauss-Newton Hessian approximation.
 *
 * H[j][k] = 1/N * sum_t[ y_j^(2)(t) * y_k^(2)(t) + lambda * u_j^(2)(t) * u_k^(2)(t) ]
 *
 * This is analogous to the Gauss-Newton Hessian in nonlinear least squares.
 * It ignores the second-derivative terms in the full Hessian:
 *
 *   d^2J/(drho_j*drho_k) = H_GN[j][k]
 *     + 1/N * sum_t[ y^(1)(t) * d^2y_j/drho_j*drho_k + ... ]
 *
 * The omitted second-derivative terms are asymptotically negligible because
 * they involve y^(1)(t) which has zero mean near the optimum (assuming the
 * controller can achieve good tracking).
 *
 * Properties:
 *   1. H_GN is always symmetric positive semi-definite (PSD)
 *   2. For PSD H_GN, the Newton direction d = -H^{-1}*grad is guaranteed
 *      to be a descent direction (grad^T * d ≤ 0)
 *   3. H_GN becomes rank-deficient only if gradient experiments are
 *      linearly dependent (rare with proper excitation)
 */
int ift_estimate_hessian(double *const *gradient_output,
                          double *const *gradient_input,
                          uint32_t n_samples, double lambda,
                          uint8_t num_params, double *hessian)
{
    if (gradient_output == NULL || gradient_input == NULL) return -1;
    if (hessian == NULL) return -1;
    if (n_samples == 0 || num_params == 0) return -1;

    double invN = 1.0 / (double)n_samples;
    uint8_t n = num_params;

    /* Zero Hessian */
    uint8_t j, k;
    for (j = 0; j < n; j++) {
        for (k = 0; k < n; k++) {
            hessian[j * n + k] = 0.0;
        }
    }

    /* Accumulate outer products */
    uint32_t t;
    for (t = 0; t < n_samples; t++) {
        for (j = 0; j < n; j++) {
            double yj = gradient_output[j][t];
            double uj = gradient_input[j][t];

            for (k = 0; k < n; k++) {
                double yk = gradient_output[k][t];
                double uk = gradient_input[k][t];
                hessian[j * n + k] += yj * yk + lambda * uj * uk;
            }
        }
    }

    /* Scale by 1/N */
    for (j = 0; j < n; j++) {
        for (k = 0; k < n; k++) {
            hessian[j * n + k] *= invN;
        }
    }

    return 0;
}

/**
 * ift_hessian_add_regularization: Levenberg-Marquardt regularization.
 *
 * H_reg = H + mu * diag(H)
 *
 * The regularization parameter mu > 0 controls the trust region:
 *   - mu → 0: Gauss-Newton step (fast convergence near optimum)
 *   - mu → ∞: Steepest descent step (robust far from optimum)
 *
 * This makes the Hessian better conditioned and ensures positive
 * definiteness even when the raw H_GN is near-singular.
 */
void ift_hessian_add_regularization(double *hessian, uint8_t n,
                                     double regularization)
{
    if (hessian == NULL || n == 0) return;
    if (regularization <= 0.0) regularization = 1e-6;

    uint8_t j;
    for (j = 0; j < n; j++) {
        double diag_val = hessian[j * n + j];
        if (diag_val < IFT_EPSILON) diag_val = 1.0;
        hessian[j * n + j] += regularization * diag_val;
    }
}

/**
 * ift_hessian_invert_cholesky: Cholesky decomposition and inverse.
 *
 * For H = L*L^T with L lower triangular:
 *   1. Compute L via Cholesky: L[j][k] for j >= k
 *   2. Solve L*y = I column by column via forward substitution
 *   3. Solve L^T*H_inv = y via backward substitution
 *
 * Complexity: O(n^3) for n×n matrix with n = num_params.
 * For typical IFT (n ≤ 6), this is negligible compared to experiments.
 *
 * Returns 0 on success, -1 if Cholesky fails (matrix not PD).
 */
int ift_hessian_invert_cholesky(const double *hessian, uint8_t n,
                                 double *hessian_inv)
{
    if (hessian == NULL || hessian_inv == NULL || n == 0) return -1;

    /* Copy hessian to working array (will be modified by Cholesky) */
    double *L = (double *)calloc(n * n, sizeof(double));
    if (L == NULL) return -1;

    uint8_t i, j, k;
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            L[i * n + j] = hessian[i * n + j];
        }
    }

    /* Cholesky decomposition: H = L*L^T, L stored in lower triangle */
    for (j = 0; j < n; j++) {
        double diag_sum = 0.0;
        for (k = 0; k < j; k++) {
            diag_sum += L[j * n + k] * L[j * n + k];
        }
        double diag = L[j * n + j] - diag_sum;

        if (diag <= IFT_EPSILON) {
            free(L);
            return -1;  /* Not positive definite */
        }

        L[j * n + j] = sqrt(diag);

        for (i = j + 1; i < n; i++) {
            double off_sum = 0.0;
            for (k = 0; k < j; k++) {
                off_sum += L[i * n + k] * L[j * n + k];
            }
            L[i * n + j] = (L[i * n + j] - off_sum) / L[j * n + j];
        }
    }

    /* Zero upper triangle (Cholesky stores only lower) */
    for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) {
            L[i * n + j] = 0.0;
        }
    }

    /* Compute inverse: solve L*L^T * H_inv = I
     *
     * Step 1: Solve L*Y = I for Y (Y = L^{-1}*I, columns of L^{-1})
     * Step 2: Solve L^T*H_inv = Y (H_inv = L^{-T}*L^{-1})
     *
     * Approach: work column by column.
     */

    /* Initialize H_inv and temp Y matrix */
    double *Y = (double *)calloc(n * n, sizeof(double));
    if (Y == NULL) {
        free(L);
        return -1;
    }

    /* Step 1: Forward substitution L*Y = I */
    for (k = 0; k < n; k++) {
        /* Solve L * y_k = e_k (k-th unit vector) */
        for (i = 0; i < n; i++) {
            double sum = (i == k) ? 1.0 : 0.0;
            for (j = 0; j < i; j++) {
                sum -= L[i * n + j] * Y[j * n + k];
            }
            Y[i * n + k] = sum / L[i * n + i];
        }
    }

    /* Step 2: Backward substitution L^T * H_inv = Y */
    for (k = 0; k < n; k++) {
        for (i = n; i > 0; i--) {
            uint8_t ii = i - 1;
            double sum = Y[ii * n + k];
            for (j = ii + 1; j < n; j++) {
                sum -= L[j * n + ii] * hessian_inv[j * n + k];  /* L^T[i,j] = L[j,i] */
            }
            hessian_inv[ii * n + k] = sum / L[ii * n + ii];
        }
    }

    free(L);
    free(Y);
    return 0;
}

/* ---------------------------------------------------------------------------
 * L4: Gradient Utilities
 * ------------------------------------------------------------------------- */

double ift_gradient_norm(const ift_gradient_t *gradient)
{
    if (gradient == NULL) return -1.0;

    double sum_sq = 0.0;
    uint8_t j;
    for (j = 0; j < gradient->num_params; j++) {
        sum_sq += gradient->values[j] * gradient->values[j];
    }
    return sqrt(sum_sq);
}

void ift_gradient_precondition(ift_gradient_t *gradient,
                                const double *hessian, uint8_t n)
{
    if (gradient == NULL || hessian == NULL || n == 0) return;

    uint8_t j;
    for (j = 0; j < n && j < gradient->num_params; j++) {
        double diag = hessian[j * n + j];
        if (fabs(diag) > IFT_EPSILON) {
            gradient->values[j] /= sqrt(diag);
        }
    }
}

double ift_gradient_angle(const ift_gradient_t *g1,
                           const ift_gradient_t *g2)
{
    if (g1 == NULL || g2 == NULL) return -2.0;
    if (g1->num_params != g2->num_params) return -1.0;

    double dot = 0.0, n1 = 0.0, n2 = 0.0;
    uint8_t j;
    for (j = 0; j < g1->num_params; j++) {
        dot += g1->values[j] * g2->values[j];
        n1 += g1->values[j] * g1->values[j];
        n2 += g2->values[j] * g2->values[j];
    }

    double denom = sqrt(n1 * n2);
    if (denom < IFT_EPSILON) return 0.0;

    return dot / denom;
}

void ift_gradient_projection(ift_gradient_t *gradient,
                              const double *param_min,
                              const double *param_max,
                              uint8_t n)
{
    if (gradient == NULL || param_min == NULL || param_max == NULL) return;

    uint8_t j;
    for (j = 0; j < n && j < gradient->num_params; j++) {
        if (gradient->values[j] < param_min[j]) {
            gradient->values[j] = param_min[j];
        }
        if (gradient->values[j] > param_max[j]) {
            gradient->values[j] = param_max[j];
        }
    }
}

/**
 * ift_estimate_gradient_frequency: Frequency-band-limited gradient estimation.
 *
 * Applies a bandpass filter centered at center_freq with bandwidth bw
 * before computing correlations. This focuses the optimization on
 * performance in a specific frequency band.
 *
 * The filter is a 2nd-order Butterworth bandpass implemented as IIR.
 */
int ift_estimate_gradient_frequency(const double *normal_output,
                                     const double *normal_input,
                                     double *const *gradient_output,
                                     double *const *gradient_input,
                                     uint32_t n_samples, double lambda,
                                     double center_freq_hz, double bw_hz,
                                     double Ts,
                                     ift_gradient_t *gradient,
                                     uint8_t num_params)
{
    if (normal_output == NULL || normal_input == NULL) return -1;
    if (gradient == NULL) return -1;
    if (n_samples == 0 || num_params == 0) return -1;

    /* Design 2nd-order bandpass Butterworth filter */
    double w0 = 2.0 * M_PI * center_freq_hz * Ts;
    double bw = 2.0 * M_PI * bw_hz * Ts;

    /* Bilinear transform coefficients for bandpass:
     * H(z) = (b0 + b1*z^{-1} + b2*z^{-2}) / (1 + a1*z^{-1} + a2*z^{-2})
     */
    double alpha = sin(w0) * sinh(log(2.0) / 2.0 * bw * w0 / sin(w0));
    double a0 = 1.0 + alpha;

    double b0 = alpha;
    double b1_den[2] = {-2.0 * cos(w0) / a0, (1.0 - alpha) / a0};
    double a1_coeffs[3] = {b0 / a0, 0.0, -b0 / a0};
    double a2_coeffs[2] = {b1_den[0], b1_den[1]};

    /* Use the extended estimator with the bandpass filter */
    return ift_estimate_gradient_extended(normal_output, normal_input,
                                           gradient_output, gradient_input,
                                           a1_coeffs, a2_coeffs,
                                           NULL, NULL,
                                           2, n_samples, lambda,
                                           gradient, num_params);
}
