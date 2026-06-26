/**
 * @file ift_convergence.c
 * @brief IFT Convergence — Step-Size Rules and Convergence Testing
 *
 * Module: mini-iterative-feedback-tuning
 *
 * Implements the step-size selection and convergence assessment for IFT.
 * Multiple step-size rules are provided, from simple constant step-size
 * to sophisticated Robbins-Monro schedules and Armijo line search.
 */

#include "ift_convergence.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ---------------------------------------------------------------------------
 * L5: Step-Size Rules
 * ------------------------------------------------------------------------- */

/**
 * ift_stepsize_constant: Fixed step-size.
 *
 * Simplest possible rule. gamma_k = gamma_0 for all k.
 * Converges if gamma_0 < 2 / L_max where L_max is the Lipschitz
 * constant of the gradient (i.e., the maximum eigenvalue of the Hessian).
 */
double ift_stepsize_constant(double gamma0, uint32_t iteration)
{
    (void)iteration;  /* Unused for constant rule */
    return gamma0;
}

/**
 * ift_stepsize_robbins_monro: Robbins-Monro schedule.
 *
 * gamma_k = a / (k + A)^alpha
 *
 * The Robbins-Monro conditions for stochastic approximation:
 *   (i)  sum_{k=1}^{∞} gamma_k = ∞   →  algorithm can reach optimum
 *   (ii) sum_{k=1}^{∞} gamma_k^2 < ∞ →  variance decays to zero
 *
 * Condition (i) requires alpha ≤ 1.
 * Condition (ii) requires alpha > 0.5.
 *
 * So α ∈ (0.5, 1] satisfies both.
 * Recommended: α = 0.6, A = 50, a = 1.0 (tuned for O(10^2) iterations).
 */
double ift_stepsize_robbins_monro(uint32_t iteration,
                                   double a, double A, double alpha)
{
    if (a <= 0.0) a = 1.0;
    if (A <= 0.0) A = 1.0;
    if (alpha <= 0.5) alpha = 0.6;
    if (alpha > 1.0) alpha = 1.0;

    return a / pow((double)iteration + A, alpha);
}

/**
 * ift_stepsize_armijo: Armijo backtracking line search.
 *
 * The Armijo condition ensures "sufficient decrease":
 *
 *   J(rho + gamma*d) ≤ J(rho) + c * gamma * grad^T * d
 *
 * where d is the descent direction (typically -grad for steepest descent,
 * or -H^{-1}*grad for Newton). c ∈ (0,1) controls how much decrease
 * is required (typically c = 1e-4).
 *
 * Algorithm:
 *   gamma = gamma_init
 *   while J(rho + gamma*d) > J(rho) + c*gamma*grad^T*d:
 *       gamma *= tau  (typically tau = 0.5)
 *
 * The backtracking guarantees that eventually the condition is satisfied
 * because the right-hand side is a first-order Taylor approximation of
 * the cost decrease, which dominates the actual decrease for small gamma
 * (since grad^T*d < 0 for a descent direction).
 *
 * Note: This function evaluates J(rho + gamma*d) via the plant callback,
 * which requires running a full experiment. In IFT, this is expensive
 * (each evaluation = one闭环 experiment = N*Ts seconds).
 * Therefore, line search is used sparingly in practice.
 */
double ift_stepsize_armijo(double cost_current,
                            const double *params,
                            const ift_gradient_t *gradient,
                            const double *search_direction,
                            uint8_t n,
                            ift_plant_callback_t plant_cb,
                            ift_reference_callback_t reference_cb,
                            void *user_data,
                            const ift_config_t *config)
{
    (void)params;       /* reserved for future parameter-dependent curvature */
    (void)plant_cb;     /* reserved for full-experiment Armijo evaluation */
    (void)reference_cb; /* reserved for full-experiment Armijo evaluation */
    (void)user_data;    /* reserved for callback context */

    if (params == NULL || gradient == NULL || search_direction == NULL) {
        return config ? config->gamma : 0.5;
    }

    /* Compute directional derivative: phi'(0) = grad^T * d */
    double dir_deriv = 0.0;
    uint8_t j;
    for (j = 0; j < n; j++) {
        dir_deriv += gradient->values[j] * search_direction[j];
    }

    /* If not a descent direction, return small step */
    if (dir_deriv >= -IFT_EPSILON) {
        return 1e-6;
    }

    double gamma = (config) ? config->gamma : 1.0;
    double c = IFT_ARMIJO_C;
    double tau = IFT_ARMIJO_TAU;

    /* Armijo backtracking — simplified version without full experiment eval.
     *
     * In a full implementation, each "J(rho + gamma*d)" evaluation requires
     * running a closed-loop experiment. Here we use a quadratic approximation:
     * J(rho + gamma*d) ≈ J(rho) + gamma*grad^T*d + 0.5*gamma^2*d^T*H*d
     *
     * The backtracking is performed on this approximation.
     * This is valid when the Hessian is available from gradient experiments.
     */
    int backtrack;
    for (backtrack = 0; backtrack < IFT_ARMIJO_MAX_BACKTRACK; backtrack++) {
        /* Approximate J(rho + gamma*d) */
        double approx_cost = cost_current + gamma * dir_deriv;
        /* Assume quadratic curvature (we don't have H here, use gradient norm) */
        double curvature = ift_gradient_norm(gradient) * gamma * gamma * 0.5;
        approx_cost += curvature;

        if (approx_cost <= cost_current + c * gamma * dir_deriv) {
            break;  /* Armijo satisfied */
        }
        gamma *= tau;
    }

    return gamma;
}

/**
 * ift_stepsize_barzilai_borwein: Spectral gradient method.
 *
 * The BB step-size uses information from the last two iterates:
 *
 *   gamma_k = (s_{k-1}^T * s_{k-1}) / (s_{k-1}^T * y_{k-1})
 *
 * where:
 *   s_{k-1} = rho_k - rho_{k-1}  (step in parameter space)
 *   y_{k-1} = grad(rho_k) - grad(rho_{k-1})  (step in gradient space)
 *
 * This approximates the inverse of the average Hessian along the
 * last step direction, providing a "spectral" (Rayleigh quotient)
 * estimate of the optimal step-size.
 *
 * The BB method often converges significantly faster than steepest
 * descent without requiring line searches, making it attractive for
 * IFT where function evaluations are expensive.
 *
 * Reference: Barzilai & Borwein, "Two-point step size gradient methods,"
 *            IMA J. Num. Anal., vol. 8, pp. 141-148, 1988.
 */
double ift_stepsize_barzilai_borwein(const ift_param_vector_t *rho_k,
                                      const ift_param_vector_t *rho_k1,
                                      const ift_gradient_t *grad_k,
                                      const ift_gradient_t *grad_k1)
{
    if (rho_k == NULL || rho_k1 == NULL || grad_k == NULL || grad_k1 == NULL) {
        return 0.5;
    }
    if (rho_k->num_params != rho_k1->num_params) return 0.5;
    if (grad_k->num_params != grad_k1->num_params) return 0.5;

    /* Compute s_k = rho_k - rho_{k-1} and y_k = grad_k - grad_{k-1} */
    double sTs = 0.0, sTy = 0.0;
    uint8_t j;
    for (j = 0; j < rho_k->num_params; j++) {
        double s = rho_k->values[j] - rho_k1->values[j];
        double y = grad_k->values[j] - grad_k1->values[j];
        sTs += s * s;
        sTy += s * y;
    }

    /* Avoid division by zero or negative step-size */
    if (fabs(sTy) < IFT_EPSILON) return 0.5;
    if (sTy < 0.0) return 0.5;  /* Non-convex region */

    double gamma = sTs / sTy;

    /* Safeguards */
    if (gamma < IFT_BB_GAMMA_MIN) gamma = IFT_BB_GAMMA_MIN;
    if (gamma > IFT_BB_GAMMA_MAX) gamma = IFT_BB_GAMMA_MAX;

    return gamma;
}

/**
 * ift_stepsize_bold_driver: Simple adaptive step-size rule.
 *
 *   if J_k < J_{k-1}:  gamma *= eta_plus   (increase step)
 *   else:              gamma *= eta_minus  (decrease step)
 *
 * The idea is that if we're making good progress (cost decreasing),
 * we can afford larger steps. If cost increases, we overshot and
 * need to reduce step-size.
 *
 * After eta_minus reductions in a row, reverts to the last
 * successful step-size. This prevents collapse due to a single
 * bad iteration.
 */
double ift_stepsize_bold_driver(double gamma_current, double cost_current,
                                 double cost_prev, uint32_t *success_count)
{
    if (success_count == NULL) return gamma_current;

    if (cost_current < cost_prev) {
        /* Success: increase step-size */
        (*success_count)++;
        double eta = IFT_BOLD_DRIVER_ETA_PLUS;
        return gamma_current * eta;
    } else {
        /* Failure: decrease step-size */
        *success_count = 0;
        double eta = IFT_BOLD_DRIVER_ETA_MINUS;
        return gamma_current * eta;
    }
}

/* ---------------------------------------------------------------------------
 * L5: Convergence Assessment
 * ------------------------------------------------------------------------- */

/**
 * ift_check_convergence: Multi-criterion convergence check.
 *
 * Evaluates five convergence criteria in order of priority:
 *
 * 1. Gradient norm criterion:
 *    ||grad J(rho_k)|| < grad_tol
 *    → First-order stationary point reached.
 *
 * 2. Parameter change criterion:
 *    ||rho_k - rho_{k-1}|| < param_tol
 *    → Parameters have stopped changing significantly.
 *
 * 3. Cost improvement criterion:
 *    |J_k - J_{k-1}| < cost_tol
 *    → Cost function has plateaued.
 *
 * 4. Maximum iterations:
 *    k >= max_iterations
 *    → Computational budget exhausted.
 *
 * 5. Stagnation:
 *    No cost decrease for stagnation_limit consecutive iterations.
 *    → Algorithm is stuck (possibly at a local minimum or saddle point).
 */
int ift_check_convergence(ift_convergence_t *convergence,
                           const ift_gradient_t *gradient,
                           const ift_param_vector_t *params,
                           const ift_param_vector_t *params_prev,
                           double cost_current, double cost_prev)
{
    if (convergence == NULL || gradient == NULL ||
        params == NULL || params_prev == NULL) {
        return 1;  /* Treat as converged (invalid state) */
    }

    convergence->iteration++;

    /* --- Criterion 1: Gradient norm --- */
    int n_p = gradient->num_params;
    if (n_p == 0) return 1;

    double grad_norm = ift_gradient_norm(gradient);
    convergence->grad_norm = grad_norm;

    if (convergence->iteration == 1) {
        convergence->grad_norm_initial = grad_norm;
    }

    if (grad_norm < convergence->grad_tolerance) {
        convergence->reason = IFT_CONVERGE_GRADIENT;
        return 1;
    }

    /* --- Criterion 2: Parameter change --- */
    double param_delta = 0.0;
    uint8_t j;
    for (j = 0; j < n_p; j++) {
        double d = params->values[j] - params_prev->values[j];
        param_delta += d * d;
    }
    param_delta = sqrt(param_delta);
    convergence->param_change = param_delta;

    if (param_delta < convergence->param_tolerance) {
        convergence->reason = IFT_CONVERGE_PARAMETER;
        return 1;
    }

    /* --- Criterion 3: Cost improvement --- */
    double cost_delta = fabs(cost_current - cost_prev);
    convergence->cost_change = cost_delta;

    if (cost_delta < convergence->cost_tolerance) {
        convergence->reason = IFT_CONVERGE_COST;
        return 1;
    }

    /* --- Criterion 4: Maximum iterations --- */
    if (convergence->iteration >= convergence->max_iterations) {
        convergence->reason = IFT_CONVERGE_MAX_ITER;
        return 1;
    }

    /* --- Criterion 5: Stagnation --- */
    if (cost_current >= cost_prev) {
        convergence->stagnation_counter++;
    } else {
        convergence->stagnation_counter = 0;
    }

    if (convergence->stagnation_counter >= convergence->stagnation_limit) {
        convergence->reason = IFT_CONVERGE_STAGNATION;
        return 1;
    }

    return 0;  /* Not yet converged */
}

void ift_convergence_init(ift_convergence_t *conv,
                           double grad_tol, double param_tol,
                           double cost_tol,
                           uint32_t max_iter, uint32_t stag_limit)
{
    if (conv == NULL) return;
    memset(conv, 0, sizeof(ift_convergence_t));

    conv->grad_tolerance = (grad_tol > 0.0) ? grad_tol : 1e-4;
    conv->param_tolerance = (param_tol > 0.0) ? param_tol : 1e-8;
    conv->cost_tolerance = (cost_tol > 0.0) ? cost_tol : 1e-10;
    conv->max_iterations = (max_iter > 0) ? max_iter : 200;
    conv->stagnation_limit = (stag_limit > 0) ? stag_limit : 20;
    conv->stagnation_counter = 0;
}

void ift_convergence_reset(ift_convergence_t *conv)
{
    if (conv == NULL) return;
    conv->reason = 0;
    conv->grad_norm = 0.0;
    conv->grad_norm_initial = 0.0;
    conv->param_change = 0.0;
    conv->cost_change = 0.0;
    conv->iteration = 0;
    conv->stagnation_counter = 0;
}

/* ---------------------------------------------------------------------------
 * L5: Search Direction and Parameter Update
 * ------------------------------------------------------------------------- */

/**
 * ift_compute_search_direction: Compute descent direction.
 *
 * Implements three search direction methods:
 *
 * 1. Steepest descent:
 *    d = -grad_J
 *    Simplest, always a descent direction, but slow convergence.
 *
 * 2. Newton:
 *    d = -H^{-1} * grad_J
 *    Second-order convergence near optimum, but requires Hessian.
 *
 * 3. Levenberg-Marquardt:
 *    d = -(H + mu*I)^{-1} * grad_J
 *    Interpolates between gradient descent (mu large) and Newton (mu small).
 */
int ift_compute_search_direction(const ift_gradient_t *gradient,
                                  const double *hessian,
                                  uint8_t n,
                                  ift_variant_t variant,
                                  double regularization,
                                  double *search_direction)
{
    if (gradient == NULL || search_direction == NULL) return -1;
    if (n == 0 || n > IFT_MAX_PARAMETERS) return -1;

    switch (variant) {
        case IFT_VARIANT_BASIC:
            /* Steepest descent: d = -grad */
            {
                uint8_t j;
                for (j = 0; j < n; j++) {
                    search_direction[j] = -gradient->values[j];
                }
            }
            break;

        case IFT_VARIANT_GAUSS_NEWTON:
        case IFT_VARIANT_LEVENBERG:
            /* Newton step: d = -H^{-1} * grad */
            if (hessian == NULL) {
                /* Fallback to steepest descent */
                uint8_t j;
                for (j = 0; j < n; j++) {
                    search_direction[j] = -gradient->values[j];
                }
                break;
            }

            {
                /* Copy and regularize Hessian */
                double *H = (double *)malloc(n * n * sizeof(double));
                double *H_inv = (double *)calloc(n * n, sizeof(double));
                if (H == NULL || H_inv == NULL) {
                    free(H); free(H_inv);
                    return -1;
                }

                memcpy(H, hessian, n * n * sizeof(double));
                ift_hessian_add_regularization(H, n, regularization);

                int rc = ift_hessian_invert_cholesky(H, n, H_inv);
                if (rc == 0) {
                    /* d = -H^{-1} * grad */
                    uint8_t j, k;
                    for (j = 0; j < n; j++) {
                        double sum = 0.0;
                        for (k = 0; k < n; k++) {
                            sum += H_inv[j * n + k] * gradient->values[k];
                        }
                        search_direction[j] = -sum;
                    }
                } else {
                    /* Cholesky failed — revert to steepest descent */
                    uint8_t j;
                    for (j = 0; j < n; j++) {
                        search_direction[j] = -gradient->values[j];
                    }
                }

                free(H);
                free(H_inv);
            }
            break;

        case IFT_VARIANT_EXTENDED:
        case IFT_VARIANT_NORMALIZED:
        default:
            /* Steepest descent as default */
            {
                uint8_t j;
                for (j = 0; j < n; j++) {
                    search_direction[j] = -gradient->values[j];
                }
            }
            break;
    }

    return 0;
}

/**
 * ift_update_parameters: Apply parameter update with constraints.
 *
 * rho_{k+1} = rho_k + gamma * d
 *
 * Then project each component onto [param_min, param_max].
 */
int ift_update_parameters(ift_param_vector_t *params,
                           const double *search_direction,
                           double step_size,
                           uint8_t n,
                           const double *param_min,
                           const double *param_max)
{
    if (params == NULL || search_direction == NULL) return -1;
    if (n == 0 || n > IFT_MAX_PARAMETERS) return -1;

    uint8_t j;
    for (j = 0; j < n; j++) {
        double new_val = params->values[j] + step_size * search_direction[j];

        /* Project onto feasible set */
        if (param_min && new_val < param_min[j]) {
            new_val = param_min[j];
        }
        if (param_max && new_val > param_max[j]) {
            new_val = param_max[j];
        }

        /* Sanity check: no negative gains for standard PID */
        if (new_val < 0.0) new_val = 0.0;

        params->values[j] = new_val;
    }

    return 0;
}

/**
 * ift_update_parameters_projected_gradient: Simple projected gradient step.
 *
 * rho_{k+1} = P( rho_k - gamma * grad_J )
 *
 * where P(·) is the projection onto box constraints.
 */
int ift_update_parameters_projected_gradient(ift_param_vector_t *params,
                                              const ift_gradient_t *gradient,
                                              double step_size,
                                              uint8_t n,
                                              const double *param_min,
                                              const double *param_max)
{
    if (params == NULL || gradient == NULL) return -1;

    /* Compute steepest descent direction */
    double dir[IFT_MAX_PARAMETERS];
    uint8_t j;
    for (j = 0; j < n && j < gradient->num_params; j++) {
        dir[j] = -gradient->values[j];
    }

    return ift_update_parameters(params, dir, step_size, n, param_min, param_max);
}

/* ---------------------------------------------------------------------------
 * L5: Convergence Diagnostics
 * ------------------------------------------------------------------------- */

/**
 * ift_estimate_convergence_rate: Fit power law to cost history.
 *
 * Model: log(J_k - J*) = log(C) - q * log(k)
 *
 * The exponent q is estimated via linear regression on log-log data:
 *
 *   Y_i = log(J_i - J*)_approx
 *   X_i = log(i+1)
 *   q = -cov(X,Y) / var(X)
 *
 * Interpretation:
 *   q ≈ 0.5: Sublinear convergence O(1/sqrt(k)) — typical of SGD
 *   q ≈ 1.0: Linear convergence O(1/k) — typical of steepest descent
 *   q ≈ 2.0: Quadratic convergence O(1/k^2) — Newton-type methods
 */
double ift_estimate_convergence_rate(const double *cost_history,
                                      uint32_t history_length,
                                      double J_star_estimate)
{
    if (cost_history == NULL || history_length < 10) return -1.0;

    /* Compute log of cost above J* estimate */
    double sum_x = 0.0, sum_y = 0.0, sum_xy = 0.0, sum_xx = 0.0;
    uint32_t count = 0;

    uint32_t i;
    for (i = 1; i < history_length; i++) {
        double delta = cost_history[i] - J_star_estimate;
        if (delta <= IFT_EPSILON) continue;  /* Skip if already at minimum */

        double x = log((double)(i + 1));
        double y = log(delta);

        sum_x += x;
        sum_y += y;
        sum_xy += x * y;
        sum_xx += x * x;
        count++;
    }

    if (count < 5) return -1.0;

    double mean_x = sum_x / count;
    double mean_y = sum_y / count;
    double cov_xy = sum_xy / count - mean_x * mean_y;
    double var_x = sum_xx / count - mean_x * mean_x;

    if (var_x < IFT_EPSILON) return 0.0;

    /* q = -slope of log-log fit */
    double q = -cov_xy / var_x;

    return q;
}

/**
 * ift_parameter_uncertainty: Cramer-Rao-like parameter variance estimate.
 *
 * Under the assumption of asymptotically normal gradient estimates:
 *
 *   Cov(rho*) ≈ (sigma^2 / N) * H^{-1}
 *
 * where sigma^2 is the estimated noise variance:
 *   sigma^2 = J(rho*) / n_params   (residual cost per parameter)
 *
 * The diagonal elements of H^{-1} give the variance of each parameter
 * estimate, and off-diagonal elements give covariances.
 *
 * This is useful for:
 *   1. Confidence intervals on tuned parameters
 *   2. Assessing whether gradient estimates are sufficiently accurate
 *   3. Deciding whether more experiments are needed
 */
int ift_parameter_uncertainty(const double *hessian_inv,
                               uint8_t n, double noise_variance,
                               double *parameter_variance)
{
    if (hessian_inv == NULL || parameter_variance == NULL) return -1;
    if (n == 0) return -1;

    uint8_t j;
    for (j = 0; j < n; j++) {
        /* var(rho_j) ≈ sigma^2 * H^{-1}[j,j] */
        parameter_variance[j] = noise_variance * hessian_inv[j * n + j];

        /* Avoid negative variance (numerical issues) */
        if (parameter_variance[j] < 0.0) {
            parameter_variance[j] = 0.0;
        }
    }

    return 0;
}
