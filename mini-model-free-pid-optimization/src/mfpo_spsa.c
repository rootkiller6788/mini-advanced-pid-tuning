/**
 * @file mfpo_spsa.c
 * @brief Simultaneous Perturbation Stochastic Approximation Implementation
 *
 * Implements the SPSA algorithm of Spall (1992) for gradient-free stochastic
 * optimization. SPSA uses only two function evaluations per gradient
 * approximation, independent of problem dimension, making it the most
 * efficient stochastic approximation method for PID tuning.
 *
 * @section knowledge Knowledge Coverage
 * - L1: Stochastic gradient, perturbation vector definitions
 * - L2: Gradient-free stochastic optimization concept
 * - L3: Gain sequences, perturbation distributions
 * - L4: Convergence conditions (Spall 1992): α > 0, γ > 0, α - 2γ > 0
 * - L5: SPSA algorithm with gradient averaging
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "../include/mfpo_types.h"
#include "../include/mfpo_spsa.h"

/* Forward declaration of random functions from core */
extern double mfpo_rand_uniform(void);
extern double mfpo_rand_gaussian(void);
extern double mfpo_rand_bernoulli(void);
extern void   mfpo_rand_seed(unsigned int seed);

/* ==========================================================================
 * L5: SPSA Configuration Initialization
 *
 * Default values from Spall (2003), Section 7.5:
 *   α = 0.602, γ = 0.101 are asymptotically optimal for gradient-free SA
 *   A = 100 (stability constant, ~10% of expected iterations)
 *   a, c: problem-dependent, chosen so that initial step is reasonable
 * ========================================================================== */

void mfpo_spsa_config_init(mfpo_spsa_config_t *cfg)
{
    if (!cfg) return;
    cfg->a         = 0.1;
    cfg->A         = 100.0;
    cfg->c         = 0.01;
    cfg->alpha     = 0.602;
    cfg->gamma     = 0.101;
    cfg->max_iter  = 1000;
    cfg->max_eval  = 5000;
    cfg->tol_g     = 1e-5;
    cfg->perturb_type    = MFPO_SPSA_BERNOULLI;
    cfg->avg_method      = MFPO_SPSA_SIMPLE_AVERAGING;
    cfg->n_grad_avg      = 2;
    cfg->adaptive_gain   = 0;
    cfg->min_gain_ratio  = 0.01;
    cfg->constraint_penalty = 0;
    cfg->penalty_weight  = 1000.0;
}

/* ==========================================================================
 * L3: Gain Sequence Computation
 *
 * Standard gain sequences guarantee convergence (Spall 1992):
 *   a_k = a / (k + A)^α       — step size → 0
 *   c_k = c / k^γ             — perturbation size → 0
 *
 * Constraints for convergence:
 *   α > 0, γ > 0, α - 2γ > 0  ⇒ α / (2γ) > 1
 *   With α=0.602, γ=0.101: α/(2γ) ≈ 2.98 > 1 ✓
 * ========================================================================== */

double mfpo_spsa_gain_a(double a, double A, double alpha, int k)
{
    /* k is 0-indexed; add 1 for standard formula */
    double denominator = pow((double)(k + 1) + A, alpha);
    if (denominator < 1e-15) return a;
    return a / denominator;
}

double mfpo_spsa_gain_c(double c, double gamma, int k)
{
    /* k is 0-indexed; use k+1 to avoid division by zero */
    double denominator = pow((double)(k + 1), gamma);
    if (denominator < 1e-15) return c;
    return c / denominator;
}

/* ==========================================================================
 * L3: Perturbation Vector Generation
 *
 * Standard SPSA uses independent symmetric Bernoulli ±1 perturbations
 * because they satisfy the regularity conditions and minimize the
 * variance of the gradient estimate.
 *
 * Conditions for perturbation distribution Δ:
 *   E[Δ_i] = 0
 *   E[Δ_i^{-1}] = 0 (or well-defined)
 *   E[Δ_i^{-2}] < ∞
 *   Δ_i independent
 *
 * Bernoulli satisfies: E[Δ_i] = 0, E[Δ_i^{-2}] = 1 ✓
 * ========================================================================== */

void mfpo_spsa_generate_perturbation(double delta[3], mfpo_spsa_perturb_t type)
{
    switch (type) {
        case MFPO_SPSA_BERNOULLI:
            delta[0] = mfpo_rand_bernoulli();
            delta[1] = mfpo_rand_bernoulli();
            delta[2] = mfpo_rand_bernoulli();
            break;

        case MFPO_SPSA_SEGMENTED_UNIFORM:
            /* U(-1, 1) for each component */
            delta[0] = 2.0 * mfpo_rand_uniform() - 1.0;
            delta[1] = 2.0 * mfpo_rand_uniform() - 1.0;
            delta[2] = 2.0 * mfpo_rand_uniform() - 1.0;
            break;

        case MFPO_SPSA_GAUSSIAN:
            /* Standard Gaussian for each component */
            delta[0] = mfpo_rand_gaussian();
            delta[1] = mfpo_rand_gaussian();
            delta[2] = mfpo_rand_gaussian();
            break;

        default:
            delta[0] = delta[1] = delta[2] = 0.0;
            break;
    }
}

/* ==========================================================================
 * L5: Two-Sided Gradient Approximation
 *
 * The fundamental SPSA gradient estimate:
 *   ĝ_k(i) = [f(x_k + c_k·Δ_k) - f(x_k - c_k·Δ_k)] / (2·c_k·Δ_k(i))
 *
 * This requires exactly 2 function evaluations for any dimension.
 * For comparison: finite-difference requires n+1 evaluations.
 *
 * Variance of ĝ_k is O(1/c_k²), so c_k must decay slowly enough
 * (hence γ ≈ 0.101 is optimal, balancing bias and variance).
 * ========================================================================== */

void mfpo_spsa_gradient_approx(
    mfpo_objective_t obj,
    void *userdata,
    const double x[3],
    const double delta[3],
    double c_k,
    double grad[3])
{
    /* f(x + c_k * Δ) */
    double x_plus[3] = {
        x[0] + c_k * delta[0],
        x[1] + c_k * delta[1],
        x[2] + c_k * delta[2]
    };
    double f_plus = obj((const mfpo_pid_params_t*)x_plus, userdata);

    /* f(x - c_k * Δ) */
    double x_minus[3] = {
        x[0] - c_k * delta[0],
        x[1] - c_k * delta[1],
        x[2] - c_k * delta[2]
    };
    double f_minus = obj((const mfpo_pid_params_t*)x_minus, userdata);

    /* ĝ_k(i) = (f_plus - f_minus) / (2 * c_k * Δ_i) */
    double inv_2c = 0.5 / (c_k + 1e-15);

    grad[0] = (f_plus - f_minus) * inv_2c / (delta[0] + 1e-15);
    grad[1] = (f_plus - f_minus) * inv_2c / (delta[1] + 1e-15);
    grad[2] = (f_plus - f_minus) * inv_2c / (delta[2] + 1e-15);
}

/* ==========================================================================
 * L5: Gradient Averaging for Noise Reduction
 *
 * Averaging N independent gradient estimates reduces variance by factor N.
 * The cost is 2N function evaluations per iteration.
 *
 * Simple averaging: generate N perturbations, average their gradient estimates.
 * Adaptive averaging: increase N as convergence progresses (Spall 2003).
 * ========================================================================== */

void mfpo_spsa_average_gradients(
    mfpo_objective_t obj,
    void *userdata,
    const double x[3],
    double c_k,
    int n_samples,
    double avg_grad[3])
{
    avg_grad[0] = 0.0;
    avg_grad[1] = 0.0;
    avg_grad[2] = 0.0;

    for (int s = 0; s < n_samples; s++) {
        double delta[3];
        double grad_s[3];

        mfpo_spsa_generate_perturbation(delta, MFPO_SPSA_BERNOULLI);
        mfpo_spsa_gradient_approx(obj, userdata, x, delta, c_k, grad_s);

        avg_grad[0] += grad_s[0];
        avg_grad[1] += grad_s[1];
        avg_grad[2] += grad_s[2];
    }

    double inv_n = 1.0 / (double)n_samples;
    avg_grad[0] *= inv_n;
    avg_grad[1] *= inv_n;
    avg_grad[2] *= inv_n;
}

/* ==========================================================================
 * L2: Utility Functions
 * ========================================================================== */

double mfpo_spsa_gradient_norm(const double grad[3])
{
    return sqrt(grad[0]*grad[0] + grad[1]*grad[1] + grad[2]*grad[2]);
}

void mfpo_spsa_project_bounds(double x[3], const mfpo_param_bounds_t *bounds)
{
    if (!x || !bounds) return;
    if (x[0] < bounds->Kp_min) x[0] = bounds->Kp_min;
    if (x[0] > bounds->Kp_max) x[0] = bounds->Kp_max;
    if (x[1] < bounds->Ki_min) x[1] = bounds->Ki_min;
    if (x[1] > bounds->Ki_max) x[1] = bounds->Ki_max;
    if (x[2] < bounds->Kd_min) x[2] = bounds->Kd_min;
    if (x[2] > bounds->Kd_max) x[2] = bounds->Kd_max;
}

/* ==========================================================================
 * L2: Penalty Method for Bound Constraints
 *
 * Transform constrained problem into unconstrained via penalty function:
 *   P(x) = f(x) + w * Σ_i [max(0, x_i - u_i)^2 + max(0, l_i - x_i)^2]
 *
 * where w is the penalty weight. This is a smooth (C¹) penalty formulation
 * suitable for gradient-based methods.
 * ========================================================================== */

double mfpo_spsa_penalty_cost(const double x[3],
                               const mfpo_param_bounds_t *bounds,
                               mfpo_objective_t obj,
                               void *userdata,
                               double weight)
{
    double f = obj((const mfpo_pid_params_t*)x, userdata);

    double penalty = 0.0;
    double viol;

    /* Kp bounds */
    viol = 0.0;
    if (x[0] < bounds->Kp_min) viol = bounds->Kp_min - x[0];
    if (x[0] > bounds->Kp_max) viol = x[0] - bounds->Kp_max;
    penalty += viol * viol;

    /* Ki bounds */
    viol = 0.0;
    if (x[1] < bounds->Ki_min) viol = bounds->Ki_min - x[1];
    if (x[1] > bounds->Ki_max) viol = x[1] - bounds->Ki_max;
    penalty += viol * viol;

    /* Kd bounds */
    viol = 0.0;
    if (x[2] < bounds->Kd_min) viol = bounds->Kd_min - x[2];
    if (x[2] > bounds->Kd_max) viol = x[2] - bounds->Kd_max;
    penalty += viol * viol;

    return f + weight * penalty;
}

/* ==========================================================================
 * L5: Main SPSA Optimization Loop
 *
 * Implements the standard SPSA algorithm with optional gradient averaging
 * and adaptive gain tuning.
 *
 * Time complexity: O(max_iter · n_grad_avg) where each gradient estimate
 *                  costs exactly 2 function evaluations
 * Space complexity: O(1)
 * ========================================================================== */

int mfpo_spsa_optimize(
    mfpo_objective_t obj,
    void *userdata,
    const mfpo_param_bounds_t *bounds,
    const double x0[3],
    const mfpo_spsa_config_t *cfg,
    mfpo_optim_result_t *result,
    mfpo_history_t *history)
{
    if (!obj || !cfg || !result) return -1;

    double x[3] = {x0[0], x0[1], x0[2]};
    mfpo_spsa_project_bounds(x, bounds);

    /* Evaluate initial point */
    double f_x;
    if (cfg->constraint_penalty) {
        f_x = mfpo_spsa_penalty_cost(x, bounds, obj, userdata, cfg->penalty_weight);
    } else {
        mfpo_pid_params_t params = {x[0], x[1], x[2]};
        f_x = obj(&params, userdata);
    }

    double best_f = f_x;
    double best_x[3] = {x[0], x[1], x[2]};
    int evals = 1;

    double a_k = cfg->a;
    double c_k = cfg->c;

    if (history) {
        mfpo_history_append(history, 0, best_f, best_x[0], best_x[1], best_x[2]);
    }

    for (int k = 0; k < cfg->max_iter && evals < cfg->max_eval; k++) {

        /* Compute gain sequences */
        a_k = mfpo_spsa_gain_a(cfg->a, cfg->A, cfg->alpha, k);
        c_k = mfpo_spsa_gain_c(cfg->c, cfg->gamma, k);

        /* Adaptive gain: reduce minimum if stuck */
        if (cfg->adaptive_gain && a_k < cfg->a * cfg->min_gain_ratio) {
            a_k = cfg->a * cfg->min_gain_ratio;
        }

        /* Gradient approximation */
        double grad[3];
        int n_avg = 1;

        switch (cfg->avg_method) {
            case MFPO_SPSA_NO_AVERAGING:
                {
                    double delta[3];
                    mfpo_spsa_generate_perturbation(delta, cfg->perturb_type);
                    mfpo_spsa_gradient_approx(obj, userdata, x, delta, c_k, grad);
                    evals += 2;
                }
                break;

            case MFPO_SPSA_SIMPLE_AVERAGING:
                n_avg = cfg->n_grad_avg;
                mfpo_spsa_average_gradients(obj, userdata, x, c_k, n_avg, grad);
                evals += 2 * n_avg;
                break;

            case MFPO_SPSA_ADAPTIVE_AVERAGING:
                /* Increase averaging with iteration count */
                n_avg = cfg->n_grad_avg + k / 50;
                if (n_avg > 10) n_avg = 10;
                mfpo_spsa_average_gradients(obj, userdata, x, c_k, n_avg, grad);
                evals += 2 * n_avg;
                break;
        }

        /* Gradient norm for convergence checking */
        double g_norm = mfpo_spsa_gradient_norm(grad);
        if (g_norm < cfg->tol_g) {
            break;
        }

        /* Update: x_{k+1} = x_k - a_k * ĝ_k */
        x[0] -= a_k * grad[0];
        x[1] -= a_k * grad[1];
        x[2] -= a_k * grad[2];

        /* Project onto bounds */
        mfpo_spsa_project_bounds(x, bounds);

        /* Evaluate at new point */
        if (cfg->constraint_penalty) {
            f_x = mfpo_spsa_penalty_cost(x, bounds, obj, userdata, cfg->penalty_weight);
        } else {
            mfpo_pid_params_t params = {x[0], x[1], x[2]};
            f_x = obj(&params, userdata);
        }
        evals++;

        /* Track best */
        if (f_x < best_f) {
            best_f = f_x;
            best_x[0] = x[0];
            best_x[1] = x[1];
            best_x[2] = x[2];
        }

        if (history) {
            mfpo_history_append(history, k + 1, best_f,
                                best_x[0], best_x[1], best_x[2]);
        }
    }

    result->best_params.Kp = best_x[0];
    result->best_params.Ki = best_x[1];
    result->best_params.Kd = best_x[2];
    result->best_cost     = best_f;
    result->iterations    = (int)(evals * 0.5); /* rough estimate of SPSA iterations */
    result->func_evals    = evals;
    result->converged     = (evals < cfg->max_eval) ? 1 : 0;
    result->final_tolerance = c_k;
    result->elapsed_time_ms = 0.0;

    return 0;
}
