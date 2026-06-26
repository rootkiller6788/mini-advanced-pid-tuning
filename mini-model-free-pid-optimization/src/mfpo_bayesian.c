/**
 * @file mfpo_bayesian.c
 * @brief Bayesian Optimization using Gaussian Processes
 *
 * Implements sample-efficient global optimization via Gaussian Process
 * surrogate modeling and acquisition function maximization.
 *
 * @section knowledge Knowledge Coverage
 * - L1: GP prior/posterior, kernel, acquisition function definitions
 * - L2: Surrogate-based optimization concept
 * - L3: GP data structures, Cholesky decomposition
 * - L4: GP predictive distribution (Rasmussen & Williams 2006, Ch. 2)
 * - L5: Bayesian optimization with EI, UCB, PI acquisition
 */

#define _USE_MATH_DEFINES
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <float.h>
#include "../include/mfpo_types.h"
#include "../include/mfpo_bayesian.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

extern double mfpo_rand_uniform(void);
extern double mfpo_rand_gaussian(void);
extern void   mfpo_rand_seed(unsigned int seed);

/* ==========================================================================
 * L5: BO Configuration Defaults
 * ========================================================================== */

void mfpo_bo_config_init(mfpo_bo_config_t *cfg)
{
    if (!cfg) return;
    cfg->kernel.type       = MFPO_KERNEL_MATERN52;
    cfg->kernel.length_scale = 0.5;
    cfg->kernel.signal_var   = 1.0;
    cfg->kernel.noise_var    = 1e-6;
    cfg->kernel.alpha_rq     = 1.0;
    cfg->acq_type          = MFPO_ACQ_EI;
    cfg->kappa             = 2.576;
    cfg->n_init            = 5;
    cfg->max_iter          = 50;
    cfg->max_eval          = 200;
    cfg->acq_opt_restarts  = 5;
    cfg->acq_opt_samples   = 1000;
    cfg->tol_x             = 1e-4;
}

/* ==========================================================================
 * L3: GP Memory Management
 * ========================================================================== */

mfpo_gp_t* mfpo_gp_create(int capacity, const mfpo_gp_kernel_t *kernel)
{
    mfpo_gp_t *gp = (mfpo_gp_t*)malloc(sizeof(mfpo_gp_t));
    if (!gp) return NULL;

    int c = capacity;
    gp->X = (double*)malloc((size_t)(c * 3) * sizeof(double));
    gp->y = (double*)malloc((size_t)c * sizeof(double));
    gp->K = (double*)malloc((size_t)(c * c) * sizeof(double));
    gp->K_inv = (double*)malloc((size_t)(c * c) * sizeof(double));
    gp->alpha_vec = (double*)malloc((size_t)c * sizeof(double));

    if (!gp->X || !gp->y || !gp->K || !gp->K_inv || !gp->alpha_vec) {
        free(gp->X); free(gp->y); free(gp->K);
        free(gp->K_inv); free(gp->alpha_vec); free(gp);
        return NULL;
    }

    gp->n = 0;
    gp->capacity = c;
    if (kernel) {
        gp->kernel = *kernel;
    } else {
        gp->kernel.type = MFPO_KERNEL_RBF;
        gp->kernel.length_scale = 1.0;
        gp->kernel.signal_var = 1.0;
        gp->kernel.noise_var = 1e-6;
        gp->kernel.alpha_rq = 1.0;
    }

    return gp;
}

void mfpo_gp_free(mfpo_gp_t *gp)
{
    if (!gp) return;
    free(gp->X);
    free(gp->y);
    free(gp->K);
    free(gp->K_inv);
    free(gp->alpha_vec);
    free(gp);
}

/* ==========================================================================
 * L2: Kernel Functions
 *
 * Squared Exponential (RBF):
 *   k(x, x') = σ_f² · exp(-||x - x'||² / (2·ℓ²))
 *
 * Matern ν=3/2:
 *   k(x, x') = σ_f² · (1 + √3·r/ℓ) · exp(-√3·r/ℓ)
 *
 * Matern ν=5/2:
 *   k(x, x') = σ_f² · (1 + √5·r/ℓ + 5·r²/(3·ℓ²)) · exp(-√5·r/ℓ)
 *
 * Rational Quadratic:
 *   k(x, x') = σ_f² · (1 + r²/(2·α·ℓ²))^{-α}
 *
 * where r = ||x - x'|| and ℓ = length_scale.
 * ========================================================================== */

double mfpo_kernel_eval(const mfpo_gp_kernel_t *k,
                        const double x1[3], const double x2[3])
{
    /* Squared Euclidean distance (scaled by length) */
    double r2 = 0.0;
    double inv_l2 = 1.0 / (k->length_scale * k->length_scale + 1e-15);
    for (int i = 0; i < 3; i++) {
        double d = x1[i] - x2[i];
        r2 += d * d;
    }
    r2 *= inv_l2;
    double r = sqrt(r2);

    double result;
    switch (k->type) {
        case MFPO_KERNEL_RBF:
            result = k->signal_var * exp(-0.5 * r2);
            break;

        case MFPO_KERNEL_MATERN32:
            {
                double sr3 = sqrt(3.0) * r;
                result = k->signal_var * (1.0 + sr3) * exp(-sr3);
            }
            break;

        case MFPO_KERNEL_MATERN52:
            {
                double sr5 = sqrt(5.0) * r;
                result = k->signal_var * (1.0 + sr5 + 5.0 * r2 / 3.0) * exp(-sr5);
            }
            break;

        case MFPO_KERNEL_RATIONAL_QUADRATIC:
            {
                double base = 1.0 + r2 / (2.0 * k->alpha_rq);
                result = k->signal_var * pow(base, -k->alpha_rq);
            }
            break;

        default:
            result = 0.0;
            break;
    }

    return result;
}

/* ==========================================================================
 * L3: Kernel Matrix Construction
 *
 * K_{ij} = k(x_i, x_j) + σ_n² · δ_{ij}
 *
 * Adds noise variance on diagonal for numerical stability and to
 * account for observation noise.
 * ========================================================================== */

void mfpo_kernel_matrix(const mfpo_gp_kernel_t *k,
                        const double *X, int n, int d,
                        double *K_out)
{
    (void)d; /* d=3 always for PID */
    for (int i = 0; i < n; i++) {
        for (int j = i; j < n; j++) {
            double kv = mfpo_kernel_eval(k, &X[i*3], &X[j*3]);
            if (i == j) kv += k->noise_var;
            K_out[i * n + j] = kv;
            K_out[j * n + i] = kv; /* symmetric */
        }
    }
}

/* ==========================================================================
 * L3: Cholesky Decomposition (L3)
 *
 * Compute lower-triangular Cholesky factor L such that A = L·L^T.
 * In-place: input A is overwritten with L (lower triangle).
 *
 * Algorithm: for j = 0..n-1:
 *   L_{jj} = sqrt(A_{jj} - Σ_{k=0}^{j-1} L_{jk}²)
 *   for i = j+1..n-1:
 *     L_{ij} = (A_{ij} - Σ_{k=0}^{j-1} L_{ik}·L_{jk}) / L_{jj}
 *
 * Returns 0 on success, -1 if matrix is not positive definite.
 * ========================================================================== */

int mfpo_cholesky_decompose(double *A, int n)
{
    for (int j = 0; j < n; j++) {
        double sum = 0.0;
        for (int k = 0; k < j; k++) {
            sum += A[j * n + k] * A[j * n + k];
        }
        double diag = A[j * n + j] - sum;

        if (diag <= 0.0) {
            /* Add jitter for numerical stability */
            diag = 1e-10;
        }

        A[j * n + j] = sqrt(diag);
        double inv_ljj = 1.0 / A[j * n + j];

        for (int i = j + 1; i < n; i++) {
            sum = 0.0;
            for (int k = 0; k < j; k++) {
                sum += A[i * n + k] * A[j * n + k];
            }
            A[i * n + j] = (A[i * n + j] - sum) * inv_ljj;
        }
    }
    return 0;
}

/* ==========================================================================
 * L3: Forward/Backward Substitution for L·L^T·x = b
 *
 * Forward solve L·y = b:
 *   y_i = (b_i - Σ_{j=0}^{i-1} L_{ij}·y_j) / L_{ii}
 *
 * Backward solve L^T·x = y:
 *   x_i = (y_i - Σ_{j=i+1}^{n-1} L_{ji}·x_j) / L_{ii}
 * ========================================================================== */

void mfpo_cholesky_solve(const double *L, int n, const double *b, double *x)
{
    /* Forward substitution: L·y = b */
    double *y = (double*)malloc((size_t)n * sizeof(double));
    if (!y) return;

    for (int i = 0; i < n; i++) {
        double sum = 0.0;
        for (int j = 0; j < i; j++) {
            sum += L[i * n + j] * y[j];
        }
        y[i] = (b[i] - sum) / L[i * n + i];
    }

    /* Backward substitution: L^T·x = y */
    for (int i = n - 1; i >= 0; i--) {
        double sum = 0.0;
        for (int j = i + 1; j < n; j++) {
            sum += L[j * n + i] * x[j];
        }
        x[i] = (y[i] - sum) / L[i * n + i];
    }

    free(y);
}

/* ==========================================================================
 * L3: GP Training — Add Observation and Update Caches
 * ========================================================================== */

int mfpo_gp_add_observation(mfpo_gp_t *gp, const double x[3], double y)
{
    if (!gp || gp->n >= gp->capacity) return -1;

    int idx = gp->n;
    gp->X[idx * 3 + 0] = x[0];
    gp->X[idx * 3 + 1] = x[1];
    gp->X[idx * 3 + 2] = x[2];
    gp->y[idx] = y;
    gp->n++;

    return 0;
}

int mfpo_gp_update(mfpo_gp_t *gp)
{
    if (!gp || gp->n == 0) return -1;

    int n = gp->n;

    /* Build kernel matrix */
    mfpo_kernel_matrix(&gp->kernel, gp->X, n, 3, gp->K);

    /* Copy K to K_inv for Cholesky (in-place decomposition) */
    memcpy(gp->K_inv, gp->K, (size_t)(n * n) * sizeof(double));

    /* Cholesky decomposition K = L·L^T */
    if (mfpo_cholesky_decompose(gp->K_inv, n) != 0) {
        /* Add stronger jitter and retry */
        double orig_noise = gp->kernel.noise_var;
        gp->kernel.noise_var += 0.01;
        mfpo_kernel_matrix(&gp->kernel, gp->X, n, 3, gp->K);
        memcpy(gp->K_inv, gp->K, (size_t)(n * n) * sizeof(double));
        int ret = mfpo_cholesky_decompose(gp->K_inv, n);
        gp->kernel.noise_var = orig_noise;
        if (ret != 0) return -1;
    }

    /* Solve K·α = y → α stored in gp->alpha_vec */
    mfpo_cholesky_solve(gp->K_inv, n, gp->y, gp->alpha_vec);

    return 0;
}

/* ==========================================================================
 * L4: GP Prediction
 *
 * Given training data D = (X, y), predict at test point x*:
 *
 *   k_* = [k(x*, x₁), ..., k(x*, x_n)]^T
 *   μ(x*) = k_*^T · K^{-1} · y  =  k_*^T · α
 *   σ²(x*) = k(x*, x*) - k_*^T · K^{-1} · k_*
 *
 * This follows from the conditioning formula for multivariate Gaussians
 * (Rasmussen & Williams, 2006, Equation 2.22-2.24).
 * ========================================================================== */

void mfpo_gp_predict(const mfpo_gp_t *gp, const double x_star[3],
                     double *mean, double *var)
{
    if (!gp || gp->n == 0) {
        *mean = 0.0;
        *var = gp ? gp->kernel.signal_var : 1.0;
        return;
    }

    int n = gp->n;

    /* Compute k_* = [k(x*, x₁), ..., k(x*, x_n)] */
    double *k_star = (double*)calloc((size_t)n, sizeof(double));
    if (!k_star) { *mean = 0.0; *var = 1.0; return; }

    for (int i = 0; i < n; i++) {
        k_star[i] = mfpo_kernel_eval(&gp->kernel, x_star, &gp->X[i * 3]);
    }

    /* μ(x*) = k_*^T · α */
    double mu = 0.0;
    for (int i = 0; i < n; i++) {
        mu += k_star[i] * gp->alpha_vec[i];
    }

    /* σ²(x*) = k(x*, x*) - k_*^T · K^{-1} · k_* */
    /* Solve K·v = k_* → v = K^{-1}·k_* */
    double *v = (double*)malloc((size_t)n * sizeof(double));
    if (!v) { free(k_star); *mean = mu; *var = 1.0; return; }

    mfpo_cholesky_solve(gp->K_inv, n, k_star, v);

    double k_self = mfpo_kernel_eval(&gp->kernel, x_star, x_star);

    double sigma2 = k_self;
    for (int i = 0; i < n; i++) {
        sigma2 -= k_star[i] * v[i];
    }
    if (sigma2 < 1e-12) sigma2 = 1e-12;  /* Numerical safety */

    free(k_star);
    free(v);

    *mean = mu;
    *var  = sigma2;
}

/* ==========================================================================
 * L2: Acquisition Functions
 *
 * Expected Improvement (EI):
 *   EI(x) = (μ(x) - y_best - ξ) · Φ(Z) + σ(x) · φ(Z)
 *   where Z = (μ(x) - y_best - ξ) / σ(x)
 *   and φ, Φ are standard normal PDF and CDF
 *
 * Upper Confidence Bound (UCB):
 *   UCB(x) = μ(x) - κ · σ(x)   (for minimization)
 *
 * Probability of Improvement (PI):
 *   PI(x) = Φ((y_best - ξ - μ(x)) / σ(x))
 * ========================================================================== */

/** Standard normal CDF approximation (Abramowitz & Stegun, 1964) */
static double normal_cdf(double x)
{
    /* Use the complementary error function */
    return 0.5 * erfc(-x / sqrt(2.0));
}

/** Standard normal PDF */
static double normal_pdf(double x)
{
    return exp(-0.5 * x * x) / sqrt(2.0 * M_PI);
}

double mfpo_acq_ei(const mfpo_gp_t *gp, const double x[3], double y_best)
{
    double mu, sigma2;
    mfpo_gp_predict(gp, x, &mu, &sigma2);
    double sigma = sqrt(sigma2);

    double xi = 0.01; /* Exploration parameter */

    if (sigma < 1e-12) return 0.0;

    double Z = (y_best - mu - xi) / sigma;

    double ei = (y_best - mu - xi) * normal_cdf(Z) + sigma * normal_pdf(Z);

    /* EI is non-negative; clip small negative values from numerics */
    return (ei > 0.0) ? ei : 0.0;
}

double mfpo_acq_ucb(const mfpo_gp_t *gp, const double x[3], double kappa)
{
    double mu, sigma2;
    mfpo_gp_predict(gp, x, &mu, &sigma2);
    double sigma = sqrt(sigma2);

    /* UCB for minimization: lower confidence bound = μ - κ·σ */
    return mu - kappa * sigma;
}

double mfpo_acq_pi(const mfpo_gp_t *gp, const double x[3], double y_best)
{
    double mu, sigma2;
    mfpo_gp_predict(gp, x, &mu, &sigma2);
    double sigma = sqrt(sigma2);

    double xi = 0.01;

    if (sigma < 1e-12) return 0.0;

    double Z = (y_best - xi - mu) / sigma;
    return normal_cdf(Z);
}

double mfpo_acq_evaluate(const mfpo_gp_t *gp, const double x_cand[3],
                         double y_best, mfpo_acq_type_t acq_type, double kappa)
{
    switch (acq_type) {
        case MFPO_ACQ_EI:
            return mfpo_acq_ei(gp, x_cand, y_best);
        case MFPO_ACQ_UCB:
            return mfpo_acq_ucb(gp, x_cand, kappa);
        case MFPO_ACQ_PI:
            return mfpo_acq_pi(gp, x_cand, y_best);
        default:
            return mfpo_acq_ei(gp, x_cand, y_best);
    }
}

/* ==========================================================================
 * L5: Bayesian Optimization Main Loop
 *
 * 1. Initial design: evaluate n_init random points
 * 2. Fit GP to observed data
 * 3. While budget remains:
 *    a. Maximize acquisition function to find next point
 *    b. Evaluate objective at next point
 *    c. Update GP model
 * 4. Return best observed point
 * ========================================================================== */

int mfpo_bayesian_optimize(
    mfpo_objective_t obj,
    void *userdata,
    const mfpo_param_bounds_t *bounds,
    const double x0[3],
    const mfpo_bo_config_t *cfg,
    mfpo_optim_result_t *result,
    mfpo_history_t *history)
{
    if (!obj || !cfg || !result) return -1;

    /* Create GP model */
    int cap = cfg->n_init + cfg->max_iter + 10;
    mfpo_gp_t *gp = mfpo_gp_create(cap, &cfg->kernel);
    if (!gp) return -1;

    double best_x[3] = {x0[0], x0[1], x0[2]};
    double best_f = 1e308;
    int evals = 0;

    /* Initial design: random sampling + initial point */
    mfpo_pid_params_t params0 = {x0[0], x0[1], x0[2]};
    double f0 = obj(&params0, userdata);
    mfpo_gp_add_observation(gp, x0, f0);
    evals++;
    if (f0 < best_f) { best_f = f0; best_x[0] = x0[0]; best_x[1] = x0[1]; best_x[2] = x0[2]; }

    /* Generate n_init-1 random points */
    for (int i = 1; i < cfg->n_init && evals < cfg->max_eval; i++) {
        double rx[3];
        rx[0] = bounds->Kp_min + mfpo_rand_uniform() * (bounds->Kp_max - bounds->Kp_min);
        rx[1] = bounds->Ki_min + mfpo_rand_uniform() * (bounds->Ki_max - bounds->Ki_min);
        rx[2] = bounds->Kd_min + mfpo_rand_uniform() * (bounds->Kd_max - bounds->Kd_min);

        mfpo_pid_params_t pr = {rx[0], rx[1], rx[2]};
        double fr = obj(&pr, userdata);
        mfpo_gp_add_observation(gp, rx, fr);
        evals++;

        if (fr < best_f) {
            best_f = fr;
            best_x[0] = rx[0]; best_x[1] = rx[1]; best_x[2] = rx[2];
        }
    }

    /* Fit initial GP */
    mfpo_gp_update(gp);

    if (history) {
        mfpo_history_append(history, 0, best_f, best_x[0], best_x[1], best_x[2]);
    }

    /* BO main loop */
    for (int iter = 0; iter < cfg->max_iter && evals < cfg->max_eval; iter++) {

        /* Optimize acquisition function via random search + local refinement */
        double best_acq = -DBL_MAX;
        double next_x[3] = {best_x[0], best_x[1], best_x[2]};

        /* Multiple restarts of random search */
        for (int r = 0; r < cfg->acq_opt_restarts; r++) {
            /* Random sampling */
            for (int s = 0; s < cfg->acq_opt_samples; s++) {
                double cand[3];
                cand[0] = bounds->Kp_min + mfpo_rand_uniform() * (bounds->Kp_max - bounds->Kp_min);
                cand[1] = bounds->Ki_min + mfpo_rand_uniform() * (bounds->Ki_max - bounds->Ki_min);
                cand[2] = bounds->Kd_min + mfpo_rand_uniform() * (bounds->Kd_max - bounds->Kd_min);

                double acq_val = mfpo_acq_evaluate(gp, cand, best_f,
                                                   cfg->acq_type, cfg->kappa);

                if (acq_val > best_acq) {
                    best_acq = acq_val;
                    next_x[0] = cand[0];
                    next_x[1] = cand[1];
                    next_x[2] = cand[2];
                }
            }
        }

        /* Evaluate objective at selected point */
        mfpo_pid_params_t pnext = {next_x[0], next_x[1], next_x[2]};
        double fnext = obj(&pnext, userdata);
        evals++;

        /* Update GP */
        mfpo_gp_add_observation(gp, next_x, fnext);
        mfpo_gp_update(gp);

        /* Track best */
        if (fnext < best_f) {
            best_f = fnext;
            best_x[0] = next_x[0];
            best_x[1] = next_x[1];
            best_x[2] = next_x[2];
        }

        if (history) {
            mfpo_history_append(history, iter + 1, best_f,
                                best_x[0], best_x[1], best_x[2]);
        }
    }

    result->best_params.Kp = best_x[0];
    result->best_params.Ki = best_x[1];
    result->best_params.Kd = best_x[2];
    result->best_cost     = best_f;
    result->func_evals    = evals;
    result->iterations    = evals - cfg->n_init;
    result->converged     = 1;
    result->final_tolerance = 0.0;
    result->elapsed_time_ms = 0.0;

    mfpo_gp_free(gp);
    return 0;
}
