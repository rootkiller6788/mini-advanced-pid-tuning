/**
 * @file mfpo_bayesian.h
 * @brief Bayesian Optimization for PID Tuning using Gaussian Processes
 *
 * Bayesian Optimization (BO) is a sample-efficient global optimization method
 * that builds a probabilistic surrogate model (Gaussian Process) of the
 * objective function and uses an acquisition function to decide where to
 * sample next. Particularly useful when each function evaluation is expensive
 * (e.g., physical experiments, high-fidelity simulations).
 *
 * @section theory Theory
 * - GP prior: f(x) ~ GP(μ(x), k(x,x'))
 * - GP posterior given observations (X, y):
 *     μ(x*) = k(x*,X) K^{-1} y
 *     σ²(x*) = k(x*,x*) - k(x*,X) K^{-1} k(X,x*)
 * - Acquisition functions: Expected Improvement (EI), UCB, Probability of Improvement (PI)
 * - Kernel: Squared Exponential (RBF), Matern 3/2, Matern 5/2
 *
 * @section refs References
 * - Rasmussen & Williams, "Gaussian Processes for Machine Learning", MIT Press, 2006
 * - Shahriari et al., "Taking the Human Out of the Loop: A Review of Bayesian
 *   Optimization", Proc. IEEE, 2016
 * - Snoek et al., "Practical Bayesian Optimization of Machine Learning
 *   Algorithms", NeurIPS, 2012
 *
 * @section course Course Alignment
 * - Stanford EE392: Bayesian methods for industrial AI
 * - MIT 2.171: Probabilistic approaches to control
 * - CMU 18-771: Gaussian processes for system identification
 */

#ifndef MFPO_BAYESIAN_H
#define MFPO_BAYESIAN_H

#include "mfpo_types.h"

/* ==========================================================================
 * L3: Gaussian Process Kernel Types
 * ========================================================================== */

typedef enum {
    MFPO_KERNEL_RBF = 0,        /**< Squared exponential: exp(-r²/(2ℓ²)) */
    MFPO_KERNEL_MATERN32,       /**< Matern ν=3/2 */
    MFPO_KERNEL_MATERN52,       /**< Matern ν=5/2 */
    MFPO_KERNEL_RATIONAL_QUADRATIC /**< Rational quadratic kernel */
} mfpo_kernel_type_t;

typedef struct {
    mfpo_kernel_type_t type;
    double length_scale;   /**< Kernel length scale ℓ */
    double signal_var;     /**< Signal variance σ_f² */
    double noise_var;      /**< Observation noise variance σ_n² */
    double alpha_rq;       /**< Rational quadratic shape parameter (only for RQ kernel) */
} mfpo_gp_kernel_t;

/* ==========================================================================
 * L3: Gaussian Process Data Structure
 * ========================================================================== */

typedef struct {
    double *X;       /**< Training inputs (n×d, row-major), d=3 for PID */
    double *y;       /**< Training outputs (n) */
    double *K;       /**< Kernel matrix K(X,X) + σ_n² I (n×n) */
    double *K_inv;   /**< Inverse of K for prediction (n×n) */
    double *alpha_vec; /**< K^{-1} y, cached for prediction (n) */
    int    n;        /**< Number of training points */
    int    capacity; /**< Allocated capacity */
    mfpo_gp_kernel_t kernel; /**< GP kernel */
} mfpo_gp_t;

/** Create/destroy GP model */
mfpo_gp_t* mfpo_gp_create(int capacity, const mfpo_gp_kernel_t *kernel);
void       mfpo_gp_free(mfpo_gp_t *gp);
/** Add observation to GP training set */
int        mfpo_gp_add_observation(mfpo_gp_t *gp, const double x[3], double y);
/** Update cached matrices after adding observations */
int        mfpo_gp_update(mfpo_gp_t *gp);
/** Predict mean and variance at test point x* */
void       mfpo_gp_predict(const mfpo_gp_t *gp, const double x_star[3],
                           double *mean, double *var);

/* ==========================================================================
 * L2: Acquisition Functions
 * ========================================================================== */

typedef enum {
    MFPO_ACQ_EI = 0,          /**< Expected Improvement */
    MFPO_ACQ_UCB,             /**< Upper Confidence Bound */
    MFPO_ACQ_PI,              /**< Probability of Improvement */
    MFPO_ACQ_THOMPSON         /**< Thompson Sampling */
} mfpo_acq_type_t;

/**
 * Evaluate acquisition function at candidate point x.
 * @param gp     Gaussian process model
 * @param x_cand Candidate point [Kp, Ki, Kd]
 * @param y_best Best observed function value so far
 * @param acq_type Acquisition function type
 * @param kappa Exploration-exploitation tradeoff parameter (for UCB)
 * @return Acquisition function value (to be maximized)
 */
double mfpo_acq_evaluate(const mfpo_gp_t *gp, const double x_cand[3],
                         double y_best, mfpo_acq_type_t acq_type, double kappa);

/** Expected Improvement at point x */
double mfpo_acq_ei(const mfpo_gp_t *gp, const double x[3], double y_best);

/** Upper Confidence Bound at point x */
double mfpo_acq_ucb(const mfpo_gp_t *gp, const double x[3], double kappa);

/** Probability of Improvement at point x */
double mfpo_acq_pi(const mfpo_gp_t *gp, const double x[3], double y_best);

/* ==========================================================================
 * L3: Bayesian Optimization Configuration
 * ========================================================================== */

typedef struct {
    mfpo_gp_kernel_t   kernel;        /**< GP kernel configuration */
    mfpo_acq_type_t    acq_type;      /**< Acquisition function type */
    double             kappa;         /**< UCB exploration parameter */
    int                n_init;        /**< Number of initial random samples */
    int                max_iter;      /**< Maximum BO iterations */
    int                max_eval;      /**< Maximum function evaluations */
    int                acq_opt_restarts; /**< Restarts for acquisition optimization */
    int                acq_opt_samples;  /**< Random samples for coarse acq optimization */
    double             tol_x;         /**< Convergence tolerance */
} mfpo_bo_config_t;

void mfpo_bo_config_init(mfpo_bo_config_t *cfg);

/* ==========================================================================
 * L5: Bayesian Optimization API
 * ========================================================================== */

int mfpo_bayesian_optimize(
    mfpo_objective_t obj,
    void *userdata,
    const mfpo_param_bounds_t *bounds,
    const double x0[3],
    const mfpo_bo_config_t *cfg,
    mfpo_optim_result_t *result,
    mfpo_history_t *history
);

/* ==========================================================================
 * L2: Kernel Functions (exposed for testing)
 * ========================================================================== */

/** Compute kernel value k(x1, x2) */
double mfpo_kernel_eval(const mfpo_gp_kernel_t *k,
                        const double x1[3], const double x2[3]);

/** Build kernel matrix K (n×n) */
void mfpo_kernel_matrix(const mfpo_gp_kernel_t *k,
                        const double *X, int n, int d,
                        double *K_out);

/** Cholesky decomposition A = L L^T for n×n matrix */
int  mfpo_cholesky_decompose(double *A, int n);

/** Solve L L^T x = b via forward/backward substitution */
void mfpo_cholesky_solve(const double *L, int n, const double *b, double *x);

#endif /* MFPO_BAYESIAN_H */
