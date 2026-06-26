/**
 * @file mfpo_spsa.h
 * @brief Simultaneous Perturbation Stochastic Approximation (SPSA)
 *
 * SPSA is a gradient-free stochastic optimization algorithm that approximates
 * the gradient using only two function evaluations per iteration, regardless
 * of the problem dimension. This makes it especially efficient for high-
 * dimensional PID tuning (e.g., simultaneous tuning of multiple loops).
 *
 * @section theory Theory
 * - Gradient approximation: ĝ_k = [f(x_k + c_k Δ_k) - f(x_k - c_k Δ_k)] / (2 c_k) Δ_k^{-1}
 * - Gain sequences: a_k = a/(k+A)^α, c_k = c/k^γ
 * - Δ_k is a vector of independent Bernoulli ±1 perturbations
 * - Conditions for convergence (Spall 1992): α > 0, γ > 0, α - 2γ > 0
 *
 * @section refs References
 * - Spall, "Multivariate Stochastic Approximation Using a Simultaneous
 *   Perturbation Gradient Approximation", IEEE Trans. Automatic Control, 1992
 * - Spall, "Introduction to Stochastic Search and Optimization", Wiley, 2003
 * - Astrom & Hagglund, "PID Controllers", 1995, Ch. 8 (automatic tuning)
 *
 * @section course Course Alignment
 * - MIT 6.302: Stochastic optimization methods
 * - Berkeley ME233: Adaptive and learning control
 * - Georgia Tech ECE 6550: Stochastic approximation
 */

#ifndef MFPO_SPSA_H
#define MFPO_SPSA_H

#include "mfpo_types.h"

/* ==========================================================================
 * L3: SPSA Configuration
 * ========================================================================== */

/** Perturbation distribution type */
typedef enum {
    MFPO_SPSA_BERNOULLI = 0,   /**< Symmetric Bernoulli ±1 (standard) */
    MFPO_SPSA_SEGMENTED_UNIFORM, /**< Uniform on [-1,1] (segmented uniform) */
    MFPO_SPSA_GAUSSIAN         /**< Standard Gaussian (requires more averaging) */
} mfpo_spsa_perturb_t;

/** Gradient averaging method for noise reduction */
typedef enum {
    MFPO_SPSA_NO_AVERAGING = 0,    /**< Single gradient approximation per iteration */
    MFPO_SPSA_SIMPLE_AVERAGING,    /**< Average N_g independent gradient estimates */
    MFPO_SPSA_ADAPTIVE_AVERAGING   /**< Increase averaging as convergence progresses */
} mfpo_spsa_averaging_t;

typedef struct {
    /* Gain sequence parameters */
    double a;        /**< Gain scale factor */
    double A;        /**< Stability constant (typical: 10-100) */
    double c;        /**< Perturbation size scale factor */
    double alpha;    /**< Gain decay exponent (typical: 0.602) */
    double gamma;    /**< Perturbation decay exponent (typical: 0.101) */

    /* Convergence and iteration */
    int    max_iter;  /**< Maximum iterations */
    int    max_eval;  /**< Maximum function evaluations */
    double tol_g;     /**< Gradient norm tolerance for convergence */

    /* Perturbation configuration */
    mfpo_spsa_perturb_t perturb_type;   /**< Perturbation distribution */
    mfpo_spsa_averaging_t avg_method;   /**< Gradient averaging method */
    int    n_grad_avg;  /**< Number of gradient estimates to average */

    /* Adaptive features */
    int    adaptive_gain;    /**< Enable adaptive gain tuning */
    double min_gain_ratio;   /**< Minimum gain ratio relative to initial */
    int    constraint_penalty; /**< Use penalty method for bound constraints */
    double penalty_weight;    /**< Penalty weight for constraint violation */
} mfpo_spsa_config_t;

/**
 * Initialize SPSA configuration with recommended defaults.
 * a=0.1, A=100, c=0.01, α=0.602, γ=0.101, max_iter=1000,
 * perturb=Bernoulli, averaging=Simple, n_grad_avg=2.
 */
void mfpo_spsa_config_init(mfpo_spsa_config_t *cfg);

/* ==========================================================================
 * L5: SPSA Algorithm API
 * ========================================================================== */

/**
 * Run SPSA optimization for PID parameters.
 *
 * @param obj     Objective function to minimize
 * @param userdata Opaque pointer for objective function
 * @param bounds  Parameter bounds
 * @param x0      Initial PID parameters [Kp, Ki, Kd]
 * @param cfg     SPSA configuration
 * @param result  Optimization result (output)
 * @param history Optimization trace (can be NULL)
 * @return 0 on success, -1 on failure
 */
int mfpo_spsa_optimize(
    mfpo_objective_t obj,
    void *userdata,
    const mfpo_param_bounds_t *bounds,
    const double x0[3],
    const mfpo_spsa_config_t *cfg,
    mfpo_optim_result_t *result,
    mfpo_history_t *history
);

/* ==========================================================================
 * L2: SPSA Sub-operations (exposed for testing)
 * ========================================================================== */

/** Generate perturbation vector Δ_k (dimension 3, Bernoulli ±1) */
void mfpo_spsa_generate_perturbation(double delta[3], mfpo_spsa_perturb_t type);

/** Compute gain a_k = a / (k + A)^alpha */
double mfpo_spsa_gain_a(double a, double A, double alpha, int k);

/** Compute perturbation size c_k = c / k^gamma */
double mfpo_spsa_gain_c(double c, double gamma, int k);

/** Compute two-sided gradient approximation */
void mfpo_spsa_gradient_approx(
    mfpo_objective_t obj,
    void *userdata,
    const double x[3],
    const double delta[3],
    double c_k,
    double grad[3]
);

/** Average multiple gradient estimates for noise reduction */
void mfpo_spsa_average_gradients(
    mfpo_objective_t obj,
    void *userdata,
    const double x[3],
    double c_k,
    int n_samples,
    double avg_grad[3]
);

/** Compute L2 norm of gradient vector */
double mfpo_spsa_gradient_norm(const double grad[3]);

/** Project point onto bounds */
void mfpo_spsa_project_bounds(double x[3], const mfpo_param_bounds_t *bounds);

/** Compute penalty-augmented cost for bound-constrained SPSA */
double mfpo_spsa_penalty_cost(const double x[3],
                               const mfpo_param_bounds_t *bounds,
                               mfpo_objective_t obj,
                               void *userdata,
                               double weight);

#endif /* MFPO_SPSA_H */
