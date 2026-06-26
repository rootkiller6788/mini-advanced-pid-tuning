/**
 * @file ift_core.h
 * @brief Iterative Feedback Tuning (IFT) — Core Data Structures and API
 *
 * Module: mini-iterative-feedback-tuning
 * Knowledge Coverage: L1 Definitions, L2 Core Concepts, L4 Engineering Laws
 *
 * Iterative Feedback Tuning (IFT) is a data-driven controller optimization
 * method introduced by Hjalmarsson, Gevers, Gunnarsson, and Lequin (1998).
 * IFT estimates the gradient of a control performance cost function directly
 * from closed-loop experiments, requiring no plant model.
 *
 * Core Principle:
 *   J(rho) = 1/(2N) * sum_{t=1}^{N} [ y_t(rho)^2 + lambda * u_t(rho)^2 ]
 *
 *   where:
 *     rho = controller parameter vector
 *     y_t = closed-loop output at time t
 *     u_t = control signal at time t
 *     lambda = control effort penalty
 *     N = number of samples per experiment
 *
 * The gradient is estimated from two closed-loop experiments:
 *   1. Normal experiment: reference r(t) → collect y^(1)(t), u^(1)(t)
 *   2. Gradient experiment: special reference → collect y^(2)(t), u^(2)(t)
 *
 * Then:
 *   est_grad J(rho) = (1/N) * sum[ y^(1)(t) * y^(2)(t) + lambda * u^(1)(t) * u^(2)(t) ]
 *
 * Reference:
 *   Hjalmarsson et al., "Iterative feedback tuning: theory and applications,"
 *   IEEE Control Systems Magazine, vol. 18, no. 4, pp. 26-41, 1998.
 *
 * Curriculum:
 *   MIT 6.302 Feedback Systems · Stanford ENGR205 · RWTH Aachen ICS
 */

#ifndef IFT_CORE_H
#define IFT_CORE_H

#include <stdint.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L1: Fundamental Constants for IFT
 * ------------------------------------------------------------------------- */

/** Maximum number of controller parameters to tune simultaneously */
#define IFT_MAX_PARAMETERS      16

/** Maximum experiment length in samples */
#define IFT_MAX_SAMPLES         65536

/** Maximum number of IFT iterations */
#define IFT_MAX_ITERATIONS      500

/** Default control penalty weight */
#define IFT_DEFAULT_LAMBDA      0.01

/** Small constant for numerical stability */
#define IFT_EPSILON             1e-12

/** Default step-size scaling factor */
#define IFT_DEFAULT_GAMMA       0.5

/* ---------------------------------------------------------------------------
 * L1: Core Enumeration Types
 * ------------------------------------------------------------------------- */

/** IFT algorithm variant (Hjalmarsson et al., 1998) */
typedef enum {
    IFT_VARIANT_BASIC = 0,       /**< Standard 3-experiment IFT */
    IFT_VARIANT_EXTENDED = 1,    /**< Extended with filtering */
    IFT_VARIANT_NORMALIZED = 2,  /**< Normalized gradient descent */
    IFT_VARIANT_LEVENBERG = 3,   /**< Levenberg-Marquardt modified */
    IFT_VARIANT_GAUSS_NEWTON = 4 /**< Gauss-Newton approximation */
} ift_variant_t;

/** Cost function type selector */
typedef enum {
    IFT_COST_ISE = 0,            /**< Integral Squared Error */
    IFT_COST_ITAE = 1,           /**< Integral Time-weighted Abs Error */
    IFT_COST_ITSE = 2,           /**< Integral Time-weighted Squared Error */
    IFT_COST_GMV = 3,            /**< Generalized Minimum Variance */
    IFT_COST_H2 = 4,             /**< H2-norm tracking */
    IFT_COST_CUSTOM = 5          /**< User-defined cost */
} ift_cost_type_t;

/** Step-size rule for parameter update */
typedef enum {
    IFT_STEPSIZE_CONSTANT = 0,   /**< Fixed step-size gamma */
    IFT_STEPSIZE_ARMIJO = 1,     /**< Armijo line search rule */
    IFT_STEPSIZE_BARZILAI = 2,   /**< Barzilai-Borwein method */
    IFT_STEPSIZE_BOLD_DRIVER = 3,/**< Bold driver heuristic */
    IFT_STEPSIZE_ROBBINS_MONRO = 4,/**< Robbins-Monro stochastic approx */
    IFT_STEPSIZE_ADA_GRAD = 5    /**< Adaptive gradient descent */
} ift_stepsize_rule_t;

/** Convergence criterion type */
typedef enum {
    IFT_CONVERGE_GRADIENT = 0,   /**< Gradient norm below threshold */
    IFT_CONVERGE_PARAMETER = 1,  /**< Parameter change below threshold */
    IFT_CONVERGE_COST = 2,       /**< Cost improvement below threshold */
    IFT_CONVERGE_MAX_ITER = 3,   /**< Maximum iterations reached */
    IFT_CONVERGE_STAGNATION = 4  /**< No improvement for N iterations */
} ift_converge_reason_t;

/** IFT execution status */
typedef enum {
    IFT_STATUS_IDLE = 0,
    IFT_STATUS_RUNNING = 1,
    IFT_STATUS_CONVERGED = 2,
    IFT_STATUS_ERROR = -1,
    IFT_STATUS_NUMERICAL_ISSUE = -2,
    IFT_STATUS_INVALID_CONFIG = -3
} ift_status_t;

/* ---------------------------------------------------------------------------
 * L1: Core Data Structures
 * ------------------------------------------------------------------------- */

/**
 * IFT Controller Parameter Vector
 *
 * For a PID controller: rho = [Kp, Ki, Kd]
 * For a general controller: rho = [p1, p2, ..., pn]
 */
typedef struct {
    double values[IFT_MAX_PARAMETERS];
    uint8_t num_params;
} ift_param_vector_t;

/**
 * IFT Gradient Vector
 *
 * grad_J[j] = dJ/d(rho_j) estimated from experiments
 */
typedef struct {
    double values[IFT_MAX_PARAMETERS];
    double norm;                  /**< Euclidean norm of gradient */
    uint8_t num_params;
} ift_gradient_t;

/**
 * IFT Cost Function Value and History
 */
typedef struct {
    double cost;                  /**< Current cost J(rho) */
    double cost_prev;             /**< Previous cost J(rho_{k-1}) */
    double cost_initial;          /**< Initial cost J(rho_0) */
    double cost_improvement;      /**< Relative improvement */
    double output_power;          /**< Mean squared output */
    double input_power;           /**< Mean squared input */
    double lambda;                /**< Control penalty weight */
    ift_cost_type_t type;         /**< Cost function type */
} ift_cost_t;

/**
 * IFT Convergence Monitor
 */
typedef struct {
    ift_converge_reason_t reason;
    double grad_norm;             /**< Current gradient norm */
    double grad_norm_initial;     /**< Initial gradient norm */
    double param_change;          /**< Norm of parameter change */
    double cost_change;           /**< Absolute cost change */
    double grad_tolerance;        /**< Threshold for gradient norm */
    double param_tolerance;       /**< Threshold for parameter change */
    double cost_tolerance;        /**< Threshold for cost improvement */
    uint32_t iteration;           /**< Current iteration counter */
    uint32_t max_iterations;      /**< Maximum allowed iterations */
    uint32_t stagnation_counter;  /**< Iterations without improvement */
    uint32_t stagnation_limit;    /**< Max stagnation iterations */
} ift_convergence_t;

/* ---------------------------------------------------------------------------
 * L1: IFT Configuration Structure
 * ------------------------------------------------------------------------- */

/**
 * Complete IFT configuration bundling all settings.
 */
typedef struct {
    /* Algorithm selection */
    ift_variant_t variant;
    ift_cost_type_t cost_type;
    ift_stepsize_rule_t stepsize_rule;

    /* Experiment parameters */
    uint32_t num_samples;         /**< Samples per experiment */
    double sample_time;           /**< Sampling time in seconds */
    double experiment_length;     /**< Total experiment duration in seconds */

    /* Tuning parameters */
    ift_param_vector_t initial_params;
    double gamma;                 /**< Step-size coefficient */
    double lambda;                /**< Control effort penalty */
    double hessian_regularization;/**< Regularization for Hessian inverse */

    /* Convergence settings */
    ift_convergence_t convergence;

    /* Signal bounds */
    double input_min;             /**< Actuator saturation lower bound */
    double input_max;             /**< Actuator saturation upper bound */
    double param_min[IFT_MAX_PARAMETERS];
    double param_max[IFT_MAX_PARAMETERS];

    /* Frequency-domain options */
    int use_frequency_filtering;  /**< Apply frequency-domain filtering */
    double low_pass_freq_hz;      /**< Low-pass filter cutoff */
    double high_pass_freq_hz;     /**< High-pass filter cutoff */
} ift_config_t;

/* ---------------------------------------------------------------------------
 * L2: IFT Runtime State
 * ------------------------------------------------------------------------- */

/**
 * IFT execution state — holds all data for the current tuning session.
 */
typedef struct {
    ift_config_t config;          /**< Configuration */
    ift_status_t status;          /**< Current execution status */

    /* Current parameter estimate */
    ift_param_vector_t params;    /**< Current rho_k */
    ift_param_vector_t params_prev; /**< Previous rho_{k-1} */

    /* Current gradient and cost */
    ift_gradient_t gradient;      /**< Current gradient estimate */
    ift_cost_t cost;              /**< Current cost evaluation */

    /* Experiment data buffers (stored for the current iteration) */
    double *normal_output;        /**< y^(1)(t) from normal experiment */
    double *normal_input;         /**< u^(1)(t) from normal experiment */
    double *gradient_output;      /**< y^(2)(t) from gradient experiment */
    double *gradient_input;       /**< u^(2)(t) from gradient experiment */

    /* Reference trajectory (system input) */
    double *reference;            /**< Reference signal r(t) */

    /* Pre-allocated workspace */
    double *workspace1;           /**< Filtered y^(1) */
    double *workspace2;           /**< Filtered u^(1) */

    /* Iteration tracking */
    uint32_t iteration;
    double step_size_current;     /**< Effective step-size for this iteration */

    /* Hessian approximation (for Newton-type methods) */
    double hessian[IFT_MAX_PARAMETERS * IFT_MAX_PARAMETERS];
    double hessian_inv[IFT_MAX_PARAMETERS * IFT_MAX_PARAMETERS];
    int use_hessian;
} ift_state_t;

/* ---------------------------------------------------------------------------
 * L2: IFT Result Structure
 * ------------------------------------------------------------------------- */

/**
 * Final results of IFT tuning session.
 */
typedef struct {
    ift_param_vector_t final_params;    /**< Optimized controller parameters */
    ift_param_vector_t initial_params;  /**< Starting parameters */
    ift_cost_t final_cost;              /**< Final cost value */
    ift_cost_t initial_cost;            /**< Initial cost value */
    ift_converge_reason_t terminate_reason;
    uint32_t total_iterations;
    uint32_t total_experiments;         /**< Total number of experiments */
    double total_experiment_time;       /**< Total experiment duration */
    double cost_improvement_pct;        /**< Percentage cost improvement */
    double gradient_norm_final;         /**< Final gradient norm */
    double *cost_history;               /**< J(rho_k) for k=0..iterations */
    uint32_t history_length;
} ift_result_t;

/* ---------------------------------------------------------------------------
 * L2: Core IFT API
 * ------------------------------------------------------------------------- */

/**
 * ift_config_init_default: Initialize IFT configuration with sensible defaults.
 *
 * Default settings:
 *   - Variant: IFT_VARIANT_BASIC
 *   - Cost: IFT_COST_ISE (tracking error squared)
 *   - Step-size: IFT_STEPSIZE_CONSTANT with gamma=0.5
 *   - Lambda: 1e-4 (small control penalty)
 *   - Samples: 1024
 *   - Gradient tolerance: 1e-4
 *   - Max iterations: 200
 */
void ift_config_init_default(ift_config_t *config);

/**
 * ift_state_allocate: Allocate all internal buffers for IFT state.
 *
 * @param state    Pointer to state structure (config must be set)
 * @return         0 on success, -1 on allocation failure
 */
int ift_state_allocate(ift_state_t *state);

/**
 * ift_state_free: Release all allocated buffers in IFT state.
 */
void ift_state_free(ift_state_t *state);

/**
 * ift_state_reset: Reset state to initial conditions for a new run.
 * Preserves configuration and allocated buffers.
 */
void ift_state_reset(ift_state_t *state);

/**
 * ift_run: Execute one complete iteration of IFT.
 *
 * Performs:
 *   1. Normal experiment → collect y^(1), u^(1)
 *   2. Gradient experiment(s) → collect y^(2), u^(2)
 *   3. Gradient estimation
 *   4. Parameter update via gradient descent
 *   5. Convergence check
 *
 * @param state    Active IFT state (config + buffers must be initialized)
 * @param plant_output_cb  Callback to get plant output for given input
 * @param user_data        Opaque pointer passed to callbacks
 * @return        0 on success, -1 on error
 *
 * The plant_output_cb simulates/measures the real plant response:
 *   int (*plant_cb)(const double *input, double *output,
 *                    uint32_t n_samples, double Ts, void *user_data);
 */
typedef int (*ift_plant_callback_t)(const double *input, double *output,
                                     uint32_t n_samples, double Ts,
                                     void *user_data);

typedef int (*ift_reference_callback_t)(double *reference,
                                         uint32_t n_samples, double Ts,
                                         void *user_data);

int ift_run_iteration(ift_state_t *state,
                       ift_plant_callback_t plant_output_cb,
                       ift_reference_callback_t reference_cb,
                       void *user_data);

/**
 * ift_run_full: Run complete IFT optimization until convergence.
 *
 * Repeatedly calls ift_run_iteration until convergence criteria met
 * or maximum iterations reached.
 *
 * @param state    Initialized and allocated IFT state
 * @param result   Output: final IFT results
 * @param plant_output_cb  Plant simulation/measurement callback
 * @param reference_cb     Reference signal generator
 * @param user_data        Context passed to callbacks
 * @return        0 on success (converged), 1 on max iter reached,
 *                -1 on error
 */
int ift_run_full(ift_state_t *state,
                  ift_result_t *result,
                  ift_plant_callback_t plant_output_cb,
                  ift_reference_callback_t reference_cb,
                  void *user_data);

/**
 * ift_result_init: Initialize result structure and allocate history buffer.
 */
int ift_result_init(ift_result_t *result, uint32_t max_iterations);

/**
 * ift_result_free: Free result history buffer.
 */
void ift_result_free(ift_result_t *result);

/* ---------------------------------------------------------------------------
 * L1: Cost Function Computation
 * ------------------------------------------------------------------------- */

/**
 * ift_compute_cost_ise: Integral Squared Error cost.
 *
 * J_ISE(rho) = 1/(2N) * sum[ y_t^2 + lambda * u_t^2 ]
 *
 * This is the standard IFT cost function. The gradient is:
 *   dJ/drho = (1/N) * sum[ y_t * dy_t/drho + lambda * u_t * du_t/drho ]
 */
double ift_compute_cost_ise(const double *output, const double *input,
                             uint32_t n_samples, double lambda,
                             double *output_power, double *input_power);

/**
 * ift_compute_cost_itae: Integral Time-weighted Absolute Error cost.
 *
 * J_ITAE(rho) = 1/(2N) * sum[ t * |y_t| + lambda * t * |u_t| ]
 */
double ift_compute_cost_itae(const double *output, const double *input,
                              uint32_t n_samples, double lambda, double Ts,
                              double *output_power, double *input_power);

/**
 * ift_compute_cost_gmv: Generalized Minimum Variance cost.
 *
 * J_GMV(rho) = E[ (P*y_t)^2 + lambda * (Q*u_t)^2 ]
 * where P, Q are user-specified frequency-weighting filters.
 * Without filters, reduces to standard ISE.
 */
double ift_compute_cost_gmv(const double *output, const double *input,
                             uint32_t n_samples, double lambda,
                             const double *p_filter, const double *q_filter,
                             uint32_t filter_len,
                             double *output_power, double *input_power);

#ifdef __cplusplus
}
#endif

#endif /* IFT_CORE_H */
