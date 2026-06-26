/**
 * @file mfpo_types.h
 * @brief Model-Free PID Optimization — Core Type Definitions
 *
 * Defines the fundamental data structures and enumerations for model-free
 * optimization of PID controller parameters. Covers the L1 Definitions layer
 * of the nine-level knowledge framework.
 *
 * @section refs References
 * - Astrom & Hagglund, "PID Controllers: Theory, Design, and Tuning" (1995)
 * - Spall, "Introduction to Stochastic Search and Optimization" (2003)
 * - Nelder & Mead, "A Simplex Method for Function Minimization" (1965)
 *
 * @section course_alignment Course Alignment
 * - MIT 6.302: Performance indices, cost function design
 * - Stanford ENGR205: Optimization problem formulation
 * - Berkeley ME233: Model-free vs model-based control
 */

#ifndef MFPO_TYPES_H
#define MFPO_TYPES_H

#include <stddef.h>
#include <stdint.h>

/* ==========================================================================
 * L1: Core Definitions — PID Parameters
 * ========================================================================== */

/** PID controller parameter set */
typedef struct {
    double Kp;   /**< Proportional gain */
    double Ki;   /**< Integral gain */
    double Kd;   /**< Derivative gain */
} mfpo_pid_params_t;

/** PID with additional filter coefficient N (derivative filter) */
typedef struct {
    double Kp;
    double Ki;
    double Kd;
    double N;    /**< Derivative filter coefficient, Td = Kd/Kp, Tf = Td/N */
} mfpo_pidf_params_t;

/** 2-DOF PID parameters (setpoint weighting) */
typedef struct {
    double Kp;
    double Ki;
    double Kd;
    double b;    /**< Setpoint weight on proportional term */
    double c;    /**< Setpoint weight on derivative term */
} mfpo_pid_2dof_params_t;

/* ==========================================================================
 * L1: Performance Indices
 * ========================================================================== */

/**
 * Performance index types for PID optimization.
 * Each index emphasizes different aspects of the closed-loop response.
 */
typedef enum {
    MFPO_ISE = 0,   /**< Integral of Squared Error — penalizes large errors heavily */
    MFPO_IAE,       /**< Integral of Absolute Error — balanced penalty */
    MFPO_ITAE,      /**< Integral of Time-weighted Absolute Error — penalizes late errors */
    MFPO_ITSE,      /**< Integral of Time-weighted Squared Error — penalizes late large errors */
    MFPO_MSD,       /**< Mean Squared Deviation — discrete-time variant */
    MFPO_CUSTOM     /**< User-defined cost function */
} mfpo_perf_index_t;

/** Convert performance index enum to human-readable name */
const char* mfpo_perf_index_name(mfpo_perf_index_t idx);

/* ==========================================================================
 * L1: Optimization Configuration
 * ========================================================================== */

/** Parameter search bounds — each PID parameter is constrained to [min, max] */
typedef struct {
    double Kp_min, Kp_max;
    double Ki_min, Ki_max;
    double Kd_min, Kd_max;
} mfpo_param_bounds_t;

/** Normalization scales for dimensionless optimization */
typedef struct {
    double Kp_scale;   /**< Typical Kp magnitude for normalization */
    double Ki_scale;   /**< Typical Ki magnitude */
    double Kd_scale;   /**< Typical Kd magnitude */
} mfpo_param_scales_t;

/**
 * Optimization result structure.
 * Stores the best-found parameters and associated metadata.
 */
typedef struct {
    mfpo_pid_params_t best_params;   /**< Best PID parameters found */
    double best_cost;                /**< Cost value at best parameters */
    int    iterations;               /**< Number of iterations performed */
    int    func_evals;               /**< Total number of function evaluations */
    double elapsed_time_ms;          /**< Wall-clock time in milliseconds */
    int    converged;                /**< 1 if convergence criterion met, 0 otherwise */
    double final_tolerance;          /**< Final simplex size / step size */
} mfpo_optim_result_t;

/* ==========================================================================
 * L2: Core Concepts — Objective Function
 * ========================================================================== */

/**
 * Objective function type: maps PID parameters → scalar cost.
 *
 * The objective function evaluates closed-loop performance for a given PID
 * parameter set. It encapsulates the plant dynamics, reference signal, and
 * performance index into a single scalar value to be minimized.
 *
 * @param params   PID parameters to evaluate
 * @param userdata Opaque pointer to user-defined data (plant model, reference, etc.)
 * @return Cost value (lower is better)
 */
typedef double (*mfpo_objective_t)(const mfpo_pid_params_t *params, void *userdata);

/**
 * Constrained objective — returns cost and sets constraint_violation flag.
 * Constraint violations may include: overshoot limit, actuator saturation,
 * stability margin requirements.
 */
typedef double (*mfpo_constrained_objective_t)(
    const mfpo_pid_params_t *params,
    void *userdata,
    int *constraint_violation
);

/* ==========================================================================
 * L2: Step Response Metrics (for performance evaluation)
 * ========================================================================== */

typedef struct {
    double rise_time;        /**< 10%→90% rise time */
    double settling_time;    /**< Time to settle within ±2% of setpoint */
    double overshoot_pct;    /**< Percent overshoot */
    double peak_time;        /**< Time to first peak */
    double steady_state_error; /**< Final steady-state error */
    double iae;              /**< Integral of absolute error */
    double ise;              /**< Integral of squared error */
} mfpo_step_metrics_t;

/* ==========================================================================
 * L3: Engineering Structures — Plant Model (for evaluation)
 * ========================================================================== */

/**
 * Simple first-order-plus-deadtime (FOPDT) model.
 * Used internally for evaluating PID performance during optimization.
 */
typedef struct {
    double K;     /**< Static gain */
    double tau;   /**< Time constant */
    double theta; /**< Dead time / transport delay */
} mfpo_fopdt_model_t;

/**
 * Second-order-plus-deadtime (SOPDT) model.
 */
typedef struct {
    double K;      /**< Static gain */
    double tau1;   /**< Primary time constant */
    double tau2;   /**< Secondary time constant */
    double theta;  /**< Dead time */
    double zeta;   /**< Damping ratio (alternative to tau2) */
    int    use_zeta; /**< 1 if zeta is used instead of tau2 */
} mfpo_sopdt_model_t;

/**
 * General discrete-time state-space model for performance evaluation.
 */
typedef struct {
    double *A;     /**< State matrix (n×n, row-major) */
    double *B;     /**< Input matrix (n×m) */
    double *C;     /**< Output matrix (p×n) */
    double *D;     /**< Feedthrough matrix (p×m) */
    int     n;     /**< Number of states */
    int     m;     /**< Number of inputs */
    int     p;     /**< Number of outputs */
    double  Ts;    /**< Sampling period */
} mfpo_ss_model_t;

/* ==========================================================================
 * L2: Simulation Configuration for Cost Evaluation
 * ========================================================================== */

typedef struct {
    double sim_time;        /**< Total simulation time */
    double sim_dt;          /**< Simulation time step */
    double setpoint;        /**< Reference setpoint value */
    double setpoint_change_time; /**< Time when setpoint changes (step test) */
    double load_disturbance;     /**< Load disturbance magnitude */
    double load_disturbance_time;/**< Time when load disturbance occurs */
    mfpo_perf_index_t perf_index; /**< Performance index to compute */
    double actuator_min;    /**< Actuator lower saturation limit */
    double actuator_max;    /**< Actuator upper saturation limit */
    int    anti_windup;     /**< Enable back-calculation anti-windup */
    double tracking_gain;   /**< Anti-windup tracking gain Kb */
} mfpo_sim_config_t;

/* ==========================================================================
 * L3: Optimization History / Logging
 * ========================================================================== */

/** Single entry in optimization history */
typedef struct {
    int    iteration;
    double cost;
    double Kp, Ki, Kd;
} mfpo_history_entry_t;

/** Optimization trace for convergence analysis */
typedef struct {
    mfpo_history_entry_t *entries;
    int    capacity;
    int    length;
} mfpo_history_t;

/** Allocate and initialize optimization history */
mfpo_history_t* mfpo_history_create(int capacity);
/** Append entry to history */
void mfpo_history_append(mfpo_history_t *h, int iter, double cost,
                         double Kp, double Ki, double Kd);
/** Free history */
void mfpo_history_free(mfpo_history_t *h);

#endif /* MFPO_TYPES_H */
