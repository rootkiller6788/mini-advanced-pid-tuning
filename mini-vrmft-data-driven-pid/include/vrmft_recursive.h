/**
 * =============================================================================
 * mini-vrmft-data-driven-pid -- Recursive VRFT & Adaptive Extensions
 * =============================================================================
 *
 * The standard VRFT is a one-shot (batch) method.  This module extends
 * VRFT to recursive and iterative forms suitable for:
 *
 *   - Online adaptation to slowly varying processes
 *   - Iterative refinement when initial data is insufficient
 *   - Recursive Least Squares (RLS) for streaming data
 *
 * Key methods:
 *   1. Recursive VRFT (R-VRFT): Update PID gains sample-by-sample
 *      using Recursive Least Squares with forgetting factor.
 *   2. Iterative VRFT (I-VRFT): Repeated batch VRFT with closed-loop
 *      data collected under the current controller.
 *   3. Adaptive VRFT: Combine R-VRFT with a change detector for
 *      time-varying systems.
 *
 * Reference:
 *   Ljung & Soderstrom (1983) "Theory and Practice of Recursive Identification"
 *   Formentin, Karimi, Savaresi (2013) "Optimal input design for direct
 *     data-driven controller tuning", Automatica.
 *   Astrom & Wittenmark (2013) "Adaptive Control", 2nd Edition.
 *
 * =============================================================================
 */

#ifndef VRMFT_RECURSIVE_H
#define VRMFT_RECURSIVE_H

#include "vrmft.h"

#ifdef __cplusplus
extern "C" {
#endif

/* --------------------------------------------------------------------------
 * L1: Recursive Estimation Structures
 * -------------------------------------------------------------------------- */

/**
 * Recursive Least Squares (RLS) state for a p-parameter model.
 *
 * Standard RLS with exponential forgetting:
 *
 *   theta(t) = theta(t-1) + K(t) * (y(t) - phi(t)^T * theta(t-1))
 *   K(t)     = P(t-1) * phi(t) / (lambda + phi(t)^T * P(t-1) * phi(t))
 *   P(t)     = (1/lambda) * (I - K(t) * phi(t)^T) * P(t-1)
 *
 * where lambda in (0,1] is the forgetting factor:
 *   lambda = 1  => no forgetting (infinite memory)
 *   lambda < 1  => exponential forgetting (adapts to changes)
 *
 * P(t) is the covariance matrix of the parameter estimate.
 */
typedef struct {
    double *theta;     /**< Current parameter estimate [p]              */
    double *P;         /**< Covariance matrix [p x p], row-major        */
    double *K;         /**< Kalman gain vector [p] (workspace)          */
    double *work;      /**< Workspace [p x p] for P update              */
    int     p;         /**< Number of parameters                        */
    double  lambda;    /**< Forgetting factor (0 < lambda <= 1)         */
    int     initialized; /**< 1 after first update                      */
} VRMFTRLSState;

/**
 * Recursive VRFT configuration.
 *
 * Extends the batch VRFT configuration with RLS-specific parameters.
 */
typedef struct {
    VRMFTConfig  batch_config; /**< Base VRFT configuration                */
    double       lambda;       /**< RLS forgetting factor (0.95..0.999)   */
    double       delta;        /**< Initial P scaling: P(0) = delta * I    */
    int          warmup;       /**< Number of warmup samples before update */
    double       change_threshold; /**< Detection threshold for adaptation */
} VRMFTRecursiveConfig;

/**
 * Recursive VRFT tracker state.
 *
 * Maintains the RLS state and the pre-filter state for online
 * regression vector computation.
 */
typedef struct {
    VRMFTRLSState    rls;          /**< RLS estimator state              */
    VRMFTRecursiveConfig cfg;      /**< Configuration                    */
    VRMFTPIDParams   current_pid;  /**< Current PID estimate             */
    double           eL_bar_prev;  /**< Previous filtered virtual error  */
    double           integral_el;  /**< Accumulated integral of eL_bar   */
    size_t           t;            /**< Sample counter                    */
} VRMFTRecursiveTracker;

/* --------------------------------------------------------------------------
 * L5: Recursive VRFT Algorithms
 * -------------------------------------------------------------------------- */

/*
 * Initialize Recursive Least Squares state.
 *
 * Sets theta(0) = 0, P(0) = delta * I, K = 0.
 *
 * @param p      Number of parameters
 * @param lambda Forgetting factor (0 < lambda <= 1)
 * @param delta  Initial covariance scaling (large => high uncertainty)
 * @param state  [out] Initialized RLS state
 *
 * Complexity: O(p^2)
 */
int vrmft_rls_init(int p, double lambda, double delta, VRMFTRLSState *state);

/*
 * Single-step RLS update.
 *
 * Given a new regressor phi(t) and target y(t), updates the parameter
 * estimate theta(t) and covariance P(t).
 *
 * @param state   RLS state (updated in-place)
 * @param phi     Current regressor vector [p]
 * @param y       Current target value
 * @return 0 on success, -1 if not initialized.
 *
 * Complexity: O(p^2)
 */
int vrmft_rls_update(VRMFTRLSState *state, const double *phi, double y);

/*
 * Initialize the recursive VRFT tracker.
 *
 * Sets up the RLS estimator with the VRFT parameterization (2 or 3 params)
 * and initializes the pre-filter state.
 *
 * Complexity: O(p^2)
 */
int vrmft_recursive_init(const VRMFTRecursiveConfig *cfg,
                         VRMFTRecursiveTracker *tracker);

/*
 * Process one new sample through the recursive VRFT tracker.
 *
 * For each new I/O pair {u(t), y(t)}:
 *   1. Update the pre-filter state
 *   2. Compute filtered virtual error eL_bar(t)
 *   3. Build regression vector phi(t) = [eL_bar, integral, derivative]
 *   4. RLS update: theta(t) = update(phi(t), u(t))
 *   5. Extract current PID gains
 *
 * @param tracker  Tracker state (updated in-place)
 * @param u        Current control input sample
 * @param y        Current process output sample
 * @return 0 on success, 1 if change detected, -1 on error.
 *
 * Complexity: O(p^2) per sample
 */
int vrmft_recursive_update(VRMFTRecursiveTracker *tracker,
                           double u, double y);

/*
 * Get the current PID parameter estimate from the tracker.
 *
 * @param tracker  Tracker state
 * @param pid      [out] Current PID estimate
 */
void vrmft_recursive_get_pid(const VRMFTRecursiveTracker *tracker,
                             VRMFTPIDParams *pid);

/*
 * Run recursive VRFT on an entire dataset.
 *
 * Processes the dataset sample-by-sample, updating the PID estimate
 * at each step.  Useful for visualizing the convergence of the
 * parameter estimates over time.
 *
 * @param data    I/O dataset
 * @param cfg     Recursive configuration
 * @param theta_history [out] Parameter trajectory [N x p], row-major (may be NULL)
 * @param final_pid[out] Final PID estimate
 * @return 0 on success.
 *
 * Complexity: O(N * p^2)
 */
int vrmft_recursive_batch(const VRMFTDataset *data,
                          const VRMFTRecursiveConfig *cfg,
                          double *theta_history,
                          VRMFTPIDParams *final_pid);

/* --------------------------------------------------------------------------
 * L5: Iterative VRFT (Batch-to-Batch Refinement)
 * -------------------------------------------------------------------------- */

/**
 * Iterative VRFT result.
 */
typedef struct {
    VRMFTPIDParams pid;          /**< Final PID parameters              */
    double        *J_history;    /**< Cost at each iteration [max_iter]  */
    int            iterations;   /**< Actual iterations performed        */
    int            converged;    /**< 1 if cost stopped decreasing       */
} VRMFTIterativeResult;

/*
 * Run iterative VRFT with closed-loop experiments.
 *
 * Algorithm:
 *   1. Initial experiment with some controller C_0 (or open-loop)
 *   2. VRFT on dataset 0 -> C_1
 *   3. Collect new dataset with C_1 in closed loop
 *   4. VRFT on dataset 1 -> C_2
 *   5. Repeat until convergence or max_iter
 *
 * This addresses the bias issue of standard VRFT on closed-loop data
 * by iterating: each iteration's controller should be closer to optimal,
 * making the identification problem better conditioned.
 *
 * @param K, tau, L  Plant parameters (for simulation-based iteration)
 * @param config     Base VRFT configuration
 * @param max_iter   Maximum iterations (3..10 recommended)
 * @param tol        Convergence tolerance on relative cost change
 * @param result     [out] Iterative VRFT result
 * @return 0 on success.
 *
 * Complexity: O(max_iter * N * p^2)
 */
int vrmft_iterative_tune(double K, double tau, double L,
                         const VRMFTConfig *config,
                         int max_iter, double tol,
                         VRMFTIterativeResult *result);

/*
 * Detect a significant change in the process using a CUSUM test.
 *
 * Monitors the RLS prediction error for sustained changes:
 *   g+(t) = max(0, g+(t-1) + e(t) - beta)
 *   g-(t) = max(0, g-(t-1) - e(t) - beta)
 *
 * A change is detected when g+ or g- exceeds the threshold h.
 *
 * @param error       Current prediction error
 * @param beta        Drift parameter (sensitivity)
 * @param h           Detection threshold
 * @param g_plus      [in/out] Positive CUSUM accumulator
 * @param g_minus     [in/out] Negative CUSUM accumulator
 * @return 1 if change detected, 0 otherwise.
 */
int vrmft_detect_change(double error, double beta, double h,
                        double *g_plus, double *g_minus);

/*
 * Free RLS state internal storage.
 */
void vrmft_rls_free(VRMFTRLSState *state);

/*
 * Free recursive tracker internal storage.
 */
void vrmft_recursive_free(VRMFTRecursiveTracker *tracker);

/*
 * Free iterative result internal storage.
 */
void vrmft_iterative_free(VRMFTIterativeResult *result);

#ifdef __cplusplus
}
#endif

#endif /* VRMFT_RECURSIVE_H */