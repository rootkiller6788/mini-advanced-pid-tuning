/**
 * =============================================================================
 * mini-vrmft-data-driven-pid -- VRFT Validation & Cross-Validation
 * =============================================================================
 *
 * Validation of VRFT-tuned controllers is essential because VRFT
 * identifies a controller from a finite dataset.  Key questions:
 *
 *   1. Does the tuned PID generalize to unseen operating conditions?
 *   2. Is the solution reliable given the noise level?
 *   3. How sensitive is the result to the experiment design?
 *
 * This module provides:
 *   - K-fold cross-validation for VRFT
 *   - Monte Carlo uncertainty quantification
 *   - Performance metrics (ISE, IAE, ITAE, TV) for step responses
 *   - Statistical tests for parameter reliability
 *
 * Reference:
 *   Hastie, Tibshirani, Friedman (2009) "The Elements of Statistical Learning"
 *   Formentin, van Heusden, Karimi (2014) "A comparison of model-based and
 *     data-driven controller tuning", Int. J. Adapt. Control Signal Process.
 *
 * =============================================================================
 */

#ifndef VRMFT_VALIDATION_H
#define VRMFT_VALIDATION_H

#include "vrmft.h"

#ifdef __cplusplus
extern "C" {
#endif

/* --------------------------------------------------------------------------
 * L2: Cross-Validation Concepts
 * -------------------------------------------------------------------------- */

/**
 * Cross-validation configuration.
 */
typedef struct {
    int    k_folds;       /**< Number of folds (typical: 5 or 10)       */
    int    shuffle;       /**< 1 = shuffle data before folding          */
    int    seed;          /**< RNG seed for reproducibility             */
    int    stratified;    /**< 1 = maintain temporal order within folds  */
} VRMFTCVConfig;

/**
 * Cross-validation result for a single fold.
 */
typedef struct {
    VRMFTPIDParams pid;        /**< PID estimated on training data       */
    double         J_train;    /**< Cost on training set                 */
    double         J_valid;    /**< Cost on validation set               */
    double         ise;        /**< ISE on validation step response      */
    double         iae;        /**< IAE on validation step response      */
} VRMFTCVFold;

/**
 * Aggregated cross-validation result.
 */
typedef struct {
    VRMFTCVFold *folds;      /**< Per-fold results [k_folds]           */
    int          k_folds;    /**< Number of folds                      */
    double       J_mean;     /**< Mean validation cost                 */
    double       J_std;      /**< Std of validation cost               */
    double       ise_mean;   /**< Mean ISE                            */
    double       ise_std;    /**< Std ISE                             */
    VRMFTPIDParams pid_mean; /**< Mean PID parameters                  */
    VRMFTPIDParams pid_std;  /**< Std of PID parameters               */
} VRMFTCVResult;

/**
 * Monte Carlo simulation configuration for uncertainty quantification.
 */
typedef struct {
    int     n_trials;       /**< Number of Monte Carlo trials (100..1000)  */
    double  noise_std;      /**< Noise std for synthetic data generation   */
    double  K, tau, L;      /**< FOPDT plant parameters                    */
    size_t  N;              /**< Samples per trial                         */
    double  Ts;             /**< Sampling time                             */
    double  prbs_amp;       /**< PRBS excitation amplitude                 */
} VRMFTMonteCarloConfig;

/**
 * Monte Carlo result — distribution of VRFT estimates.
 */
typedef struct {
    double *Kp_samples;     /**< Kp estimates [n_trials]              */
    double *Ki_samples;     /**< Ki estimates [n_trials]              */
    double *Kd_samples;     /**< Kd estimates [n_trials]              */
    double *J_samples;      /**< Cost values [n_trials]               */
    int     n_trials;       /**< Number of trials                     */
    double  Kp_mean, Kp_std; /**< Summary statistics                   */
    double  Ki_mean, Ki_std;
    double  Kd_mean, Kd_std;
    double  J_mean, J_std;
} VRMFTMonteCarloResult;

/* --------------------------------------------------------------------------
 * L5: Cross-Validation Algorithms
 * -------------------------------------------------------------------------- */

/*
 * Perform K-fold cross-validation for VRFT.
 *
 * Algorithm:
 *   1. Partition dataset into K contiguous blocks
 *   2. For each fold i:
 *      a. Training set = all blocks except i
 *      b. Run VRFT on training set -> theta_i
 *      c. Validate on held-out block i -> J_valid_i
 *   3. Aggregate statistics across folds
 *
 * This provides an unbiased estimate of the expected cost on new data
 * and detects overfitting to the specific experiment.
 *
 * @param data    Complete I/O dataset
 * @param config  VRFT configuration
 * @param cv_cfg  Cross-validation configuration
 * @param result  [out] Aggregated CV result
 * @return 0 on success, -1 if k_folds invalid.
 *
 * Complexity: O(k_folds * N * p^2)
 */
int vrmft_cross_validate(const VRMFTDataset *data,
                         const VRMFTConfig  *config,
                         const VRMFTCVConfig *cv_cfg,
                         VRMFTCVResult *result);

/*
 * Run Monte Carlo simulation to assess estimate variability.
 *
 * Algorithm:
 *   For trial = 1 to n_trials:
 *     1. Generate synthetic dataset: y = G(z)*u + noise
 *     2. Run VRFT -> theta_i
 *     3. Store theta_i
 *   Compute mean and std of the parameter distribution.
 *
 * @param mc_cfg  Monte Carlo configuration
 * @param config  VRFT configuration
 * @param result  [out] Distribution of estimates
 * @return 0 on success.
 *
 * This quantifies the variance of the VRFT estimator for a given
 * plant, noise level, and experiment design.
 *
 * Complexity: O(n_trials * N * p^2)
 */
int vrmft_monte_carlo(const VRMFTMonteCarloConfig *mc_cfg,
                      const VRMFTConfig *config,
                      VRMFTMonteCarloResult *result);

/*
 * Evaluate a tuned PID controller on a step-response test.
 *
 * Simulates a unit step change in setpoint and computes:
 *   - Rise time (10% to 90%)
 *   - Settling time (within 2% of final value)
 *   - Overshoot (%)
 *   - Steady-state error
 *   - ISE, IAE, ITAE performance indices
 *
 * @param pid     Tuned PID parameters
 * @param K       Plant gain (FOPDT model)
 * @param tau     Plant time constant
 * @param L       Plant dead time
 * @param Ts      Sampling time
 * @param N       Simulation steps
 * @param rise_time   [out] Rise time (s)
 * @param settle_time [out] Settling time (s)
 * @param overshoot   [out] Overshoot (%)
 * @param ss_error    [out] Steady-state error
 * @return 0 on success.
 */
int vrmft_evaluate_step_response(const VRMFTPIDParams *pid,
                                 double K, double tau, double L,
                                 double Ts, size_t N,
                                 double *rise_time,
                                 double *settle_time,
                                 double *overshoot,
                                 double *ss_error);

/*
 * Compute the Variance Accounted For (VAF) metric.
 *
 * VAF = max(0, 1 - Var(y - y_hat) / Var(y)) * 100%
 *
 * Measures how well the model-predicted output matches measured output.
 * VAF = 100% means perfect fit; VAF = 0% means model no better than mean.
 *
 * @param y      Measured output [N]
 * @param y_hat  Model-predicted output [N]
 * @param N      Number of samples
 * @return VAF in percent (0..100).
 */
double vrmft_vaf(const double *y, const double *y_hat, size_t N);

/*
 * Compute the Normalized Root-Mean-Square Error (NRMSE).
 *
 * NRMSE = RMSE(y, y_hat) / (max(y) - min(y))
 *
 * @return NRMSE in [0, 1].
 */
double vrmft_nrmse(const double *y, const double *y_hat, size_t N);

/*
 * Check if the VRFT estimate is reliable using the condition number test.
 *
 * Rule of thumb (Belsley, Kuh, Welsch 1980):
 *   cond(Phi^T Phi) < 100     => excellent
 *   cond(Phi^T Phi) < 1000    => moderate (may need regularization)
 *   cond(Phi^T Phi) > 10000   => severe multicollinearity
 *
 * @param cond_number Condition number
 * @param lambda      Current regularization
 * @return Recommended regularization parameter.
 */
double vrmft_suggest_regularization(double cond_number, double lambda);

/*
 * Detect outliers in a dataset using the Median Absolute Deviation (MAD).
 *
 * A sample is flagged as an outlier if:
 *   |x_i - median(x)| > threshold * MAD
 *
 * where MAD = median(|x_i - median(x)|).
 *
 * @param x          Signal [N]
 * @param N          Length
 * @param threshold  Typical value: 3 (conservative) or 5 (aggressive)
 * @param flags      [out] 1 = outlier, 0 = normal [N] (can be NULL)
 * @return Number of detected outliers.
 */
int vrmft_detect_outliers(const double *x, size_t N,
                          double threshold, int *flags);

/*
 * Free cross-validation result internal storage.
 */
void vrmft_cv_result_free(VRMFTCVResult *result);

/*
 * Free Monte Carlo result internal storage.
 */
void vrmft_mc_result_free(VRMFTMonteCarloResult *result);

#ifdef __cplusplus
}
#endif

#endif /* VRMFT_VALIDATION_H */