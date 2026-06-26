/**
 * @file lambda_identification.h
 * @brief FOPDT Process Identification from Step Response Data
 *
 * Process identification is the prerequisite for model-based tuning.
 * This module provides methods to identify First-Order-Plus-Dead-Time
 * (FOPDT) model parameters from open-loop step response data.
 *
 * Knowledge Levels: L2 Core Concepts, L5 Algorithms, L6 Canonical Problems
 *
 * Reference: Ljung, L. (1999) "System Identification: Theory for the User",
 *            2nd ed., Prentice Hall, Chapters 4, 7.
 * Reference: Seborg, D.E., Edgar, T.F., Mellichamp, D.A. (2016)
 *            "Process Dynamics and Control", 4th ed., Wiley, Chapter 7.
 * Reference: Astrom, K.J. and Hagglund, T. (1995), Chapter 2.
 */

#ifndef LAMBDA_IDENTIFICATION_H
#define LAMBDA_IDENTIFICATION_H

#include "lambda_tuning.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/*===========================================================================
 * L2: Identification Methods and Data Structures
 *===========================================================================*/

/**
 * FOPDT identification method enumeration
 *
 * L5 Algorithm: Multiple methods exist for identifying FOPDT models.
 * Each has tradeoffs in accuracy vs ease of use.
 *
 * ID_METHOD_63_2_PCT: The 63.2% method (also called the tangent method
 *   or Ziegler-Nichols step response method). Find the point of maximum
 *   slope, draw the tangent, read T and L graphically. Simple but
 *   sensitive to noise.
 *
 * ID_METHOD_AREA: The area method computes T and L from the integral
 *   of the step response. More robust to noise than the tangent method
 *   because it uses the entire response curve. Concept: the area above
 *   the normalized response equals T + L.
 *
 * ID_METHOD_TWO_POINT: The two-point method uses the times at which the
 *   response reaches 28.3% and 63.2% of the final value. For a true
 *   FOPDT: t28 = L + T/3, t63 = L + T. Solve: T = 1.5*(t63 - t28),
 *   L = t63 - T. Robust and widely used in industry.
 *
 * ID_METHOD_LEAST_SQUARES: Least-squares fit of the FOPDT model to the
 *   step response data. Solves a nonlinear optimization problem using
 *   iterative search (Levenberg-Marquardt style). Most accurate but
 *   computationally intensive.
 *
 * ID_METHOD_MOMENT: Method of moments (also called the Harriott method).
 *   Uses the first and second moments of the impulse response (derived
 *   from step response) to estimate T and L. Equivalent to matching
 *   the step response area and centroid.
 */
typedef enum {
    ID_METHOD_63_2_PCT    = 0,
    ID_METHOD_AREA        = 1,
    ID_METHOD_TWO_POINT   = 2,
    ID_METHOD_LEAST_SQUARES = 3,
    ID_METHOD_MOMENT      = 4
} identification_method_t;

/**
 * Identification result with quality metrics
 *
 * L2 Concept: Every identification result must include quality metrics
 * to assess how well the model fits the data. Poor fits lead to poor
 * tuning.
 */
typedef struct {
    fopdt_model_t   model;          /**< Identified FOPDT model           */
    double          fit_R2;         /**< R-squared (coefficient of determination) */
    double          fit_RMSE;       /**< Root mean squared error          */
    double          fit_max_error;  /**< Maximum absolute error           */
    identification_method_t method; /**< Method used for identification   */
    const char     *quality;        /**< Qualitative assessment           */
    int             iterations;     /**< Iterations used (for iterative methods) */
    double          elapsed_sec;    /**< Computation time [seconds]       */
} identification_result_t;

/**
 * Helper structure for two-point identification
 *
 * L2 Concept: The two-point method identifies times at which the
 * normalized response crosses specific fractions of the steady state.
 */
typedef struct {
    double t28;         /**< Time of 28.3% response [seconds]             */
    double t63;         /**< Time of 63.2% response [seconds]             */
    double y_ss;        /**< Steady-state value                          */
    double y0;          /**< Initial value                               */
    int    valid;       /**< Flag: were both points found?                */
} two_point_data_t;

/**
 * Helper structure for area method
 *
 * L2 Concept: The area method computes the "average residence time"
 * (Tar = T + L) and the "dead time" from the step response integral.
 * The area above the normalized response curve equals Tar.
 */
typedef struct {
    double area;        /**< Area above normalized response curve         */
    double centroid;    /**< First moment of the impulse response         */
    double y_ss;        /**< Steady-state value                          */
    double y0;          /**< Initial value                               */
    double step_mag;    /**< Step magnitude in input                     */
    int    valid;       /**< Flag: was identification successful?         */
} area_method_data_t;

/*===========================================================================
 * L5: Identification Algorithms
 *===========================================================================*/

/**
 * Identify FOPDT model using the 63.2% (tangent/slope) method
 *
 * L5 Algorithm: The classic Ziegler-Nichols step response method.
 *
 * Procedure:
 * 1. Find steady-state gain: K = (y_ss - y0) / step_magnitude
 * 2. Smooth data slightly to reduce noise
 * 3. Find the point of maximum slope by finite differences
 * 4. Fit a tangent line at the inflection point
 * 5. L = time where tangent intersects initial steady state
 * 6. T = time between L and where tangent reaches final steady state
 *
 * Known limitation: Sensitive to measurement noise. The tangent
 * slope estimation is the weak point. Recommended only for clean data.
 *
 * Reference: Ziegler, J.G. and Nichols, N.B. (1942) "Optimum settings
 * for automatic controllers", Trans. ASME, 64, pp. 759-768.
 *
 * @param sr      Step response data (must have n_samples >= 10)
 * @param result  Output: identified model with quality metrics
 * @return 0 on success, -1 on error
 */
int lambda_identify_63p2(const step_response_t *sr,
                          identification_result_t *result);

/**
 * Identify FOPDT model using the area method
 *
 * L5 Algorithm: The area method (Astrom & Hagglund, 1995, Section 2.7)
 *
 * Procedure:
 * 1. Normalize response: y_norm(t) = (y(t) - y0) / (y_ss - y0)
 * 2. Compute area: A0 = integral_0^inf (1 - y_norm(t)) dt
 * 3. For a FOPDT: A0 = T + L (sum of time constant and dead time)
 * 4. Compute centroid: t_ar = integral_0^inf t * h(t) dt / A0
 *    where h(t) = d(y_norm)/dt is the impulse response
 * 5. For a FOPDT: L = 2*t_ar - A0, T = A0 - L
 *
 * Advantages over 63.2% method:
 * - Uses entire response curve, more robust to noise
 * - No derivative estimation needed
 * - Provides built-in quality check (L and T must be positive)
 *
 * Limitations:
 * - Requires response to reach steady state
 * - Sensitive to truncation error if steady state not truly reached
 *
 * Reference: Astrom & Hagglund (1995), Section 2.7.
 *
 * @param sr      Step response data
 * @param result  Output: identified model with quality metrics
 * @return 0 on success, -1 on error
 */
int lambda_identify_area(const step_response_t *sr,
                          identification_result_t *result);

/**
 * Identify FOPDT model using the two-point method
 *
 * L5 Algorithm: The two-point method (Sundaresan & Krishnaswamy, 1978)
 *
 * Procedure:
 * 1. Normalize response: y_norm = (y - y0) / (y_ss - y0)
 * 2. Find t28 where y_norm(t28) = 0.283  (approximately 1 - exp(-1/3))
 * 3. Find t63 where y_norm(t63) = 0.632  (approximately 1 - exp(-1))
 * 4. For a FOPDT: t28 = L + T/3, t63 = L + T
 * 5. Solve: T = 1.5 * (t63 - t28), L = t63 - T
 *
 * The magic numbers:
 *   0.283 = 1 - exp(-1/3) => t28 corresponds to T/3 after dead time
 *   0.632 = 1 - exp(-1)   => t63 corresponds to T after dead time
 *
 * This method is widely used in DCS auto-tune functions (Honeywell
 * AccuTune, Emerson DeltaV InSight) because it requires only two
 * interpolation points and is robust to noise.
 *
 * Reference: Sundaresan, K.R. and Krishnaswamy, P.R. (1978) "Estimation
 * of time delay time constant parameters in time, frequency, and Laplace
 * domains", Can. J. Chem. Eng., 56, pp. 257-262.
 *
 * @param sr      Step response data
 * @param result  Output: identified model with quality metrics
 * @return 0 on success, -1 on error
 */
int lambda_identify_two_point(const step_response_t *sr,
                               identification_result_t *result);

/**
 * Identify FOPDT model using least-squares optimization
 *
 * L5 Algorithm: Minimizes sum of squared errors between measured
 * step response and FOPDT model prediction.
 *
 * Optimization problem:
 *   min_{K,T,L} sum_i (y_i - f(t_i; K, T, L))^2
 *   s.t. K > 0, T > 0, L >= 0
 *
 * Uses a grid search for L (the nonlinear parameter) combined with
 * linear least squares for K and T at each L value. This is a
 * separable least squares problem (Golub & Pereyra, 1973).
 *
 * For each candidate L:
 * 1. Define transformed time: tau_i = max(0, t_i - L)
 * 2. Model: y(tau) = y0 + K*du*(1 - exp(-tau/T))
 * 3. Linearize: y_inf - y(tau) = y_inf*exp(-tau/T)
 *    log(y_inf - y(tau)) = log(y_inf) - tau/T
 * 4. Fit T via linear regression in log space
 * 5. K = (y_ss - y0) / du
 * 6. Select L that minimizes SSE
 *
 * Reference: Golub, G.H. and Pereyra, V. (1973) "The differentiation
 * of pseudo-inverses and nonlinear least squares problems whose variables
 * separate", SIAM J. Numer. Anal., 10, pp. 413-432.
 *
 * @param sr           Step response data
 * @param result       Output: identified model with quality metrics
 * @param L_grid_size  Number of L candidates to evaluate (e.g., 100)
 * @return 0 on success, -1 on error
 */
int lambda_identify_least_squares(const step_response_t *sr,
                                   identification_result_t *result,
                                   int L_grid_size);

/**
 * Identify FOPDT model using method of moments
 *
 * L5 Algorithm: The method of moments matches the first two moments
 * of the impulse response to the FOPDT model.
 *
 * For a FOPDT model: G(s) = K*exp(-L*s)/(T*s + 1)
 * The impulse response moments are:
 *   m0 = integral(h(t) dt) = K          (zero-th moment = gain)
 *   m1 = integral(t*h(t) dt) / m0 = T + L (first moment = mean residence time)
 *   m2 = integral((t-m1)^2*h(t) dt) / m0 = T^2 (second central moment)
 *
 * From step response y(t), the impulse response is h(t) = (1/K*du)*dy/dt.
 * Using integration by parts:
 *   m1 = integral_0^inf (y_ss - y(t))/K*du dt  [area method]
 *   tau_ar = m1 / m0 (average residence time)
 *
 * With second moment:
 *   T = sqrt(second central moment)
 *   L = tau_ar - T
 *
 * This method uses more information from the response curve than the
 * area method and can be more accurate for well-behaved data.
 *
 * @param sr      Step response data
 * @param result  Output: identified model with quality metrics
 * @return 0 on success, -1 on error
 */
int lambda_identify_moment(const step_response_t *sr,
                            identification_result_t *result);

/*===========================================================================
 * L2: Preprocessing and Quality Assessment
 *===========================================================================*/

/**
 * Preprocess step response data for identification
 *
 * L2 Concept: Raw step response data requires preprocessing before
 * identification algorithms can be applied effectively.
 *
 * Steps:
 * 1. Remove initial offset (subtract pre-step mean)
 * 2. Detect step start time (largest change in input signal)
 * 3. Estimate steady state (mean of last 20% of data, or exponential fit)
 * 4. Optional: apply moving average filter for noise reduction
 * 5. Check for sufficient excitation (signal-to-noise ratio > threshold)
 *
 * @param sr             Step response data (modified in place)
 * @param filter_window  Moving average window size (0 = no filtering)
 * @param snr_threshold  Minimum SNR for valid identification (e.g., 10)
 * @return 0 on success, -1 if data quality insufficient
 */
int lambda_preprocess_step(step_response_t *sr,
                            int filter_window,
                            double snr_threshold);

/**
 * Validate an identified FOPDT model against measured data
 *
 * L2 Concept: Model validation is essential before using the model
 * for tuning. Computes R-squared, RMSE, and maximum error between
 * measured response and model prediction.
 *
 * @param sr      Measured step response data
 * @param model   Identified FOPDT model to validate
 * @param R2      Output: coefficient of determination
 * @param RMSE    Output: root mean squared error
 * @param max_err Output: maximum absolute error
 * @return 0 on success, -1 on error
 */
int lambda_validate_model(const step_response_t *sr,
                           const fopdt_model_t *model,
                           double *R2, double *RMSE, double *max_err);

/**
 * Find time at which normalized response reaches a target fraction
 *
 * L2 Utility: Interpolates the step response data to find the time
 * at which y_norm(t) = target_fraction. Uses linear interpolation
 * between the bracketing data points.
 *
 * Used internally by two_point, area, and moment methods.
 *
 * @param sr               Step response data
 * @param target_fraction  Fraction of steady state (0 to 1)
 * @return Time [seconds] at which response reaches target, or -1 if not found
 */
double lambda_find_response_time(const step_response_t *sr,
                                  double target_fraction);

/**
 * Compute signal-to-noise ratio (SNR) of step response data
 *
 * L2 Utility: SNR = (signal variance) / (noise variance)
 * Noise variance is estimated from the pre-step portion of data.
 *
 * @param sr   Step response data
 * @return Estimated SNR, or -1 on error
 */
double lambda_estimate_snr(const step_response_t *sr);

/**
 * Compute the derivative of the step response using central differences
 *
 * L2 Utility: dy/dt is used for the tangent method and impulse response
 * computation. Central differences provide O(dt^2) accuracy.
 *
 * @param sr    Step response data
 * @param dy_dt Output: derivative array (caller must allocate, size n_samples)
 * @return 0 on success, -1 on error
 */
int lambda_compute_derivative(const step_response_t *sr, double *dy_dt);

/**
 * Find the inflection point (maximum derivative) in step response
 *
 * L2 Utility: The inflection point is where the process reaction curve
 * has maximum slope. For a FOPDT process, this occurs at t = L
 * (immediately after the dead time).
 *
 * @param sr          Step response data
 * @param slope_max   Output: maximum slope value
 * @param t_inflect   Output: time of inflection point [seconds]
 * @return 0 on success, -1 on error
 */
int lambda_find_inflection(const step_response_t *sr,
                            double *slope_max, double *t_inflect);

/**
 * Apply a moving average filter to step response data
 *
 * L2 Concept: Noise reduction for identification data.
 * Uses a symmetric moving average (non-causal, offline use only).
 *
 * @param sr           Step response data (modified in place)
 * @param window_size  Number of points in moving average window
 * @return 0 on success, -1 on error
 */
int lambda_moving_average_filter(step_response_t *sr, int window_size);

/**
 * Estimate steady-state value from step response data
 *
 * L2 Utility: The steady state can be estimated by:
 * 1. Mean of the last portion of data (requires true steady state)
 * 2. Exponential fit: y_ss = y(t) + (y(t+dt) - y(t))^2 / (2*y(t+dt)-y(t)-y(t+2*dt))
 *    for a first-order response (uses three-point formula)
 *
 * @param sr            Step response data
 * @param use_exponential_fit  1 = use exponential extrapolation, 0 = use mean
 * @return Estimated steady-state value
 */
double lambda_estimate_steady_state(const step_response_t *sr,
                                     int use_exponential_fit);

/**
 * Print identification result report
 */
void lambda_print_identification_report(const identification_result_t *result);

#ifdef __cplusplus
}
#endif

#endif /* LAMBDA_IDENTIFICATION_H */
