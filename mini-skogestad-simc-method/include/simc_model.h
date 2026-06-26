/**
 * @file simc_model.h
 * @brief Process model analysis, identification, and step response simulation
 *
 * Implements model-based analysis for FOPDT, SOPDT, and integrating processes
 * used as input to the SIMC tuning method.
 *
 * Knowledge: L1 Definitions, L2 Core Concepts, L3 Engineering Structures
 * Reference: Skogestad (2003); Seborg, Edgar, Mellichamp (2016), Ch. 6-7
 */

#ifndef SIMC_MODEL_H
#define SIMC_MODEL_H

#include "simc_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L2: FOPDT Model Analysis
 * ========================================================================= */

/**
 * @brief Compute steady-state gain normalized by time scale
 * k_normalized = k / tau
 * This represents the "speed" of the process response.
 */
double simc_fopdt_gain_per_tau(const simc_fopdt_t *model);

/**
 * @brief Compute the 63.2% response time (time constant tau)
 * For FOPDT, this is simply model->tau.
 */
double simc_fopdt_time_constant(const simc_fopdt_t *model);

/**
 * @brief Compute the apparent dead time from step response data
 * theta_eff = theta + tau2/2 + tau3/2 + ... (half-rule approximation)
 *
 * When given raw step response data, this function estimates the effective
 * delay using the area method (integrating the normalized step response).
 *
 * @param t         Array of time points [seconds]
 * @param y         Array of normalized output values [0..1]
 * @param n         Number of data points
 * @param u_step    Magnitude of input step change
 * @return          Estimated effective time delay [seconds]
 *
 * Reference: Astrom & Hagglund (1995), sec 2.7, Area Method
 */
double simc_identify_delay_from_step(const double *t, const double *y,
                                     int n, double u_step);

/**
 * @brief Compute process gain from step response
 *
 * k = delta_y / delta_u  (steady-state gain)
 *
 * Uses the final portion of step response data (last 20% of points)
 * to estimate the steady-state value, avoiding noise sensitivity.
 *
 * @param y         Array of output values
 * @param n         Number of data points
 * @param u_step    Magnitude of input step change
 * @return          Estimated process gain
 */
double simc_identify_gain_from_step(const double *y, int n, double u_step);

/**
 * @brief Identify FOPDT model from step response data
 *
 * Uses the area method (Astrom & Hagglund, 1995):
 *   1. Normalize step response to unit gain
 *   2. Compute area A0 between steady-state and response
 *   3. tau = A0 (area method); theta from intercept
 *
 * @param t        Time vector [n]
 * @param y        Output vector [n]
 * @param n        Number of data points
 * @param u_step   Input step magnitude
 * @param model    Output: identified FOPDT model
 * @return         0 on success, -1 on failure
 *
 * Theorem (Area Method): For an FOPDT process, the area between
 * the normalized step response and unity equals tau + theta.
 * The intercept of the maximum-slope tangent gives theta directly.
 */
int simc_identify_fopdt(const double *t, const double *y, int n,
                        double u_step, simc_fopdt_t *model);

/**
 * @brief Identify FOPDT model using two-point method
 *
 * Uses t1 (28.3% response) and t2 (63.2% response) to estimate:
 *   tau  = 1.5 * (t2 - t1)
 *   theta = t2 - tau
 *   k     = delta_y / delta_u
 *
 * @param t        Time vector [n]
 * @param y        Output vector [n]
 * @param n        Number of data points
 * @param u_step   Input step magnitude
 * @param model    Output: identified FOPDT model
 * @return         0 on success, -1 on failure
 *
 * Reference: Marlin, T.E. (2000), "Process Control", 2nd ed., Ch. 7
 */
int simc_identify_fopdt_two_point(const double *t, const double *y, int n,
                                   double u_step, simc_fopdt_t *model);

/**
 * @brief Compute effective SOPDT parameters from FOPDT using half-rule
 *
 * The "reverse half-rule": given an FOPDT approximation of a higher-order
 * process, estimate plausible SOPDT parameters.
 *
 * @param fopdt   Input FOPDT model
 * @param sopdt   Output: estimated SOPDT model
 */
void simc_fopdt_to_sopdt_estimate(const simc_fopdt_t *fopdt,
                                   simc_sopdt_t *sopdt);

/* =========================================================================
 * L3: Step Response Simulation (Engineering Structures)
 * ========================================================================= */

/**
 * @brief Simulate FOPDT step response
 *
 * Closed-form solution for unit step input at t=0:
 *   y(t) = k * (1 - exp(-(t-theta)/tau)) * u(t-theta)
 * where u(t-theta) is the unit step delayed by theta.
 *
 * The solution is exact: the dead time causes a pure time shift.
 * For t < theta: y(t) = 0
 * For t >= theta: y(t) = k * (1 - exp(-(t-theta)/tau))
 *
 * @param model     FOPDT process model
 * @param t         Time point [seconds]
 * @param u_initial Initial input value
 * @param u_step    Input step magnitude (applied at t=0)
 * @return          Process output at time t
 *
 * Complexity: O(1)
 * Reference: Seborg et al. (2016), eq. 6-23
 */
double simc_fopdt_step_response(const simc_fopdt_t *model, double t,
                                 double u_initial, double u_step);

/**
 * @brief Simulate FOPDT step response over a time vector
 *
 * Fills array y[] with the process response to a step input.
 *
 * @param model     FOPDT process model
 * @param t         Time vector [n]
 * @param y         Output vector [n] (filled by function)
 * @param n         Number of points
 * @param u_initial Initial input
 * @param u_step    Input step change
 *
 * Complexity: O(n)
 */
void simc_fopdt_step_vector(const simc_fopdt_t *model, const double *t,
                             double *y, int n, double u_initial, double u_step);

/**
 * @brief Simulate SOPDT step response
 *
 * For SOPDT with distinct time constants (tau1 != tau2):
 *   y(t) = k * [1 - (tau1*exp(-(t-theta)/tau1) - tau2*exp(-(t-theta)/tau2))
 *               / (tau1 - tau2)]  for t >= theta
 * For repeated roots (tau1 == tau2):
 *   y(t) = k * [1 - (1 + (t-theta)/tau) * exp(-(t-theta)/tau)]  for t >= theta
 *
 * @param model     SOPDT model
 * @param t         Time point [seconds]
 * @param u_initial Initial input
 * @param u_step    Input step magnitude
 * @return          Process output at time t
 *
 * Complexity: O(1)
 * Reference: Seborg et al. (2016), eq. 6-35
 */
double simc_sopdt_step_response(const simc_sopdt_t *model, double t,
                                 double u_initial, double u_step);

/**
 * @brief Simulate integrating process step response
 *
 * For G(s) = k_prime * e^(-theta*s) / s:
 *   y(t) = k_prime * u_step * (t - theta)  for t >= theta
 *         0                                  for t < theta
 *
 * The output ramps linearly without bound (marginally stable).
 *
 * @param model     Integrating process model
 * @param t         Time point [seconds]
 * @param u_initial Initial input
 * @param u_step    Input step magnitude
 * @return          Process output at time t
 */
double simc_integ_step_response(const simc_integ_t *model, double t,
                                 double u_initial, double u_step);

/**
 * @brief Simulate integrating-plus-lag step response
 *
 * For G(s) = k_prime * e^(-theta*s) / (s*(tau*s+1)):
 *   y(t) = k_prime * u_step * [(t-theta) - tau*(1-exp(-(t-theta)/tau))]
 *          for t >= theta
 *
 * @param model     Integrating-plus-lag model
 * @param t         Time point
 * @param u_initial Initial input
 * @param u_step    Input step magnitude
 * @return          Process output at time t
 */
double simc_integ_lag_step_response(const simc_integ_lag_t *model, double t,
                                     double u_initial, double u_step);

/**
 * @brief Compute frequency response of FOPDT model at a given frequency
 *
 * G(j*omega) = k * e^(-j*omega*theta) / (j*omega*tau + 1)
 *
 * Magnitude: |G| = k / sqrt((omega*tau)^2 + 1)
 * Phase:     arg(G) = -omega*theta - atan(omega*tau)
 *
 * @param model     FOPDT model
 * @param omega     Frequency [rad/s]
 * @param mag       Output: magnitude |G(j*omega)|
 * @param phase     Output: phase angle [radians]
 *
 * Complexity: O(1)
 */
void simc_fopdt_freq_response(const simc_fopdt_t *model, double omega,
                               double *mag, double *phase);

/**
 * @brief Compute the critical gain and period for FOPDT process
 *
 * Ku = critical (ultimate) gain where loop oscillates with constant amplitude
 * Pu = ultimate period of oscillation
 *
 * These are the parameters used by Ziegler-Nichols closed-loop method.
 * For FOPDT, they can be computed analytically:
 *   |G(j*omega_u)| * Ku = 1
 *   arg(G(j*omega_u)) = -pi
 *
 * @param model  FOPDT model
 * @param ku     Output: ultimate gain
 * @param pu     Output: ultimate period [seconds]
 * @return       0 on success, -1 if no valid solution
 *
 * Complexity: O(1) (uses Newton-Raphson iteration bounded by 100 steps)
 */
int simc_fopdt_ultimate_gain(const simc_fopdt_t *model,
                              double *ku, double *pu);

/**
 * @brief Compute the apparent time constant using the tangent method
 *
 * Draws the maximum-slope tangent to the step response. The intercept
 * of this tangent with the time axis gives the apparent dead time.
 * The time from intercept to 63.2% gives the time constant.
 *
 * @param t       Time vector [n]
 * @param y       Output vector [n]
 * @param n       Number of points
 * @param tau     Output: apparent time constant
 * @param theta   Output: apparent dead time
 *
 * Complexity: O(n)
 */
void simc_tangent_method(const double *t, const double *y, int n,
                          double *tau, double *theta);

/**
 * @brief Check if process has inverse response (non-minimum phase)
 *
 * Inverse response: initial response goes in opposite direction to
 * steady-state. Characterized by a right-half-plane (RHP) zero.
 * Special SIMC rules apply (Skogestad, 2003, sec 5).
 *
 * @param y       Step response data [n]
 * @param n       Number of points
 * @param y_inf   Steady-state value
 * @return        1 if inverse response detected, 0 otherwise
 */
int simc_has_inverse_response(const double *y, int n, double y_inf);

#ifdef __cplusplus
}
#endif

#endif /* SIMC_MODEL_H */
