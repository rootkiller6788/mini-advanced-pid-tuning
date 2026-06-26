/**
 * @file simc_tuning.h
 * @brief SIMC PID tuning rules (L5 Algorithms/Methods)
 *
 * Implements the complete set of Skogestad SIMC tuning rules for PI and PID
 * controllers applied to FOPDT, SOPDT, integrating, and delay-only processes.
 *
 * Core SIMC tuning equations (Skogestad, 2003, Table 2):
 *
 * FOPDT PI:
 *   Kc = (1/k) * tau / (tau_c + theta)
 *   tauI = min(tau, 4*(tau_c + theta))
 *
 * FOPDT PID (series form, lag-dominant: tau > 8*theta):
 *   Kc = (1/k) * tau / (tau_c + theta)
 *   tauI = tau
 *   tauD = theta / 2
 *
 * Integrating PI:
 *   Kc = (1/k_prime) * 1 / (tau_c + theta)
 *   tauI = 4 * (tau_c + theta)
 *
 * Reference:
 *   Skogestad, S. (2003). "Simple analytic rules for model reduction and
 *   PID controller tuning." J. Process Control, 13(4), 291-309.
 *   Skogestad, S. & Grimholt, C. (2012). "The SIMC Method for Smooth PID
 *   Controller Tuning." In PID Control in the Third Millennium, Springer.
 */

#ifndef SIMC_TUNING_H
#define SIMC_TUNING_H

#include "simc_core.h"
#include "simc_model.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L5: SIMC PI Tuning
 * ========================================================================= */

/**
 * @brief SIMC PI tuning for FOPDT process
 *
 * Computes PI parameters using the standard SIMC rule:
 *   Kc   = tau / (k * (tau_c + theta))
 *   tauI = min(tau, 4 * (tau_c + theta))
 *
 * These rules are derived from the IMC design procedure with a first-order
 * low-pass filter, assuming the process delay is approximated by a first-order
 * Taylor series: e^(-theta*s) ~ 1/(1 + theta*s).
 *
 * The tauI = min(..., ...) rule implements Skogestad's insight:
 *   - If tau > 4*(tau_c+theta): tauI = tau (cancels the process pole)
 *   - If tau < 4*(tau_c+theta): tauI = 4*(tau_c+theta) (delay-limited)
 *
 * Theorem (IMC equivalence): For FOPDT with theta -> 0, SIMC PI with
 * tau_c = lambda (IMC filter) is identical to IMC-PI tuning.
 *
 * @param model     FOPDT process model (must be validated: k>0, tau>0, theta>=0)
 * @param spec      Tuning specification (tau_c, ms_target, etc.)
 * @param pid       Output: PI controller parameters (ideal form)
 * @return          0 on success, -1 if model invalid
 *
 * Complexity: O(1)
 * Reference: Skogestad (2003), eqs. 19-20
 */
int simc_tune_pi_fopdt(const simc_fopdt_t *model,
                       const simc_tuning_spec_t *spec,
                       simc_pid_params_t *pid);

/**
 * @brief SIMC PID tuning for FOPDT process (series form)
 *
 * Uses series PID when the process is lag-dominant (tau > 8*theta):
 *   Kc = tau / (k * (tau_c + theta))
 *   tauI = tau
 *   tauD = theta / 2  (or theta/3 for conservative)
 *
 * The derivative term partially cancels the process lag, improving the
 * closed-loop response speed. For delay-dominant processes, PI is used
 * instead (derivative provides negligible benefit when theta dominates).
 *
 * For the series form: C(s) = Kc * (1 + 1/(tauI*s)) * (1 + tauD*s)
 * The effective ideal-form parameters are computed via conversion.
 *
 * @param model     FOPDT process model
 * @param spec      Tuning specification
 * @param pid       Output: PID controller parameters (ideal form)
 * @return          0 on success, -1 if model invalid
 *
 * Complexity: O(1)
 * Reference: Skogestad (2003), eqs. 21-23
 */
int simc_tune_pid_fopdt(const simc_fopdt_t *model,
                        const simc_tuning_spec_t *spec,
                        simc_pid_params_t *pid);

/**
 * @brief Generic SIMC tuning for FOPDT: auto-selects PI vs PID
 *
 * Decision logic:
 *   if (tau > 8*theta || spec->use_derivative):
 *       -> SIMC PID (with derivative for lag-dominant)
 *   else:
 *       -> SIMC PI (delay-dominant, derivative unnecessary)
 *
 * This is the recommended "one-call" tuning function for FOPDT processes.
 *
 * @param model     Validated FOPDT model
 * @param spec      Tuning specification
 * @param pid       Output: controller parameters
 * @return          0 on success, -1 on error
 */
int simc_tune_fopdt(const simc_fopdt_t *model,
                    const simc_tuning_spec_t *spec,
                    simc_pid_params_t *pid);

/**
 * @brief SIMC PI tuning for integrating process
 *
 * G(s) = k_prime * e^(-theta*s) / s
 *
 * Tuning rules:
 *   Kc   = 1 / (k_prime * (tau_c + theta))
 *   tauI = 4 * (tau_c + theta)
 *
 * Derivation: Treat the integrating process as the limit of an FOPDT
 * process as tau -> infinity, k = k_prime * tau. Taking the limit of
 * the FOPDT SIMC rules yields the integrating-process rules.
 *
 * @param model     Integrating process model (k_prime>0, theta>=0)
 * @param spec      Tuning specification
 * @param pid       Output: PI controller parameters (ideal form)
 * @return          0 on success, -1 if model invalid
 *
 * Complexity: O(1)
 * Reference: Skogestad (2003), eqs. 25-26
 */
int simc_tune_pi_integrating(const simc_integ_t *model,
                              const simc_tuning_spec_t *spec,
                              simc_pid_params_t *pid);

/**
 * @brief SIMC PI tuning for integrating-plus-lag process
 *
 * G(s) = k_prime * e^(-theta*s) / (s * (tau*s + 1))
 *
 * Tuning rules:
 *   Kc   = 1 / (k_prime * (tau_c + theta))
 *   tauI = 4 * (tau_c + theta)
 *
 * Note: The lag time constant tau does not directly appear in the SIMC
 * PI tuning for integrating-plus-lag (Skogestad, 2003, p. 302). However,
 * it affects the maximum allowed tau_c for stability.
 *
 * @param model     Integrating-plus-lag model
 * @param spec      Tuning specification
 * @param pid       Output: PI controller parameters
 * @return          0 on success, -1 if model invalid
 */
int simc_tune_pi_integrating_lag(const simc_integ_lag_t *model,
                                  const simc_tuning_spec_t *spec,
                                  simc_pid_params_t *pid);

/**
 * @brief SIMC tuning for pure time delay process
 *
 * G(s) = k * e^(-theta*s)
 *
 * For pure delay, the SIMC method recommends pure integral control:
 *   Kc   = 0 (no proportional action)
 *   tauI = k * (tau_c + theta)
 *
 * This is equivalent to an I-only controller that achieves the desired
 * closed-loop time constant.
 *
 * @param k        Process gain
 * @param theta    Time delay [seconds]
 * @param spec     Tuning specification
 * @param pid      Output: I-only controller parameters
 * @return         0 on success
 */
int simc_tune_pure_delay(double k, double theta,
                          const simc_tuning_spec_t *spec,
                          simc_pid_params_t *pid);

/**
 * @brief SIMC tuning for SOPDT process
 *
 * For SOPDT processes, the SIMC method first reduces to FOPDT using
 * the half-rule, then applies standard FOPDT tuning.
 *
 * Half-rule reduction: theta_eff = theta + tau2/2, tau_eff = tau1 + tau2/2
 *
 * @param model     SOPDT process model
 * @param spec      Tuning specification
 * @param pid       Output: controller parameters
 * @return          0 on success, -1 if model invalid
 *
 * Reference: Skogestad (2003), sec 4.2, Half-Rule
 */
int simc_tune_sopdt(const simc_sopdt_t *model,
                    const simc_tuning_spec_t *spec,
                    simc_pid_params_t *pid);

/* =========================================================================
 * L5: Automatic tau_c Selection
 * ========================================================================= */

/**
 * @brief Recommend tau_c based on process model and desired robustness
 *
 * Skogestad's default: tau_c = theta for "tight" control (Ms ~ 1.6)
 *
 * Alternatives:
 *   - "smooth" : tau_c = 2.0 * theta  (Ms ~ 1.3)
 *   - "fast"   : tau_c = 0.5 * theta  (Ms ~ 2.0, may oscillate)
 *   - "robust" : tau_c = 3.0 * theta  (Ms ~ 1.2)
 *
 * For integrating processes, tau_c is selected relative to delay:
 *   tau_c = theta  (default, Ms ~ 1.7)
 *
 * The chosen tau_c directly maps to a target Ms value through the
 * SIMC robustness relationships (see simc_robustness.h).
 *
 * @param model      FOPDT model
 * @param spec       Tuning spec (tau_c is OUTPUT; ms_target INPUT for selection)
 * @param style      "tight", "smooth", "fast", or "robust"
 * @return           Recommended tau_c [seconds]
 *
 * Complexity: O(1)
 */
double simc_recommend_tau_c(const simc_fopdt_t *model,
                            const simc_tuning_spec_t *spec,
                            const char *style);

/**
 * @brief Compute the minimum stable tau_c for a given process
 *
 * Determines the smallest tau_c that yields closed-loop stability.
 * For FOPDT: tau_c_min = theta * 0.5 (approximate, dependent on tau/theta)
 *
 * @param model     FOPDT model
 * @return          Minimum stable tau_c [seconds]
 */
double simc_min_tau_c(const simc_fopdt_t *model);

/* =========================================================================
 * L3: Setpoint Weighting (2-DOF Control)
 * ========================================================================= */

/**
 * @brief Apply setpoint weighting to reduce overshoot
 *
 * SIMC-tuned PI controllers can produce overshoot (10-30%) due to the
 * proportional kick on setpoint changes. 2-DOF control with beta < 1
 * reduces overshoot by feeding only a fraction of the setpoint change
 * to the proportional term.
 *
 * Skogestad recommendation: beta = 0.5 for moderate overshoot reduction;
 * beta = 0 for no proportional kick (I-only on setpoint).
 *
 * The integral term always sees the full error (y_sp - y), preserving
 * zero steady-state error.
 *
 * @param pid       PID parameters (Kc, tauI, tauD modified in place)
 * @param beta      Setpoint weight on P-term (0..1)
 * @param gamma     Setpoint weight on D-term (0..1, typically 0)
 *
 * Complexity: O(1)
 */
void simc_apply_setpoint_weighting(simc_pid_params_t *pid,
                                    double beta, double gamma);

/**
 * @brief Compute recommended beta for a given overshoot target
 *
 * For SIMC-tuned PI controllers, beta = 1 - target_overshoot approximately.
 * For 10% overshoot target: beta ~ 0.5-0.7
 * For 5% overshoot target:  beta ~ 0.3-0.5
 *
 * @param pid              SIMC-tuned PID parameters
 * @param target_overshoot Desired maximum overshoot (0..1)
 * @return                 Recommended beta value
 */
double simc_recommend_beta(const simc_pid_params_t *pid,
                           double target_overshoot);

#ifdef __cplusplus
}
#endif

#endif /* SIMC_TUNING_H */
