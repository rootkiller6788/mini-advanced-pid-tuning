/**
 * @file simc_model_reduction.h
 * @brief Skogestad half-rule for process model reduction
 *
 * The half-rule (Skogestad, 2003) is a systematic method to reduce
 * higher-order process models to FOPDT or SOPDT form for SIMC tuning.
 * It is based on the observation that the effective delay of a process
 * can be approximated by summing the original delay plus half of the
 * smaller time constants and half of the inverse-response time constants.
 *
 * Half-rule statement:
 *   Let G(s) = k * prod(1+T_i0*s) * e^(-theta0*s) /
 *              [ prod(1+tau_i0*s) * prod(1+zeta_j*s/omega_n + s^2/omega_n^2) ]
 *
 *   The effective FOPDT model is k * e^(-theta*s) / (tau*s + 1) where:
 *     tau   = tau_10 + tau_20/2  (largest neglected time constant)
 *     theta = theta0 + tau_20/2 + sum(tau_i0/2, i>=3)
 *            + sum(T_i0, inverse response) + sum(2*zeta_j/omega_n)
 *            + h/2 (sampling, if digital)
 *
 * In words: The effective delay theta equals the original delay plus
 *           half of the second-largest time constant plus all smaller
 *           (neglected) time constants plus all inverse-response terms.
 *
 * Knowledge: L5 Algorithms, L4 Engineering Laws
 * Reference: Skogestad (2003), J. Process Control, 13(4), 291-309, sec 4
 */

#ifndef SIMC_MODEL_REDUCTION_H
#define SIMC_MODEL_REDUCTION_H

#include "simc_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Apply half-rule to reduce arbitrary lag series to FOPDT
 *
 * Given N first-order lags in series:
 *   G(s) = k * e^(-theta0*s) / prod_i^N (tau_i * s + 1)
 *
 * The half-rule FOPDT approximation:
 *   tau_eff   = tau_1 + tau_2/2  (dominant + half of second-largest)
 *   theta_eff = theta0 + tau_2/2 + sum(tau_i, i=3..N)
 *
 * where tau_1 >= tau_2 >= ... >= tau_N (sorted descending).
 *
 * @param lags      Array of N time constants [seconds], sorted descending
 * @param n_lags    Number of lag terms N
 * @param theta0    Original time delay [seconds]
 * @param k         Process gain
 * @param fopdt     Output: reduced FOPDT model
 *
 * Complexity: O(1) (assumes pre-sorted input)
 * Reference: Skogestad (2003), eq. 13-14
 */
void simc_half_rule_lag_series(const double *lags, int n_lags,
                                double theta0, double k,
                                simc_fopdt_t *fopdt);

/**
 * @brief Apply half-rule for SOPDT reduction to FOPDT
 *
 * For G(s) = k * e^(-theta*s) / ((tau1*s+1)*(tau2*s+1)):
 *   tau_eff   = tau1 + tau2/2
 *   theta_eff = theta + tau2/2
 *
 * @param sopdt    Input: SOPDT model
 * @param fopdt    Output: reduced FOPDT model
 */
void simc_half_rule_sopdt_to_fopdt(const simc_sopdt_t *sopdt,
                                    simc_fopdt_t *fopdt);

/**
 * @brief Apply half-rule considering inverse response
 *
 * Inverse response (non-minimum phase) is characterized by RHP zeros
 * of the form (1 - T_inv * s). The half-rule adds the time constant
 * of the inverse response directly to the effective delay.
 *
 * For G(s) with inverse response time constant T_inv:
 *   theta_eff = theta0 + T_inv + [standard half-rule contributions]
 *
 * @param lags         Sorted time constants of stable poles
 * @param n_lags       Number of lag terms
 * @param inv_response Array of inverse response time constants
 * @param n_inv        Number of inverse response terms
 * @param theta0       Original time delay
 * @param k            Process gain
 * @param fopdt        Output: reduced FOPDT model
 */
void simc_half_rule_with_inverse(const double *lags, int n_lags,
                                  const double *inv_response, int n_inv,
                                  double theta0, double k,
                                  simc_fopdt_t *fopdt);

/**
 * @brief Reduce general high-order model to FOPDT using half-rule
 *
 * Accepts a general process description with:
 *   - Multiple first-order lags (negative real poles)
 *   - Inverse response terms (RHP zeros)
 *   - Second-order underdamped terms (complex poles)
 *   - Pure time delay
 *
 * and applies the full half-rule to obtain an FOPDT approximation.
 *
 * @param lags              Array of first-order lag time constants (n_lags)
 * @param n_lags            Number of lag terms
 * @param inv_response      Array of inverse response time constants (n_inv)
 * @param n_inv             Number of inverse response terms
 * @param damping_ratios    Array of damping ratios for complex poles (n_2nd)
 * @param natural_freqs     Array of natural frequencies for complex poles (n_2nd)
 * @param n_2nd             Number of second-order underdamped terms
 * @param theta0            Original pure time delay [seconds]
 * @param k                 Process gain
 * @param fopdt             Output: FOPDT approximation
 *
 * Complexity: O(n_lags + n_inv + n_2nd)
 */
void simc_half_rule_full(const double *lags, int n_lags,
                          const double *inv_response, int n_inv,
                          const double *damping_ratios,
                          const double *natural_freqs, int n_2nd,
                          double theta0, double k,
                          simc_fopdt_t *fopdt);

/**
 * @brief Validate that half-rule reduction preserves key properties
 *
 * Checks:
 *   1. tau_eff > 0 (stable dominant pole preserved)
 *   2. theta_eff >= 0 (non-negative delay)
 *   3. tau_eff/(tau_eff + theta_eff) within 20% of original "slowness"
 *
 * @param original_dominant_tau  Dominant time constant of original model
 * @param reduced                Reduced FOPDT model
 * @return                       0 if reduction is valid, -1 if suspect
 */
int simc_validate_model_reduction(double original_dominant_tau,
                                   const simc_fopdt_t *reduced);

/**
 * @brief Compute effective delay using frequency-domain fitting
 *
 * Alternative to the half-rule: find theta that best matches the
 * phase response of the original model at the crossover frequency.
 *
 * @param original_tf       Function pointer to compute original |G| and arg(G)
 * @param omega_min         Minimum frequency for fitting [rad/s]
 * @param omega_max         Maximum frequency for fitting [rad/s]
 * @param n_freq            Number of frequency points
 * @param k                 Known process gain
 * @param fopdt             Output: FOPDT model with fitted tau, theta
 * @return                  0 on success, -1 on error
 *
 * Complexity: O(n_freq * cost_of(original_tf))
 */
int simc_fit_fopdt_freq(double (*original_tf)(double omega,
                          double *mag, double *phase, void *user),
                          void *user, double omega_min, double omega_max,
                          int n_freq, double k, simc_fopdt_t *fopdt);

/**
 * @brief Approximate integrating process FOPDT for near-integrating processes
 *
 * When tau is very large compared to the time scale of interest,
 * the FOPDT behaves like an integrating process:
 *   G(s) ~ k_prime * e^(-theta*s) / s  where k_prime = k / tau
 *
 * This function converts and validates this approximation.
 *
 * @param fopdt    FOPDT model with large tau
 * @param integ    Output: integrating process approximation
 */
void simc_fopdt_to_integrating(const simc_fopdt_t *fopdt,
                                simc_integ_t *integ);

#ifdef __cplusplus
}
#endif

#endif /* SIMC_MODEL_REDUCTION_H */
