/**
 * @file simc_robustness.h
 * @brief Robustness analysis for SIMC-tuned controllers
 *
 * Computes standard robustness margins (gain margin, phase margin, maximum
 * sensitivity Ms, maximum complementary sensitivity Mt) for SIMC-tuned
 * control loops applied to FOPDT processes.
 *
 * Knowledge: L4 Engineering Laws, L5 Algorithms
 * Reference: Astrom & Hagglund (2006), "Advanced PID Control", Ch. 4-5
 */

#ifndef SIMC_ROBUSTNESS_H
#define SIMC_ROBUSTNESS_H

#include "simc_core.h"
#include "simc_model.h"
#include "simc_tuning.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Compute the loop transfer function L(s) = C(s)*G(s) at frequency omega
 *
 * L(j*omega) = C(j*omega) * G(j*omega)
 *
 * For PI controller: C(s) = Kc*(1 + 1/(tauI*s))
 * For PID controller: C(s) = Kc*(1 + 1/(tauI*s) + tauD*s/(1+tf*s))
 *
 * @param pid      PID controller parameters
 * @param model    FOPDT process model
 * @param omega    Frequency [rad/s]
 * @param mag      Output: |L(j*omega)|
 * @param phase    Output: arg(L(j*omega)) [radians]
 *
 * Complexity: O(1)
 */
void simc_loop_tf(const simc_pid_params_t *pid, const simc_fopdt_t *model,
                  double omega, double *mag, double *phase);

/**
 * @brief Compute the sensitivity function S(j*omega) = 1/(1+L(j*omega))
 *
 * S(s) is the closed-loop transfer function from reference/disturbance
 * to error. Its peak Ms = max|S| indicates robustness:
 *   Ms < 1.4 : conservative/robust
 *   Ms ~ 1.6 : standard industrial
 *   Ms > 2.0 : aggressive/poor robustness
 *
 * @param pid      PID controller
 * @param model    FOPDT process
 * @param omega    Frequency [rad/s]
 * @param mag      Output: |S(j*omega)|
 * @param phase    Output: arg(S) [radians]
 */
void simc_sensitivity_tf(const simc_pid_params_t *pid, const simc_fopdt_t *model,
                          double omega, double *mag, double *phase);

/**
 * @brief Compute the complementary sensitivity T(j*omega) = L/(1+L)
 *
 * T(s) is the closed-loop transfer function from reference to output.
 * Its peak Mt indicates closed-loop resonance:
 *   Mt < 1.3 : good damping
 *   Mt > 2.0 : excessive oscillation
 *
 * @param pid      PID controller
 * @param model    FOPDT process
 * @param omega    Frequency [rad/s]
 * @param mag      Output: |T(j*omega)|
 * @param phase    Output: arg(T) [radians]
 */
void simc_complementary_tf(const simc_pid_params_t *pid,
                            const simc_fopdt_t *model,
                            double omega, double *mag, double *phase);

/**
 * @brief Compute maximum sensitivity Ms = max_omega |S(j*omega)|
 *
 * Uses frequency-domain search with golden-section refinement.
 * The search range is centered around the gain crossover frequency.
 *
 * Ms is the primary robustness metric in industrial PID tuning.
 *
 * @param pid      PID controller parameters
 * @param model    FOPDT process model
 * @param n_points Number of frequency grid points for search
 * @return         Maximum sensitivity Ms >= 1.0
 *
 * Complexity: O(n_points)
 * Reference: Astrom & Hagglund (2006), eq. 4.15
 */
double simc_compute_ms(const simc_pid_params_t *pid,
                        const simc_fopdt_t *model, int n_points);

/**
 * @brief Compute maximum complementary sensitivity Mt
 *
 * @param pid      PID controller
 * @param model    FOPDT process
 * @param n_points Frequency grid resolution
 * @return         Mt >= 1.0
 */
double simc_compute_mt(const simc_pid_params_t *pid,
                        const simc_fopdt_t *model, int n_points);

/**
 * @brief Compute gain margin and phase margin
 *
 * Gain Margin (GM): Factor by which gain can increase before instability.
 *   GM[dB] = -20*log10(|L(j*omega_pc)|), where arg(L) = -pi at omega_pc.
 *   GM > 6 dB is typical industrial standard.
 *
 * Phase Margin (PM): Additional phase lag tolerable before instability.
 *   PM = pi + arg(L(j*omega_gc)), where |L| = 1 at omega_gc.
 *   PM > 30 degrees is typical industrial minimum; PM > 45 degrees is good.
 *
 * For FOPDT with SIMC PI tuning, approximate margins:
 *   GM ~ 3-10 dB depending on tau_c
 *   PM ~ 30-60 degrees depending on tau_c
 *
 * @param pid      PID controller
 * @param model    FOPDT process
 * @param gm_db    Output: gain margin [dB]
 * @param pm_deg   Output: phase margin [degrees]
 * @param n_points Search grid resolution
 * @return         0 on success, -1 if margins cannot be computed
 *
 * Complexity: O(n_points * log(n_points))
 */
int simc_compute_margins(const simc_pid_params_t *pid,
                          const simc_fopdt_t *model,
                          double *gm_db, double *pm_deg, int n_points);

/**
 * @brief Compute gain crossover frequency omega_gc (|L|=1)
 *
 * Finds the frequency where the open-loop transfer function magnitude
 * crosses unity (0 dB). This is the bandwidth-determining frequency.
 *
 * @param pid      PID controller
 * @param model    FOPDT process
 * @param n_points Search grid resolution
 * @return         omega_gc [rad/s], or -1 if not found
 */
double simc_gain_crossover_freq(const simc_pid_params_t *pid,
                                 const simc_fopdt_t *model, int n_points);

/**
 * @brief Compute phase crossover frequency omega_pc (arg(L) = -pi)
 *
 * @param pid      PID controller
 * @param model    FOPDT process
 * @param n_points Search resolution
 * @return         omega_pc [rad/s], or -1 if not found
 */
double simc_phase_crossover_freq(const simc_pid_params_t *pid,
                                  const simc_fopdt_t *model, int n_points);

/**
 * @brief Verify that SIMC tuning meets specified Ms constraint
 *
 * Checks: computed Ms <= target Ms (within 5% tolerance)
 * This is a design verification function used after tuning.
 *
 * @param pid             Tuned PID parameters
 * @param model           Process model
 * @param ms_target       Target Ms value
 * @param n_points        Frequency grid for Ms computation
 * @return                1 if constraint satisfied, 0 otherwise
 */
int simc_verify_ms_constraint(const simc_pid_params_t *pid,
                               const simc_fopdt_t *model,
                               double ms_target, int n_points);

/**
 * @brief Analyze sensitivity peak vs tau_c relationship
 *
 * For SIMC-tuned FOPDT PI controllers, Ms ~ f(tau_c/theta, tau/theta).
 * This function computes Ms for a range of tau_c values to characterize
 * the performance-robustness trade-off.
 *
 * @param model       Process model
 * @param tau_c_ratio Array of tau_c/theta ratios [m]
 * @param ms          Output: Ms values for each tau_c [m]
 * @param m           Number of tau_c values to evaluate
 *
 * Complexity: O(m * n_points_per_eval)
 */
void simc_ms_vs_tauc(const simc_fopdt_t *model,
                      const double *tau_c_ratio, double *ms, int m);

/**
 * @brief Compute the delay margin (maximum additional delay before instability)
 *
 * For a given controller and process, the delay margin is the additional
 * time delay dT that can be added before the closed loop becomes unstable.
 *
 * dT_max = PM / omega_gc  (where PM is in radians)
 *
 * @param pid      PID controller
 * @param model    FOPDT process
 * @param n_points Search resolution
 * @return         Delay margin [seconds]
 *
 * Complexity: O(n_points)
 */
double simc_delay_margin(const simc_pid_params_t *pid,
                          const simc_fopdt_t *model, int n_points);

/**
 * @brief SIMC robustness design: adjust tau_c to meet target Ms
 *
 * Iteratively adjusts tau_c until the computed Ms matches the target.
 * Uses bisection on tau_c with a small number of iterations.
 *
 * @param model       Process model
 * @param pid         Output: tuned PID parameters (tau_c adjusted)
 * @param ms_target   Desired maximum sensitivity (e.g., 1.6)
 * @param n_points    Frequency grid for Ms computation
 * @return            0 on success, -1 if target cannot be met
 */
int simc_design_for_ms(const simc_fopdt_t *model,
                        simc_pid_params_t *pid,
                        double ms_target, int n_points);

#ifdef __cplusplus
}
#endif

#endif /* SIMC_ROBUSTNESS_H */
