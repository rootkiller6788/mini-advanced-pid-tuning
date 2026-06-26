#ifndef RELAY_DESCRIBING_FUNCTION_H
#define RELAY_DESCRIBING_FUNCTION_H

/**
 * @file    relay_describing_function.h
 * @brief   Describing Function Analysis for Relay Feedback L4/L5
 *
 * The describing function (DF) method approximates the relay nonlinearity
 * by its first-harmonic (fundamental) gain. For a sinusoidal input
 * e(t) = a sin(omega t), the relay output is a square wave whose
 * fundamental component amplitude determines the equivalent gain.
 *
 * Knowledge Mapping:
 *   L4 (Theorems):    Describing function N(a) = 4d/(pi*a), Ku = 4d/(pi*a),
 *                      hysteresis correction, critical point identification
 *   L5 (Algorithms):  DF computation, Nyquist intersection, gain/phase margin
 *
 * References:
 *   Astrom & Hagglund, Automatica 1984; PID Controllers 1995, Ch.2
 *   Gelb & Vander Velde, "Multiple-Input Describing Functions", 1968
 *   Slotine & Li, "Applied Nonlinear Control", 1991, Ch.5
 */

#include <stdbool.h>
#include <stddef.h>
#include "relay_feedback_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L4  Describing Function Core: N(a) for ideal relay
 * ========================================================================= */

/**
 * Compute the describing function N(a) for an ideal symmetric relay.
 *
 * For input e(t) = a sin(omega t), the relay output is:
 *   u(t) = +d  for e > 0
 *   u(t) = -d  for e < 0
 *
 * Fourier series first harmonic: u1(t) = (4d/pi) sin(omega t)
 * Therefore: N(a) = 4d / (pi * a)
 *
 * The critical point on the Nyquist plot is -1/N(a) = -pi*a/(4d),
 * which lies on the negative real axis. The ultimate frequency omega_u
 * is where the process Nyquist curve intersects this point.
 *
 * Reference: Astrom & Hagglund 1995, Eq. (2.29)
 * Complexity: O(1)
 */
double df_ideal_relay(double d, double a);

/**
 * Compute the describing function N(a, epsilon) for a relay with hysteresis.
 *
 * For a relay with hysteresis band epsilon:
 *   Switching occurs at e = +epsilon (off->on) and e = -epsilon (on->off)
 *
 * The describing function gains a phase lag:
 *   N(a) = (4d / (pi * a)) * exp(-j * arcsin(epsilon/a))
 *   |N(a)| = 4d / (pi * a)
 *   arg(N) = -arcsin(epsilon/a)        (phase lag)
 *
 * The describing function is complex-valued because hysteresis introduces
 * phase shift. This allows estimation of both gain and phase margins.
 *
 * Reference: Astrom & Hagglund 1995, Eq. (2.30)
 * Complexity: O(1)
 */
void df_hysteresis_relay(double d, double a, double epsilon,
                         double *magnitude, double *phase_lag_rad);

/**
 * Compute the Describing Function magnitude for an asymmetric relay.
 *
 * For relay with +d_pos, -d_neg (d_pos != d_neg):
 *   |N(a)| = 2*(d_pos + d_neg) / (pi * a)
 *
 * The asymmetry induces a DC component in the output, which can be
 * used to identify the static gain of the process simultaneously.
 *
 * Reference: Shen, Wu & Yu, IECR 1996
 * Complexity: O(1)
 */
double df_asymmetric_relay(double d_pos, double d_neg, double a);

/* =========================================================================
 * L4  Ultimate Gain and Period Estimation
 * ========================================================================= */

/**
 * Estimate Ku (ultimate gain) from relay experiment data using the
 * describing function approximation.
 *
 * Ku = 1 / |G(j omega_u)| = |N(a)|  (for ideal relay at limit cycle)
 * For ideal relay: Ku = 4d / (pi * a)
 * For hysteresis relay: Ku = 4d / (pi * sqrt(a^2 - epsilon^2))
 *
 * This is the fundamental Astrom-Hagglund formula.
 * Reference: Astrom & Hagglund 1984, Eq. (8)
 * Complexity: O(1)
 */
double df_estimate_ku(double d, double a, double epsilon, relay_type_t type);

/**
 * Estimate the phase margin corresponding to a hysteresis-based relay test.
 *
 * When hysteresis epsilon is used, the describing function has phase lag:
 *   phase_margin ≈ arcsin(epsilon / a)   [radians]
 *
 * This allows direct phase margin specification: choose epsilon to achieve
 * the desired phase margin without needing Ku explicitly.
 *
 * Reference: Astrom & Hagglund 1995, Section 2.6
 * Complexity: O(1)
 */
double df_estimate_phase_margin(double epsilon, double a);

/**
 * Compute the exact ultimate frequency omega_u from the measured period Pu.
 *
 * omega_u = 2 * pi / Pu   [rad/s]
 *
 * Complexity: O(1)
 */
double df_ultimate_frequency(double Pu);

/**
 * Convert between Ku/Pu representation and gain/phase margin.
 *
 * Given Ku and Pu from the relay test, and the process model G(s):
 *   GM = Ku / Kp_current   (if Kp_current is known)
 *   PM = estimated from hysteresis or model-based
 *
 * @param Ku             Ultimate gain from relay test
 * @param Pu             Ultimate period from relay test
 * @param Kp_current     Current controller proportional gain (for GM calc)
 * @param gain_margin_db [out] Gain margin in dB
 * @param phase_margin_deg [out] Phase margin in degrees
 *
 * Complexity: O(1)
 */
void df_gain_phase_margins(double Ku, double Pu, double Kp_current,
                           double *gain_margin_db, double *phase_margin_deg);

/* =========================================================================
 * L5  Nyquist Curve Intersection Detection
 * ========================================================================= */

/**
 * Determine whether a given point on the Nyquist curve lies on the
 * negative real axis (the critical point for relay feedback).
 *
 * For the relay feedback to work, the process Nyquist curve G(j omega)
 * must intersect the negative real axis at some frequency omega_u > 0.
 * This function checks a candidate frequency:
 *
 *   Im[G(j omega)] ≈ 0  and  Re[G(j omega)] < 0
 *
 * This is a necessary condition for relay feedback to produce a
 * stable limit cycle.
 *
 * Complexity: O(1)
 */
bool df_is_nyquist_critical_point(double omega,
                                  double G_real, double G_imag,
                                  double imag_tol);

/**
 * Compute the intersection of the describing function -1/N(a) locus
 * with the process Nyquist curve, solving for amplitude a and
 * frequency omega simultaneously.
 *
 * The limit cycle condition:  G(j omega) * N(a) = -1
 *   Re[G] = -1/|N(a)| * cos(arg(N))
 *   Im[G] = -1/|N(a)| * sin(arg(N))
 *
 * For ideal relay (arg(N)=0): Im[G(j omega)] = 0, Re[G] = -pi*a/(4d)
 *
 * Complexity: O(1) per evaluation
 */
bool df_limit_cycle_condition(double G_real, double G_imag,
                              double d, double a, double epsilon,
                              double *residual);

/* =========================================================================
 * L5  Harmonic Balance Approximation
 * ========================================================================= */

/**
 * Compute the first 5 odd harmonics of the relay output square wave.
 *
 * For ideal relay output (square wave of amplitude d, period Pu):
 *   u(t) = (4d/pi) * sum_{k=1,3,5,...} (1/k) * sin(k * omega_u * t)
 *
 * The fundamental (k=1) is the describing function approximation.
 * Higher harmonics (k=3,5,7,9) represent approximation error.
 *
 * The ratio of 3rd harmonic to fundamental = 1/3 ≈ 0.333.
 * If the process attenuates higher harmonics sufficiently (>10:1),
 * the DF approximation is accurate.
 *
 * Complexity: O(1)
 */
void df_harmonic_amplitudes(double d, double harmonics[5]);

/**
 * Check if the describing function approximation is valid for a
 * given process. The condition is:
 *   |G(j*3*omega_u)| / |G(j*omega_u)| < 0.1
 *
 * i.e., the process must attenuate the 3rd harmonic by at least
 * 10x relative to the fundamental.
 *
 * Complexity: O(1)
 */
bool df_approximation_valid(double G_fund_mag, double G_3rd_mag);

/**
 * Estimate the error introduced by the describing function approximation.
 *
 * The DF ignores higher harmonics. The approximation error is bounded by:
 *   error <= (1/3)^2 + (1/5)^2 + (1/7)^2 + ... = pi^2/8 - 1 ≈ 0.234
 *
 * Times the process attenuation at those frequencies.
 *
 * Complexity: O(1)
 */
double df_approximation_error_bound(double G_fund_mag,
                                    const double *G_harm_mags,
                                    int n_harmonics);

/* =========================================================================
 * L5  Advanced Describing Functions
 * ========================================================================= */

/**
 * Compute the describing function for a relay with dead zone.
 *
 * Relay with dead zone delta:
 *   u = +d if e > +delta
 *   u =  0 if -delta <= e <= +delta
 *   u = -d if e < -delta
 *
 * N(a) = (4d / (pi * a)) * sqrt(1 - (delta/a)^2)   for a > delta
 * N(a) = 0                                             for a <= delta
 *
 * Complexity: O(1)
 */
double df_relay_with_deadzone(double d, double delta, double a);

/**
 * Compute the describing function for a saturating relay.
 *
 * Relay output saturates at d_max:
 *   u = min(d_max, +d) if e > 0
 *   u = max(-d_max, -d) if e < 0
 *
 * This is used when the relay amplitude is limited by actuator saturation.
 *
 * Complexity: O(1)
 */
double df_saturating_relay(double d, double d_max, double a);

/**
 * Compute the spread of limit cycle amplitude due to noise.
 *
 * Given measurement noise std sigma, the uncertainty in the estimated
 * amplitude a is:
 *   sigma_a ≈ sigma / sqrt(N_cycles)
 *
 * And uncertainty in Ku:  sigma_Ku ≈ Ku * (sigma_a / a)
 *
 * Complexity: O(1)
 */
void df_uncertainty_propagation(double d, double a, double epsilon,
                                double noise_std, int n_samples,
                                double *sigma_a, double *sigma_Ku);

#ifdef __cplusplus
}
#endif

#endif /* RELAY_DESCRIBING_FUNCTION_H */