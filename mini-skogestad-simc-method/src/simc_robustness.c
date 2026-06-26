/**
 * @file simc_robustness.c
 * @brief Robustness analysis for SIMC-tuned PID controllers
 *
 * Computes frequency-domain robustness metrics including maximum
 * sensitivity (Ms), complementary sensitivity (Mt), gain margin,
 * phase margin, and delay margin.
 *
 * Knowledge: L4 Engineering Laws, L5 Algorithms
 * Reference: Astrom & Hagglund (2006), "Advanced PID Control", Ch. 4-5
 */

#include "simc_robustness.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>

/* =========================================================================
 * Helper: PI Controller frequency response
 *
 * C_PI(j*omega) = Kc * (1 + 1/(j*omega*tauI))
 *                = Kc + Kc/(j*omega*tauI)
 *
 * Magnitude: |C| = Kc * sqrt(1 + 1/(omega*tauI)^2)
 * Phase:     arg(C) = -atan2(1, omega*tauI) = -atan(1/(omega*tauI))
 *
 * For very low frequencies (omega -> 0): |C| -> inf (integral action)
 * For very high frequencies (omega -> inf): |C| -> Kc (proportional action)
 * ========================================================================= */

static void pi_freq_response(double kc, double ti, double omega,
                              double *mag, double *phase)
{
    if (ti <= 0.0 || omega <= 0.0) {
        *mag   = (omega <= 0.0) ? INFINITY : kc;
        *phase = -M_PI / 2.0;
        return;
    }

    double om_ti = omega * ti;
    double real_part = kc;
    double imag_part = -kc / om_ti;

    *mag   = sqrt(real_part * real_part + imag_part * imag_part);
    *phase = atan2(imag_part, real_part);
}

/* =========================================================================
 * Helper: PID Controller frequency response (ideal form, with D-filter)
 *
 * C_PID(s) = Kc * (1 + 1/(tauI*s) + tauD*s / (1 + tf*s))
 *
 * The derivative filter (time constant tf) is essential for practical
 * implementation. Without it, the high-frequency gain of PID would
 * be infinite, amplifying sensor noise.
 *
 * With filter, as omega -> inf:
 *   |C| -> Kc * tauD / tf = Kc * N  (where N = tauD/tf = filter factor)
 *
 * This finite high-frequency gain limits noise amplification.
 * ========================================================================= */

static void pid_freq_response(double kc, double ti, double td, double tf,
                               double omega, double *mag, double *phase)
{
    if (omega <= 0.0) {
        *mag   = INFINITY;  /* Integral action at DC */
        *phase = -M_PI / 2.0;
        return;
    }

    /* PI part */
    double pi_real = kc;
    double pi_imag = -kc / (omega * ti);

    /* Filtered derivative part: D(s) = td*s / (1 + tf*s)
     * D(j*omega) = j*omega*td / (1 + j*omega*tf)
     *             = j*omega*td*(1 - j*omega*tf) / (1 + (omega*tf)^2)
     *             = (omega^2*td*tf + j*omega*td) / (1 + (omega*tf)^2)
     */
    double denom_f = 1.0 + (omega * tf) * (omega * tf);
    double d_real = kc * (omega * omega * td * tf) / denom_f;
    double d_imag = kc * omega * td / denom_f;

    double total_real = pi_real + d_real;
    double total_imag = pi_imag + d_imag;

    *mag   = sqrt(total_real * total_real + total_imag * total_imag);
    *phase = atan2(total_imag, total_real);
}

/* =========================================================================
 * L4: Loop Transfer Function L(s) = C(s) * G(s)
 * ========================================================================= */

void simc_loop_tf(const simc_pid_params_t *pid, const simc_fopdt_t *model,
                  double omega, double *mag, double *phase)
{
    if (pid == NULL || model == NULL || mag == NULL || phase == NULL) {
        return;
    }

    /* Controller frequency response */
    double c_mag, c_phase;
    if (pid->td > 0.0) {
        pid_freq_response(pid->kc, pid->ti, pid->td, pid->tf, omega,
                          &c_mag, &c_phase);
    } else {
        pi_freq_response(pid->kc, pid->ti, omega, &c_mag, &c_phase);
    }

    /* Process frequency response */
    double g_mag, g_phase;
    simc_fopdt_freq_response(model, omega, &g_mag, &g_phase);

    /* L = C * G => |L| = |C|*|G|, arg(L) = arg(C) + arg(G) */
    *mag   = c_mag * g_mag;
    *phase = c_phase + g_phase;
}

/* =========================================================================
 * L4: Sensitivity Function S(s) = 1 / (1 + L(s))
 *
 * S(j*omega) = 1 / (1 + L(j*omega))
 *
 * Let L = |L| * e^(j*phi). Then:
 *   |S| = 1 / sqrt(1 + 2*|L|*cos(phi) + |L|^2)
 *   arg(S) = -atan2(|L|*sin(phi), 1 + |L|*cos(phi))
 *
 * For |L| >> 1 (low frequencies, within bandwidth): |S| -> 0 (good tracking)
 * For |L| << 1 (high frequencies): |S| -> 1 (no feedback benefit)
 * At the peak Ms: d|S|/d_omega = 0
 *
 * The peak Ms typically occurs where arg(L) ~ -pi + PM_s, near the
 * gain crossover frequency.
 * ========================================================================= */

void simc_sensitivity_tf(const simc_pid_params_t *pid, const simc_fopdt_t *model,
                          double omega, double *mag, double *phase)
{
    double l_mag, l_phase;
    simc_loop_tf(pid, model, omega, &l_mag, &l_phase);

    double real = 1.0 + l_mag * cos(l_phase);
    double imag = l_mag * sin(l_phase);
    double denom = real * real + imag * imag;

    if (denom < 1e-15) {
        *mag   = INFINITY;
        *phase = 0.0;
        return;
    }

    *mag   = 1.0 / sqrt(denom);
    *phase = -atan2(imag, real);
}

/* =========================================================================
 * L4: Complementary Sensitivity T(s) = L(s) / (1 + L(s))
 * ========================================================================= */

void simc_complementary_tf(const simc_pid_params_t *pid,
                            const simc_fopdt_t *model,
                            double omega, double *mag, double *phase)
{
    double l_mag, l_phase;
    simc_loop_tf(pid, model, omega, &l_mag, &l_phase);

    double real = 1.0 + l_mag * cos(l_phase);
    double imag = l_mag * sin(l_phase);
    double denom = real * real + imag * imag;

    if (denom < 1e-15) {
        *mag   = 1.0;
        *phase = 0.0;
        return;
    }

    /* T = L/(1+L) = |L|*e^(j*phi) / (1 + |L|*e^(j*phi))
     * |T| = |L| / sqrt(1 + 2*|L|*cos(phi) + |L|^2) */
    *mag   = l_mag / sqrt(denom);
    *phase = l_phase - atan2(imag, real);
}

/* =========================================================================
 * L4: Maximum Sensitivity Ms Computation
 *
 * Ms = max_omega |S(j*omega)|
 *
 * For stable processes, Ms >= 1. For unstable processes, the
 * Bode sensitivity integral imposes a waterbed effect:
 *   integral_0^inf log|S(j*omega)| d_omega = sum(pi * Re(p_i))
 * where p_i are the RHP poles of the loop.
 *
 * Algorithm: Dense frequency grid search followed by local refinement.
 * The search range is [omega_gc / 10, omega_gc * 10], centered at the
 * gain crossover frequency where Ms is typically maximized.
 *
 * Golden-section refinement is used to locate the precise peak when
 * the grid search identifies a candidate interval.
 *
 * Reference: Astrom & Hagglund (2006), eq. 4.15, Fig. 4.7
 * ========================================================================= */

double simc_compute_ms(const simc_pid_params_t *pid,
                        const simc_fopdt_t *model, int n_points)
{
    if (pid == NULL || model == NULL) return 1.0;
    if (n_points < 50) n_points = 50;

    /* Determine search range around gain crossover */
    double omega_gc = simc_gain_crossover_freq(pid, model, n_points);
    if (omega_gc <= 0.0) {
        omega_gc = 1.0 / (model->tau + model->theta);
        if (omega_gc < 0.001) omega_gc = 0.001;
    }

    double omega_min = omega_gc * 0.01;
    double omega_max = omega_gc * 100.0;
    if (omega_min < 1e-6) omega_min = 1e-6;

    double max_s = 1.0;
    double best_omega = omega_gc;
    int i;

    /* Logarithmic frequency sweep */
    double log_min = log10(omega_min);
    double log_max = log10(omega_max);
    double d_log = (log_max - log_min) / (double)(n_points - 1);

    for (i = 0; i < n_points; i++) {
        double omega = pow(10.0, log_min + d_log * i);
        double s_mag, s_phase;
        simc_sensitivity_tf(pid, model, omega, &s_mag, &s_phase);

        if (s_mag > max_s) {
            max_s = s_mag;
            best_omega = omega;
        }
    }

    /* Local refinement using golden-section search around best_omega */
    double lo = best_omega * 0.5;
    double hi = best_omega * 2.0;
    double phi = (sqrt(5.0) - 1.0) / 2.0; /* Golden ratio */

    for (i = 0; i < 30; i++) {
        double c = hi - phi * (hi - lo);
        double d = lo + phi * (hi - lo);

        double sc_mag, sc_phase, sd_mag, sd_phase;
        simc_sensitivity_tf(pid, model, c, &sc_mag, &sc_phase);
        simc_sensitivity_tf(pid, model, d, &sd_mag, &sd_phase);

        if (sc_mag > sd_mag) {
            hi = d;
        } else {
            lo = c;
        }

        if ((hi - lo) < 1e-8 * best_omega) break;
    }

    double s_final_mag, s_final_phase;
    double mid = (lo + hi) / 2.0;
    simc_sensitivity_tf(pid, model, mid, &s_final_mag, &s_final_phase);

    if (s_final_mag > max_s) max_s = s_final_mag;
    if (max_s < 1.0) max_s = 1.0;

    return max_s;
}

/* =========================================================================
 * L4: Maximum Complementary Sensitivity Mt
 * ========================================================================= */

double simc_compute_mt(const simc_pid_params_t *pid,
                        const simc_fopdt_t *model, int n_points)
{
    if (pid == NULL || model == NULL) return 1.0;
    if (n_points < 50) n_points = 50;

    double omega_gc = simc_gain_crossover_freq(pid, model, n_points);
    if (omega_gc <= 0.0) {
        omega_gc = 1.0 / (model->tau + model->theta);
    }

    double omega_min = omega_gc * 0.01;
    double omega_max = omega_gc * 100.0;
    if (omega_min < 1e-6) omega_min = 1e-6;

    double max_t = 0.0;
    int i;
    double log_min = log10(omega_min);
    double log_max = log10(omega_max);
    double d_log = (log_max - log_min) / (double)(n_points - 1);

    for (i = 0; i < n_points; i++) {
        double omega = pow(10.0, log_min + d_log * i);
        double t_mag, t_phase;
        simc_complementary_tf(pid, model, omega, &t_mag, &t_phase);

        if (t_mag > max_t) {
            max_t = t_mag;
        }
    }

    return max_t;
}

/* =========================================================================
 * L4: Gain and Phase Margins
 *
 * Gain Margin (GM): The factor by which the loop gain can be increased
 * before reaching the instability boundary.
 *
 *   Find omega_pc where arg(L(j*omega_pc)) = -pi.
 *   GM = 1 / |L(j*omega_pc)|  (linear)
 *   GM_dB = -20 * log10(|L(j*omega_pc)|)
 *
 * Phase Margin (PM): The additional phase lag that can be tolerated
 * before instability.
 *
 *   Find omega_gc where |L(j*omega_gc)| = 1.
 *   PM = pi + arg(L(j*omega_gc))  [radians]
 *   PM_deg = PM * 180 / pi
 *
 * For typical industrial loops:
 *   GM > 6 dB (factor 2) is standard
 *   PM > 30 degrees minimum; PM > 45 degrees is recommended
 *
 * Algorithm:
 *   1. Find omega_gc by scanning |L| and interpolating zero-crossing
 *      of |L| - 1 in log space.
 *   2. Find omega_pc by scanning arg(L) and interpolating zero-crossing
 *      of arg(L) + pi.
 *   3. Compute GM and PM from the loop TF at these frequencies.
 *
 * Reference: Astrom & Hagglund (2006), sec 4.3
 * ========================================================================= */

int simc_compute_margins(const simc_pid_params_t *pid,
                          const simc_fopdt_t *model,
                          double *gm_db, double *pm_deg, int n_points)
{
    if (pid == NULL || model == NULL || gm_db == NULL || pm_deg == NULL) {
        return -1;
    }
    if (n_points < 100) n_points = 100;

    /* ===== Gain Margin ===== */
    double omega_pc = simc_phase_crossover_freq(pid, model, n_points);
    if (omega_pc > 0.0) {
        double l_mag, l_phase;
        simc_loop_tf(pid, model, omega_pc, &l_mag, &l_phase);
        if (l_mag > 1e-15) {
            *gm_db = -20.0 * log10(l_mag);
        } else {
            *gm_db = INFINITY; /* Infinite gain margin */
        }
    } else {
        *gm_db = INFINITY; /* No phase crossover found -> stable for all gains */
    }

    /* ===== Phase Margin ===== */
    double omega_gc = simc_gain_crossover_freq(pid, model, n_points);
    if (omega_gc > 0.0) {
        double l_mag, l_phase;
        simc_loop_tf(pid, model, omega_gc, &l_mag, &l_phase);
        *pm_deg = (M_PI + l_phase) * 180.0 / M_PI;
    } else {
        *pm_deg = 90.0; /* No crossover -> large phase margin */
    }

    return 0;
}

/* =========================================================================
 * L4: Gain Crossover Frequency
 *
 * Find omega where |L(j*omega)| = 1.
 * Uses logarithmic search with linear interpolation of log(|L|).
 *
 * If no crossover is found (|L| > 1 for all omega or |L| < 1 for all omega),
 * returns -1 to indicate no crossover.
 * ========================================================================= */

double simc_gain_crossover_freq(const simc_pid_params_t *pid,
                                 const simc_fopdt_t *model, int n_points)
{
    if (pid == NULL || model == NULL) return -1.0;
    if (n_points < 50) n_points = 50;

    double omega_min = 1e-4;
    double omega_max = 1e4;
    double log_min = log10(omega_min);
    double log_max = log10(omega_max);
    double d_log = (log_max - log_min) / (double)(n_points - 1);

    int i;
    double prev_mag = -1.0;
    double prev_omega = omega_min;

    for (i = 0; i < n_points; i++) {
        double omega = pow(10.0, log_min + d_log * i);
        double l_mag, l_phase;
        simc_loop_tf(pid, model, omega, &l_mag, &l_phase);

        if (i > 0) {
            /* Check for crossover: |L| - 1 changes sign */
            if ((prev_mag - 1.0) * (l_mag - 1.0) <= 0.0 && prev_mag > 0.0) {
                /* Linear interpolation of log(|L|) vs log(omega) */
                double log_prev = log10(prev_mag);
                double log_curr = log10(l_mag);
                double log_om_prev = log10(prev_omega);
                double log_om_curr = log10(omega);

                if (fabs(log_curr - log_prev) > 1e-15) {
                    double frac = (0.0 - log_prev) / (log_curr - log_prev);
                    double log_om_gc = log_om_prev + frac * (log_om_curr - log_om_prev);
                    return pow(10.0, log_om_gc);
                }
                return (prev_omega + omega) / 2.0;
            }
        }

        prev_mag = l_mag;
        prev_omega = omega;
    }

    return -1.0; /* No crossover found */
}

/* =========================================================================
 * L4: Phase Crossover Frequency
 *
 * Find omega where arg(L(j*omega)) = -pi.
 * Phase is wrapped; we search for the crossover from > -pi to < -pi.
 * ========================================================================= */

double simc_phase_crossover_freq(const simc_pid_params_t *pid,
                                  const simc_fopdt_t *model, int n_points)
{
    if (pid == NULL || model == NULL) return -1.0;
    if (n_points < 100) n_points = 100;

    double omega_min = 1e-4;
    double omega_max = 1e4;
    double log_min = log10(omega_min);
    double log_max = log10(omega_max);
    double d_log = (log_max - log_min) / (double)(n_points - 1);

    int i;
    double prev_phase = 0.0;
    double prev_omega = omega_min;
    int initialized = 0;

    for (i = 0; i < n_points; i++) {
        double omega = pow(10.0, log_min + d_log * i);
        double l_mag, l_phase;
        simc_loop_tf(pid, model, omega, &l_mag, &l_phase);

        if (!initialized) {
            prev_phase = l_phase;
            prev_omega = omega;
            initialized = 1;
            continue;
        }

        /* Check for -pi crossing: phase goes from > -pi to < -pi */
        if (prev_phase >= -M_PI && l_phase <= -M_PI) {
            /* Linear interpolation */
            if (fabs(prev_phase - l_phase) > 1e-15) {
                double frac = (prev_phase + M_PI) / (prev_phase - l_phase);
                return prev_omega + frac * (omega - prev_omega);
            }
            return (prev_omega + omega) / 2.0;
        }

        prev_phase = l_phase;
        prev_omega = omega;
    }

    return -1.0; /* No phase crossover: loop phase never reaches -pi */
}

/* =========================================================================
 * L4: Ms Constraint Verification
 * ========================================================================= */

int simc_verify_ms_constraint(const simc_pid_params_t *pid,
                               const simc_fopdt_t *model,
                               double ms_target, int n_points)
{
    if (pid == NULL || model == NULL) return 0;

    double ms_actual = simc_compute_ms(pid, model, n_points);

    /* Allow 5% tolerance */
    return (ms_actual <= ms_target * 1.05) ? 1 : 0;
}

/* =========================================================================
 * L4: Ms vs tau_c Trade-off Analysis
 *
 * For SIMC tuning, Ms decreases as tau_c increases. This function
 * quantifies the performance-robustness trade-off by computing
 * Ms for a range of tau_c values.
 *
 * Typical shape: Ms ~ 1 + A * exp(-B * tau_c / theta)
 * where A and B depend on tau/theta ratio.
 * ========================================================================= */

void simc_ms_vs_tauc(const simc_fopdt_t *model,
                      const double *tau_c_ratio, double *ms, int m)
{
    if (model == NULL || tau_c_ratio == NULL || ms == NULL) return;

    int j;
    for (j = 0; j < m; j++) {
        double tau_c = model->theta * tau_c_ratio[j];
        if (tau_c < 0.01) tau_c = 0.01;

        simc_tuning_spec_t spec;
        spec.tau_c          = tau_c;
        spec.ms_target      = 0.0;
        spec.use_derivative = 0;
        spec.n_filter       = 10.0;

        simc_pid_params_t pid;
        if (simc_tune_pi_fopdt(model, &spec, &pid) == 0) {
            ms[j] = simc_compute_ms(&pid, model, 200);
        } else {
            ms[j] = INFINITY;
        }
    }
}

/* =========================================================================
 * L4: Delay Margin
 *
 * The delay margin dT_max is the additional time delay that can be
 * added before the closed loop becomes unstable.
 *
 * For a PI-controlled FOPDT loop with phase margin PM:
 *   dT_max = PM / omega_gc
 *
 * where PM is in radians and omega_gc is the gain crossover frequency
 * in rad/s. This follows from the fact that the extra delay adds
 * -omega * dT phase lag without changing the magnitude.
 *
 * At the stability boundary: omega_gc * dT_max = PM
 * => dT_max = PM / omega_gc
 * ========================================================================= */

double simc_delay_margin(const simc_pid_params_t *pid,
                          const simc_fopdt_t *model, int n_points)
{
    if (pid == NULL || model == NULL) return 0.0;

    double omega_gc = simc_gain_crossover_freq(pid, model, n_points);
    if (omega_gc <= 0.0) return INFINITY;

    double l_mag, l_phase;
    simc_loop_tf(pid, model, omega_gc, &l_mag, &l_phase);

    double pm_rad = M_PI + l_phase; /* Phase margin in radians */
    if (pm_rad <= 0.0) return 0.0;

    return pm_rad / omega_gc;
}

/* =========================================================================
 * L5: Robustness Design — Adjust tau_c for Target Ms
 *
 * Uses bisection to find the tau_c that achieves the target Ms.
 * Since Ms decreases monotonically with increasing tau_c, bisection
 * is guaranteed to converge for any target Ms >= 1.
 *
 * Algorithm:
 *   1. Set tau_c_low = 0.1*theta, tau_c_high = 10*theta
 *   2. Compute Ms for both bounds
 *   3. If target Ms not within bounds, expand bounds
 *   4. Bisect until (tau_c_high - tau_c_low) / theta < tolerance
 *   5. Re-tune with final tau_c
 *
 * Reference: Skogestad (2003), sec 7 (robustness considerations)
 * ========================================================================= */

int simc_design_for_ms(const simc_fopdt_t *model,
                        simc_pid_params_t *pid,
                        double ms_target, int n_points)
{
    if (model == NULL || pid == NULL) return -1;
    if (ms_target < 1.0) ms_target = 1.0;

    double theta = model->theta;
    if (theta <= 0.0) theta = 0.1;

    double tc_low  = theta * 0.05;
    double tc_high = theta * 20.0;
    double lambda_tol = 1e-3 * theta;

    int iter;
    for (iter = 0; iter < 50; iter++) {
        double tc_mid = (tc_low + tc_high) / 2.0;

        simc_tuning_spec_t spec;
        spec.tau_c          = tc_mid;
        spec.ms_target      = 0.0;
        spec.use_derivative = 0;
        spec.n_filter       = 10.0;

        simc_pid_params_t pid_test;
        if (simc_tune_pi_fopdt(model, &spec, &pid_test) != 0) {
            return -1;
        }

        double ms = simc_compute_ms(&pid_test, model, n_points);

        if (ms > ms_target) {
            tc_low = tc_mid;  /* Need larger tau_c (more robust) */
        } else {
            tc_high = tc_mid; /* Could use smaller tau_c (faster) */
        }

        if ((tc_high - tc_low) < lambda_tol) break;
    }

    /* Final tuning with converged tau_c */
    double tc_final = (tc_low + tc_high) / 2.0;
    simc_tuning_spec_t spec;
    spec.tau_c          = tc_final;
    spec.ms_target      = ms_target;
    spec.use_derivative = 0;
    spec.n_filter       = 10.0;

    return simc_tune_fopdt(model, &spec, pid);
}
