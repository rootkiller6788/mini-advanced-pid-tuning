/**
 * @file lambda_analysis.c
 * @brief Robustness Analysis and Frequency Domain Methods
 *
 * Implements frequency response computation, stability margin
 * analysis, sensitivity functions, Nyquist analysis, and
 * closed-loop simulation for lambda-tuned controllers.
 *
 * Knowledge Levels: L4 Engineering Laws, L5 Algorithms,
 *                   L6 Canonical Problems, L8 Advanced Topics
 */

#include "lambda_analysis.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/*===========================================================================
 * L4/L5: Frequency Response Functions
 *===========================================================================*/

void lambda_fopdt_freq_response(const fopdt_model_t *model,
                                 double omega, freq_point_t *fp)
{
    /* L4: FOPDT frequency response.
     *
     * G(j*omega) = K * exp(-j*omega*L) / (j*omega*T + 1)
     *
     * Magnitude: |G| = K / sqrt(1 + (omega*T)^2)
     * Phase: angle(G) = -omega*L - atan(omega*T)
     *
     * Real part: K * (cos(omega*L) - omega*T*sin(omega*L)) / (1 + (omega*T)^2)
     * Imag part: -K * (sin(omega*L) + omega*T*cos(omega*L)) / (1 + (omega*T)^2)
     *
     * Derivation:
     *   G(jw) = K * (cos(wL) - j*sin(wL)) / (jwT + 1)
     *         = K * (cos(wL) - j*sin(wL)) * (1 - jwT) / (1 + (wT)^2)
     *         = K * [(cos(wL)-wT*sin(wL)) + j*(-sin(wL)-wT*cos(wL))] / (1+(wT)^2)
     */
    if (!model || !fp) return;

    double wT = omega * model->T;
    double wL = omega * model->L;
    double denom = 1.0 + wT * wT;

    double cos_wL = cos(wL);
    double sin_wL = sin(wL);

    fp->omega = omega;
    fp->real = model->K * (cos_wL - wT * sin_wL) / denom;
    fp->imag = model->K * (-sin_wL - wT * cos_wL) / denom;
    fp->magnitude = model->K / sqrt(denom);
    fp->phase_deg = atan2(fp->imag, fp->real) * 180.0 / M_PI;
}

void lambda_pi_freq_response(double Kc, double Ti, double omega,
                              freq_point_t *fp)
{
    /* L4: PI controller frequency response.
     *
     * C(j*omega) = Kc * (1 + 1/(j*omega*Ti))
     *            = Kc * (1 - j/(omega*Ti))
     *
     * Magnitude: |C| = Kc * sqrt(1 + 1/(omega*Ti)^2)
     * Phase: angle(C) = -atan(1/(omega*Ti))
     */
    if (!fp) return;

    fp->omega = omega;
    double wTi = omega * Ti;
    fp->real = Kc;
    fp->imag = -Kc / wTi;
    fp->magnitude = Kc * sqrt(1.0 + 1.0 / (wTi * wTi));
    fp->phase_deg = atan2(fp->imag, fp->real) * 180.0 / M_PI;
}

void lambda_pid_freq_response(double Kc, double Ti, double Td,
                               double omega, freq_point_t *fp)
{
    /* L4: PID controller frequency response.
     *
     * C(j*omega) = Kc * (1 + 1/(j*omega*Ti) + j*omega*Td)
     *            = Kc * (1 + j*(omega*Td - 1/(omega*Ti)))
     *
     * Magnitude: |C| = Kc * sqrt(1 + (omega*Td - 1/(omega*Ti))^2)
     * Phase: angle(C) = atan(omega*Td - 1/(omega*Ti))
     */
    if (!fp) return;

    fp->omega = omega;
    double wTi = omega * Ti;
    double wTd = omega * Td;
    fp->real = Kc;
    fp->imag = Kc * (wTd - 1.0 / wTi);
    fp->magnitude = Kc * sqrt(1.0 + fp->imag * fp->imag / (Kc * Kc));
    fp->phase_deg = atan2(fp->imag, fp->real) * 180.0 / M_PI;
}

void lambda_loop_freq_response(const fopdt_model_t *model,
                                double Kc, double Ti,
                                double omega, freq_point_t *fp)
{
    /* L4: Loop transfer function L(jw) = G(jw) * C(jw).
     *
     * Multiplication in frequency domain:
     *   |L| = |G| * |C|
     *   angle(L) = angle(G) + angle(C)
     */
    if (!model || !fp) return;

    freq_point_t G_fp, C_fp;
    lambda_fopdt_freq_response(model, omega, &G_fp);
    lambda_pi_freq_response(Kc, Ti, omega, &C_fp);

    fp->omega = omega;
    fp->magnitude = G_fp.magnitude * C_fp.magnitude;
    fp->phase_deg = G_fp.phase_deg + C_fp.phase_deg;

    /* Wrap phase to [-180, 180] */
    while (fp->phase_deg > 180.0)  fp->phase_deg -= 360.0;
    while (fp->phase_deg < -180.0) fp->phase_deg += 360.0;

    /* Convert to rectangular */
    double phase_rad = fp->phase_deg * M_PI / 180.0;
    fp->real = fp->magnitude * cos(phase_rad);
    fp->imag = fp->magnitude * sin(phase_rad);
}

void lambda_sensitivity_response(const fopdt_model_t *model,
                                  double Kc, double Ti,
                                  double omega, freq_point_t *fp)
{
    /* L4/L8: Sensitivity S(jw) = 1 / (1 + L(jw)).
     *
     * For complex L = a + jb:
     *   S = 1 / (1 + a + jb) = (1 + a - jb) / ((1+a)^2 + b^2)
     *
     * |S| = 1 / sqrt((1+a)^2 + b^2)
     */
    freq_point_t L_fp;
    lambda_loop_freq_response(model, Kc, Ti, omega, &L_fp);

    double a = L_fp.real;
    double b = L_fp.imag;
    double denom = (1.0 + a) * (1.0 + a) + b * b;

    fp->omega = omega;
    if (denom > 0.0) {
        fp->real = (1.0 + a) / denom;
        fp->imag = -b / denom;
        fp->magnitude = sqrt(fp->real * fp->real + fp->imag * fp->imag);
    } else {
        fp->real = 0.0; fp->imag = 0.0; fp->magnitude = 1e10;
    }
    fp->phase_deg = atan2(fp->imag, fp->real) * 180.0 / M_PI;
}

void lambda_complementary_sensitivity(const fopdt_model_t *model,
                                       double Kc, double Ti,
                                       double omega, freq_point_t *fp)
{
    /* L4/L8: Complementary sensitivity T(jw) = L(jw) / (1 + L(jw)).
     *
     * T = L * S = (G*C) / (1 + G*C)
     */
    freq_point_t L_fp, S_fp;
    lambda_loop_freq_response(model, Kc, Ti, omega, &L_fp);
    lambda_sensitivity_response(model, Kc, Ti, omega, &S_fp);

    fp->omega = omega;
    fp->magnitude = L_fp.magnitude * S_fp.magnitude;
    fp->phase_deg = L_fp.phase_deg + S_fp.phase_deg;
    while (fp->phase_deg > 180.0)  fp->phase_deg -= 360.0;
    while (fp->phase_deg < -180.0) fp->phase_deg += 360.0;

    double phase_rad = fp->phase_deg * M_PI / 180.0;
    fp->real = fp->magnitude * cos(phase_rad);
    fp->imag = fp->magnitude * sin(phase_rad);
}

/*===========================================================================
 * L5: Stability Margins
 *===========================================================================*/

int lambda_stability_margins(const fopdt_model_t *model,
                              double Kc, double Ti,
                              int n_freqs, double w_min, double w_max,
                              stability_margins_t *margins)
{
    /* L5 Algorithm: Stability margin computation by frequency sweep.
     *
     * Uses logarithmically spaced frequency points to find
     * gain and phase crossover frequencies.
     *
     * Phase crossover (w_pc): phase(L) = -180 degrees
     * Gain crossover (w_gc): |L| = 1 (0 dB)
     */
    if (!model || !margins || n_freqs < 10) return -1;

    memset(margins, 0, sizeof(stability_margins_t));

    /* Generate log-spaced frequencies */
    double log_w_min = log(w_min);
    double log_w_max = log(w_max);
    double d_log = (log_w_max - log_w_min) / (double)(n_freqs - 1);

    double min_dist_to_minus_one = 1e100;
    double w_pc = 0.0, w_gc = 0.0;
    double mag_at_w_pc = 1.0, phase_at_w_gc = -180.0;
    int found_w_pc = 0, found_w_gc = 0;

    for (int i = 0; i < n_freqs; i++) {
        double omega = exp(log_w_min + d_log * (double)i);
        freq_point_t L_fp;
        lambda_loop_freq_response(model, Kc, Ti, omega, &L_fp);

        /* Track phase crossover (phase = -180) */
        if (i > 0) {
            double prev_omega = exp(log_w_min + d_log * (double)(i - 1));
            freq_point_t L_prev;
            lambda_loop_freq_response(model, Kc, Ti, prev_omega, &L_prev);

            /* Detect crossing */
            if ((L_prev.phase_deg > -180.0 && L_fp.phase_deg <= -180.0) ||
                (L_prev.phase_deg < -180.0 && L_fp.phase_deg >= -180.0)) {
                /* Interpolate */
                double frac = fabs(L_prev.phase_deg + 180.0) /
                              fabs(L_prev.phase_deg - L_fp.phase_deg + 1e-12);
                w_pc = prev_omega + frac * (omega - prev_omega);
                /* Interpolate magnitude */
                freq_point_t mid_fp;
                lambda_loop_freq_response(model, Kc, Ti, w_pc, &mid_fp);
                mag_at_w_pc = mid_fp.magnitude;
                found_w_pc = 1;
            }

            /* Detect gain crossover (|L| = 1) */
            if ((L_prev.magnitude > 1.0 && L_fp.magnitude <= 1.0) ||
                (L_prev.magnitude < 1.0 && L_fp.magnitude >= 1.0)) {
                double frac = fabs(L_prev.magnitude - 1.0) /
                              fabs(L_prev.magnitude - L_fp.magnitude + 1e-12);
                w_gc = prev_omega + frac * (omega - prev_omega);
                freq_point_t mid_fp;
                lambda_loop_freq_response(model, Kc, Ti, w_gc, &mid_fp);
                phase_at_w_gc = mid_fp.phase_deg;
                found_w_gc = 1;
            }
        }

        /* Distance to -1 */
        double dx = L_fp.real + 1.0;
        double dy = L_fp.imag;
        double dist = sqrt(dx * dx + dy * dy);
        if (dist < min_dist_to_minus_one) {
            min_dist_to_minus_one = dist;
        }
    }

    margins->w_pc = w_pc;
    margins->w_gc = w_gc;

    if (found_w_pc && mag_at_w_pc > 0.0) {
        margins->gain_margin = 1.0 / mag_at_w_pc;
        margins->gain_margin_dB = 20.0 * log10(margins->gain_margin);
    } else {
        margins->gain_margin = 1e6;       /* Effectively infinite */
        margins->gain_margin_dB = 120.0;
    }

    if (found_w_gc) {
        margins->phase_margin_deg = 180.0 + phase_at_w_gc;
        margins->phase_margin_rad = margins->phase_margin_deg * M_PI / 180.0;
    } else {
        margins->phase_margin_deg = 180.0; /* Effectively infinite */
        margins->phase_margin_rad = M_PI;
    }

    if (found_w_gc && w_gc > 0.0) {
        margins->delay_margin = margins->phase_margin_rad / w_gc;
    } else {
        margins->delay_margin = 1e6;
    }

    /* Stability grade */
    if (margins->gain_margin < 1.5 || margins->phase_margin_deg < 30.0) {
        margins->stability_grade = 0;  /* Unstable or nearly unstable */
    } else if (margins->gain_margin < 2.0 || margins->phase_margin_deg < 45.0) {
        margins->stability_grade = 1;  /* Marginal */
    } else if (margins->gain_margin < 3.0 || margins->phase_margin_deg < 60.0) {
        margins->stability_grade = 2;  /* Acceptable */
    } else {
        margins->stability_grade = 3;  /* Robust */
    }

    return 0;
}

int lambda_find_Ms(const fopdt_model_t *model,
                    double Kc, double Ti,
                    int n_freqs, double w_min, double w_max,
                    double *Ms, double *w_Ms)
{
    /* L5 Algorithm: Find maximum sensitivity Ms.
     *
     * Sweeps frequency to find max |S(jw)|.
     */
    if (!model || !Ms || !w_Ms || n_freqs < 10) return -1;

    *Ms = 1.0;
    *w_Ms = 0.0;

    double log_w_min = log(w_min);
    double log_w_max = log(w_max);
    double d_log = (log_w_max - log_w_min) / (double)(n_freqs - 1);

    for (int i = 0; i < n_freqs; i++) {
        double omega = exp(log_w_min + d_log * (double)i);
        freq_point_t S_fp;
        lambda_sensitivity_response(model, Kc, Ti, omega, &S_fp);
        if (S_fp.magnitude > *Ms) {
            *Ms = S_fp.magnitude;
            *w_Ms = omega;
        }
    }
    return 0;
}

double lambda_modulus_margin(const fopdt_model_t *model,
                              double Kc, double Ti,
                              int n_freqs, double w_min, double w_max)
{
    /* L4: Modulus margin = min_omega |1 + L(jw)| = 1/Ms.
     *
     * The modulus margin is the shortest distance from the
     * Nyquist curve to the -1 point. A larger MM means
     * a more robust system.
     */
    double Ms, w_Ms;
    if (lambda_find_Ms(model, Kc, Ti, n_freqs, w_min, w_max, &Ms, &w_Ms) != 0) {
        return -1.0;
    }
    return (Ms > 0.0) ? 1.0 / Ms : 0.0;
}

int lambda_nyquist_analysis(const fopdt_model_t *model,
                             double Kc, double Ti,
                             int n_freqs, double w_min, double w_max,
                             nyquist_data_t *nyquist)
{
    /* L4: Nyquist analysis.
     *
     * Builds the Nyquist contour and checks for encirclements
     * of the -1 point. For stable open-loop processes (P=0),
     * the closed loop is stable iff there are no encirclements.
     */
    if (!model || !nyquist || n_freqs < 10) return -1;

    memset(nyquist, 0, sizeof(nyquist_data_t));
    nyquist->n_points = n_freqs;
    nyquist->P = 0;  /* FOPDT is open-loop stable */

    nyquist->points = (freq_point_t *)malloc(
        (size_t)n_freqs * sizeof(freq_point_t));
    if (!nyquist->points) return -1;

    double log_w_min = log(w_min);
    double log_w_max = log(w_max);
    double d_log = (log_w_max - log_w_min) / (double)(n_freqs - 1);

    double min_dist = 1e100;

    for (int i = 0; i < n_freqs; i++) {
        double omega = exp(log_w_min + d_log * (double)i);
        lambda_loop_freq_response(model, Kc, Ti, omega,
                                   &nyquist->points[i]);

        double dist = sqrt(
            (nyquist->points[i].real + 1.0) * (nyquist->points[i].real + 1.0) +
            nyquist->points[i].imag * nyquist->points[i].imag);
        if (dist < min_dist) min_dist = dist;
    }

    nyquist->mod_margin = min_dist;

    /* Encirclement check: for P=0, count crossings of negative real axis
     * to the left of -1. This is the simplified Nyquist criterion. */
    int crossings = 0;
    for (int i = 0; i < n_freqs - 1; i++) {
        double x1 = nyquist->points[i].real;
        double y1 = nyquist->points[i].imag;
        double x2 = nyquist->points[i + 1].real;
        double y2 = nyquist->points[i + 1].imag;

        /* Check if segment crosses real axis left of -1 */
        if (y1 * y2 < 0.0 && x1 < -1.0 && x2 < -1.0) {
            crossings++;
        }
    }
    nyquist->N = crossings;
    nyquist->stable = (nyquist->N == 0) ? 1 : 0;

    return 0;
}

void lambda_nyquist_free(nyquist_data_t *nyquist)
{
    if (nyquist) {
        free(nyquist->points);
        nyquist->points = NULL;
    }
}

/*===========================================================================
 * L6: Closed-Loop Simulation
 *===========================================================================*/

int lambda_simulate_closed_loop(const sim_config_t *config,
                                 sim_result_t *result)
{
    /* L6 Canonical Problem: Run closed-loop simulation.
     *
     * Euler integration of the FOPDT process with PI controller.
     * Includes dead time handling via ring buffer, output saturation,
     * measurement noise, and performance index computation.
     */
    if (!config || !result) return -1;

    int n = result->n_steps;
    double dt = config->sim_dt;
    double y = config->process.y0;
    double u = config->process.u0;
    double sp = config->setpoint;

    /* Dead time buffer - ring buffer of input history */
    int L_steps = (int)ceil(config->process.L / dt);
    if (L_steps < 0) L_steps = 0;
    if (L_steps > n) L_steps = n;

    double *u_history = (double *)calloc((size_t)(L_steps + 1), sizeof(double));
    if (!u_history) return -1;
    for (int i = 0; i <= L_steps; i++) {
        u_history[i] = config->process.u0;
    }
    int hist_idx = 0;

    /* PI controller state */
    double I = 0.0;
    double Kc = config->controller.Kc_isa;
    double Ti = config->controller.Ti_isa;
    double u_min = config->u_min;
    double u_max = config->u_max;

    result->IAE = 0.0;
    result->ISE = 0.0;
    result->ITAE = 0.0;
    result->TV = 0.0;
    result->overshoot_pct = 0.0;
    result->settling_time = config->sim_time;

    double y_max = y;
    double u_prev = u;
    int settled = 0;

    for (int k = 0; k < n; k++) {
        double t = (double)k * dt;

        /* Measurement noise */
        double noise = 0.0;
        if (config->noise_std > 0.0) {
            /* Box-Muller noise */
            double u1 = (double)rand() / (double)RAND_MAX;
            double u2 = (double)rand() / (double)RAND_MAX;
            if (u1 < 1e-12) u1 = 1e-12;
            noise = config->noise_std *
                    sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
        }
        double y_meas = y + noise;

        /* Error */
        double e = sp - y_meas;

        /* PI Controller */
        double P = Kc * e;
        double v = P + I;

        /* Saturation */
        if (v > u_max) v = u_max;
        if (v < u_min) v = u_min;

        double u_out = v;
        /* Anti-windup: Back-calculation */
        if (config->enable_aw && Ti > 0.0) {
            double dI_control = Kc * dt / Ti * e;
            double dI_aw = 0.0;
            /* Tracking time constant Tt = sqrt(Ti * Td) ~ Ti/2 */
            double Tt = Ti * 0.5;
            if (Tt > 0.0) {
                dI_aw = dt / Tt * (u_out - v);
            }
            I += dI_control + dI_aw;
        } else if (Ti > 0.0) {
            I += Kc * dt / Ti * e;
        }

        /* Store current input in history buffer */
        u_history[hist_idx] = u_out;
        hist_idx = (hist_idx + 1) % (L_steps + 1);

        /* Retrieve delayed input */
        int delayed_idx = (hist_idx - L_steps + L_steps + 1) % (L_steps + 1);
        double u_delayed = u_history[delayed_idx];

        /* Process model (Euler integration) */
        double dy = (config->process.K * u_delayed - y) / config->process.T;
        y += dy * dt;

        /* Performance indices */
        double abs_e = fabs(e);
        result->IAE += abs_e * dt;
        result->ISE += e * e * dt;
        result->ITAE += t * abs_e * dt;
        result->TV += fabs(u_out - u_prev);
        u_prev = u_out;

        /* Overshoot */
        if (y > y_max) y_max = y;

        /* Settling time detection */
        if (!settled && fabs(y - sp) < 0.05 * fabs(sp) && t > config->process.L * 2.0) {
            /* Check if stays settled */
            int all_settled = 1;
            double future_y = y;
            int check_steps = (int)(5.0 * config->process.T / dt);
            if (check_steps > n - k - 1) check_steps = n - k - 1;
            if (check_steps < 1) check_steps = 1;

            for (int j = 1; j <= check_steps && k + j < n; j++) {
                /* Quick projection */
                future_y += (config->process.K * u_out - future_y) /
                            config->process.T * dt;
                if (fabs(future_y - sp) > 0.05 * fabs(sp)) {
                    all_settled = 0;
                    break;
                }
            }
            if (all_settled) {
                result->settling_time = t;
                settled = 1;
            }
        }

        /* Store results */
        result->t[k] = t;
        result->y[k] = y;
        result->u[k] = u_out;
        result->r[k] = sp;
        result->e[k] = e;
    }

    /* Final overshoot */
    if (fabs(sp - config->process.y0) > 1e-12) {
        result->overshoot_pct = 100.0 * (y_max - fabs(sp)) /
                                fabs(sp - config->process.y0);
        if (result->overshoot_pct < 0.0) result->overshoot_pct = 0.0;
    }

    free(u_history);
    return 0;
}

/*===========================================================================
 * L6: Performance Trade-off Analysis
 *===========================================================================*/

int lambda_tradeoff_curve(const fopdt_model_t *model,
                           int n_points,
                           double lambda_min, double lambda_max,
                           double setpoint,
                           double *IAE_array, double *Ms_array,
                           double *lambda_array)
{
    /* L6/L8: Generate performance-robustness trade-off curve.
     *
     * Sweeps lambda and computes IAE (performance) vs Ms (robustness)
     * for each design point.
     */
    if (!model || n_points < 2 || !IAE_array || !Ms_array || !lambda_array) {
        return -1;
    }

    for (int i = 0; i < n_points; i++) {
        double lambda = lambda_min + (double)i / (double)(n_points - 1) *
                        (lambda_max - lambda_min);
        lambda_array[i] = lambda;

        double Kc, Ti;
        lambda_tuning_pi(model, lambda, &Kc, &Ti);

        /* Run simulation */
        sim_config_t sim;
        memset(&sim, 0, sizeof(sim));
        sim.process = *model;
        sim.controller.Kc_isa = Kc;
        sim.controller.Ti_isa = Ti;
        sim.setpoint = setpoint;
        sim.sim_time = 10.0 * model->T;
        sim.sim_dt = model->T / 100.0;
        sim.enable_aw = 1;
        sim.u_min = -100.0;
        sim.u_max = 100.0;

        int n_steps = (int)(sim.sim_time / sim.sim_dt) + 1;
        sim_result_t *sr = lambda_sim_result_allocate(n_steps);
        if (!sr) continue;

        lambda_simulate_closed_loop(&sim, sr);
        IAE_array[i] = sr->IAE;

        /* Estimate Ms */
        Ms_array[i] = lambda_estimate_Ms(model, Kc, Ti);

        lambda_sim_result_free(sr);
    }

    return 0;
}

int lambda_optimal_tradeoff(const fopdt_model_t *model,
                             double w_performance, double w_robustness,
                             double *opt_lambda,
                             double *opt_Kc, double *opt_Ti)
{
    /* L8 Advanced: Find optimal lambda using weighted optimization.
     *
     * Uses golden-section search on the combined cost function:
     *   J(lambda) = w_perf * IAE_norm + w_rob * Ms_norm
     *
     * where IAE_norm and Ms_norm are normalized to [0, 1].
     */
    if (!model || !opt_lambda || !opt_Kc || !opt_Ti) return -1;

    double lo = model->L * 0.5;
    double hi = model->L * 5.0;
    if (lo < 0.1) lo = 0.1;

    /* Normalization reference - Ms_lo used for cost normalization */
    double Kc_lo, Ti_lo;
    lambda_tuning_pi(model, lo, &Kc_lo, &Ti_lo);
    double Ms_lo = lambda_estimate_Ms(model, Kc_lo, Ti_lo);

    /* Golden-section search constants */
    const double phi = 0.618033988749895;
    double tol = model->L * 0.01;
    if (tol < 0.001) tol = 0.001;

    double a = lo, b = hi;
    double c = b - phi * (b - a);
    double d = a + phi * (b - a);

    for (int iter = 0; iter < 30; iter++) {
        if (fabs(b - a) < tol) break;

        /* Evaluate cost at c and d */
        double Kc_c, Ti_c, Kc_d, Ti_d;
        lambda_tuning_pi(model, c, &Kc_c, &Ti_c);
        lambda_tuning_pi(model, d, &Kc_d, &Ti_d);

        double Ms_c = lambda_estimate_Ms(model, Kc_c, Ti_c);
        double Ms_d = lambda_estimate_Ms(model, Kc_d, Ti_d);

        /* IAE estimate: proportional to settling time ~ 4*lambda */
        double IAE_c = 4.0 * c;
        double IAE_d = 4.0 * d;

        /* Normalize */
        double IAE_norm_c = IAE_c / (IAE_c + IAE_d + 1e-12);
        double IAE_norm_d = IAE_d / (IAE_c + IAE_d + 1e-12);
        double Ms_norm_c = Ms_c / (Ms_lo + 1e-12);
        double Ms_norm_d = Ms_d / (Ms_lo + 1e-12);

        double cost_c = w_performance * IAE_norm_c + w_robustness * Ms_norm_c;
        double cost_d = w_performance * IAE_norm_d + w_robustness * Ms_norm_d;

        if (cost_c < cost_d) {
            b = d;
        } else {
            a = c;
        }
        c = b - phi * (b - a);
        d = a + phi * (b - a);
    }

    *opt_lambda = (a + b) / 2.0;
    lambda_tuning_pi(model, *opt_lambda, opt_Kc, opt_Ti);
    return 0;
}

/*===========================================================================
 * L8: Parameter Sensitivity and Monte Carlo
 *===========================================================================*/

int lambda_parameter_sensitivity(const fopdt_model_t *model,
                                  double Kc, double Ti,
                                  double perturbation,
                                  double *dIAE_dK,
                                  double *dIAE_dT,
                                  double *dIAE_dL)
{
    /* L8 Advanced: Finite-difference sensitivity analysis.
     *
     * Perturbs each FOPDT parameter by perturbation and computes
     * the resulting change in IAE. This quantifies how sensitive
     * the closed-loop performance is to model errors.
     */
    if (!model || !dIAE_dK || !dIAE_dT || !dIAE_dL) return -1;

    /* Baseline simulation */
    sim_config_t sim;
    memset(&sim, 0, sizeof(sim));
    sim.process = *model;
    sim.controller.Kc_isa = Kc;
    sim.controller.Ti_isa = Ti;
    sim.setpoint = 1.0;
    sim.sim_time = 10.0 * model->T;
    sim.sim_dt = model->T / 100.0;
    sim.enable_aw = 1;
    sim.u_min = -100.0;
    sim.u_max = 100.0;

    int n_steps = (int)(sim.sim_time / sim.sim_dt) + 1;
    sim_result_t *base = lambda_sim_result_allocate(n_steps);
    if (!base) return -1;
    lambda_simulate_closed_loop(&sim, base);
    double IAE_base = base->IAE;
    lambda_sim_result_free(base);

    /* Perturb K */
    fopdt_model_t pert_K = *model;
    pert_K.K *= (1.0 + perturbation);
    sim.process = pert_K;
    sim_result_t *sr_K = lambda_sim_result_allocate(n_steps);
    if (!sr_K) return -1;
    lambda_simulate_closed_loop(&sim, sr_K);
    *dIAE_dK = (sr_K->IAE - IAE_base) / (pert_K.K - model->K);
    lambda_sim_result_free(sr_K);

    /* Perturb T */
    fopdt_model_t pert_T = *model;
    pert_T.T *= (1.0 + perturbation);
    sim.process = pert_T;
    sim_result_t *sr_T = lambda_sim_result_allocate(n_steps);
    if (!sr_T) return -1;
    lambda_simulate_closed_loop(&sim, sr_T);
    *dIAE_dT = (sr_T->IAE - IAE_base) / (pert_T.T - model->T);
    lambda_sim_result_free(sr_T);

    /* Perturb L */
    fopdt_model_t pert_L = *model;
    pert_L.L *= (1.0 + perturbation);
    if (pert_L.L < sim.sim_dt) pert_L.L = sim.sim_dt;
    sim.process = pert_L;
    sim_result_t *sr_L = lambda_sim_result_allocate(n_steps);
    if (!sr_L) return -1;
    lambda_simulate_closed_loop(&sim, sr_L);
    *dIAE_dL = (sr_L->IAE - IAE_base) / (pert_L.L - model->L + 1e-12);
    lambda_sim_result_free(sr_L);

    return 0;
}

int lambda_monte_carlo_robustness(const fopdt_model_t *model,
                                   double Kc, double Ti,
                                   double K_std, double T_std, double L_std,
                                   int n_trials,
                                   double *stable_fraction,
                                   double *mean_IAE, double *std_IAE)
{
    /* L8 Advanced: Monte Carlo robustness analysis.
     *
     * Randomly perturbs process parameters and checks stability
     * and performance for each realization. Uses a simple
     * Gaussian random number generator (Box-Muller).
     *
     * Ti (integral time) is accepted for API consistency but the
     * simplified stability criterion used here depends primarily on Kc.
     */
    (void)Ti;  /* API consistency; simplified criterion uses Kc */
    if (!model || !stable_fraction || !mean_IAE || !std_IAE || n_trials < 10) {
        return -1;
    }

    int n_stable = 0;
    double sum_IAE = 0.0, sum_IAE2 = 0.0;

    for (int trial = 0; trial < n_trials; trial++) {
        /* Generate random perturbations */
        double u1 = (double)rand() / (double)RAND_MAX;
        double u2 = (double)rand() / (double)RAND_MAX;
        if (u1 < 1e-12) u1 = 1e-12;
        double z1 = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);

        u1 = (double)rand() / (double)RAND_MAX;
        u2 = (double)rand() / (double)RAND_MAX;
        if (u1 < 1e-12) u1 = 1e-12;
        double z2 = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);

        u1 = (double)rand() / (double)RAND_MAX;
        u2 = (double)rand() / (double)RAND_MAX;
        if (u1 < 1e-12) u1 = 1e-12;
        double z3 = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);

        fopdt_model_t pert = *model;
        pert.K *= (1.0 + K_std * z1);
        if (pert.K <= 0.0) pert.K = model->K * 0.1;
        pert.T *= (1.0 + T_std * z2);
        if (pert.T <= 0.0) pert.T = model->T * 0.1;
        pert.L *= (1.0 + L_std * z3);
        if (pert.L < 0.0) pert.L = 0.0;

        /* Check stability: for lambda-tuned PI, the system is
         * stable if Kc*K <= 2*(Ti+L)/(Ti*L) approximately. */
        double stability_criterion = Kc * pert.K * pert.L / pert.T;
        int is_stable = (stability_criterion < 2.0) ? 1 : 0;

        if (is_stable) {
            n_stable++;
            /* Estimate IAE */
            double lambda_eff = pert.T / (Kc * pert.K) - pert.L;
            if (lambda_eff < pert.L * 0.5) lambda_eff = pert.L * 0.5;
            double IAE = 4.0 * lambda_eff;
            sum_IAE += IAE;
            sum_IAE2 += IAE * IAE;
        }
    }

    *stable_fraction = (double)n_stable / (double)n_trials;
    if (n_stable > 0) {
        *mean_IAE = sum_IAE / (double)n_stable;
        double var = sum_IAE2 / (double)n_stable - (*mean_IAE) * (*mean_IAE);
        if (var < 0.0) var = 0.0;
        *std_IAE = sqrt(var);
    } else {
        *mean_IAE = 0.0;
        *std_IAE = 0.0;
    }

    return 0;
}

/*===========================================================================
 * Reporting
 *===========================================================================*/

void lambda_print_stability_report(const stability_margins_t *margins)
{
    if (!margins) {
        printf("Error: NULL stability margins.\n");
        return;
    }

    printf("\n");
    printf("============================================================\n");
    printf("         STABILITY ANALYSIS REPORT\n");
    printf("============================================================\n\n");
    printf("Gain Margin:       %8.2f (absolute) = %6.1f dB\n",
           margins->gain_margin, margins->gain_margin_dB);
    printf("Phase Margin:      %8.1f degrees\n", margins->phase_margin_deg);
    printf("Delay Margin:      %8.3f seconds\n", margins->delay_margin);
    printf("Phase Crossover:   %8.3f rad/s\n", margins->w_pc);
    printf("Gain Crossover:    %8.3f rad/s\n", margins->w_gc);

    const char *grade_str;
    switch ((int)margins->stability_grade) {
        case 0: grade_str = "UNSTABLE or nearly unstable"; break;
        case 1: grade_str = "MARGINAL"; break;
        case 2: grade_str = "ACCEPTABLE"; break;
        case 3: grade_str = "ROBUST"; break;
        default: grade_str = "UNKNOWN";
    }
    printf("Stability Grade:   %s\n", grade_str);
    printf("============================================================\n");
}
