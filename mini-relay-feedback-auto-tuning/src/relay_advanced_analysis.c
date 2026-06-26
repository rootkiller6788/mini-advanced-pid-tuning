/**
 * @file    relay_advanced_analysis.c
 * @brief   Advanced Relay Feedback Analysis L8
 *
 * Implements Lyapunov stability, Monte Carlo simulation,
 * Bayesian uncertainty quantification, and time-varying relay
 * strategies for relay feedback auto-tuning.
 * Each function implements an independent advanced knowledge point.
 *
 * References:
 *   Khalil, Nonlinear Systems, 3rd Ed., 2002.
 *   Gelman et al., Bayesian Data Analysis, 3rd Ed., 2014.
 *   Robert & Casella, Monte Carlo Statistical Methods, 2004.
 */

#include "relay_advanced_analysis.h"
#include "relay_feedback_core.h"
#include "relay_describing_function.h"
#include "relay_auto_tuner.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L8  Lyapunov Stability Analysis for Limit Cycles
 * ================================================================ */

double lyapunov_limit_cycle_energy(double amplitude, double amplitude_dot,
                                    double omega_u)
{
    /*
     * Candidate Lyapunov function: V = 0.5*(omega_u^2*a^2 + a_dot^2)
     * Energy of equivalent 2nd-order harmonic oscillator.
     * Ref: Khalil 2002, Eq. 4.3.  Complexity: O(1)
     */
    double potential = omega_u * omega_u * amplitude * amplitude;
    double kinetic   = amplitude_dot * amplitude_dot;
    return 0.5 * (potential + kinetic);
}

bool lyapunov_limit_cycle_stable(const double *amplitudes,
                                  const double *amplitudes_dot,
                                  int n_samples, double epsilon)
{
    /*
     * Verifies |V_final - V_initial| / V_mean < epsilon over one period.
     * Estimates omega_u from measured amplitudes via harmonic balance.
     * Complexity: O(n_samples)
     */
    if (!amplitudes || !amplitudes_dot || n_samples < 2 || epsilon <= 0.0)
        return false;
    double sum_a = 0.0, sum_a2 = 0.0, sum_ad2 = 0.0;
    int i;
    for (i = 0; i < n_samples; i++) {
        sum_a  += amplitudes[i];
        sum_a2 += amplitudes[i] * amplitudes[i];
        sum_ad2 += amplitudes_dot[i] * amplitudes_dot[i];
    }
    double mean_a = sum_a / (double)n_samples;
    if (fabs(mean_a) < 1e-10) return false;
    double omega_u = sqrt(sum_ad2 / (sum_a2 > 0.0 ? sum_a2 : 1e-10));
    double *V = (double *)malloc((size_t)n_samples * sizeof(double));
    if (!V) return false;
    double V_sum = 0.0;
    for (i = 0; i < n_samples; i++) {
        V[i] = lyapunov_limit_cycle_energy(amplitudes[i],
                                            amplitudes_dot[i], omega_u);
        V_sum += V[i];
    }
    double V_mean = V_sum / (double)n_samples;
    if (fabs(V_mean) < 1e-10) { free(V); return false; }
    double delta_V = fabs(V[n_samples-1] - V[0]);
    double rel_change = delta_V / V_mean;
    free(V);
    return (rel_change < epsilon);
}

double lyapunov_basin_of_attraction(double Ku, double a_star,
                                     double d, double epsilon,
                                     double step_size, int max_iter)
{
    /*
     * Searches outward from the limit cycle amplitude a*
     * to find the boundary where the restoring force vanishes.
     * Limit cycle condition: Ku * N(a*) = 1.
     * For a stable limit cycle: Ku*N(a*+delta) < 1 restores.
     * Complexity: O(max_iter)
     */
    if (a_star <= 0.0 || step_size <= 0.0 || max_iter <= 0) return 0.0;
    double N_star;
    if (epsilon > 0.0) {
        double a2 = a_star * a_star, e2 = epsilon * epsilon;
        if (a2 <= e2) return 0.0;
        N_star = (4.0 * d) / (M_PI * sqrt(a2 - e2));
    } else {
        N_star = (4.0 * d) / (M_PI * a_star);
    }
    double ref_product = Ku * N_star;
    int iter; double a = a_star;
    for (iter = 0; iter < max_iter; iter++) {
        a += step_size;
        double a_safe = (a > epsilon) ? a : epsilon + 1e-6;
        double N_a;
        if (epsilon > 0.0) {
            double a2_s = a_safe * a_safe, e2 = epsilon * epsilon;
            N_a = (a2_s > e2) ? (4.0 * d) / (M_PI * sqrt(a2_s - e2)) : 1e300;
        } else {
            N_a = (4.0 * d) / (M_PI * a_safe);
        }
        double product = Ku * N_a;
        if (product > 1.5 * ref_product || product < 0.5 * ref_product)
            return a - a_star;
    }
    return step_size * (double)max_iter;
}

/* ================================================================
 * L8  Monte Carlo Simulation for Relay Experiment Robustness
 * ================================================================ */

static double mc_rand_gaussian(uint32_t *seed)
{
    double u1 = (double)((*seed = *seed * 1103515245 + 12345) & 0x7FFFFFFF)
                / 2147483648.0;
    double u2 = (double)((*seed = *seed * 1103515245 + 12345) & 0x7FFFFFFF)
                / 2147483648.0;
    return sqrt(-2.0 * log(u1 > 1e-10 ? u1 : 1e-10))
           * cos(2.0 * M_PI * u2);
}

static int mc_cmp_double(const void *a, const void *b)
{
    double da = *(const double *)a, db = *(const double *)b;
    return (da > db) - (da < db);
}

bool monte_carlo_relay_experiment(const monte_carlo_config_t *cfg,
                                   monte_carlo_result_t *result)
{
    /*
     * Runs n_trials relay experiments with perturbed FOPDT parameters
     * and measurement noise. Each trial simulates a relay feedback
     * loop, detects limit cycles, and estimates Ku, Pu.
     * Computes mean, std, and 5th/95th percentiles from successful trials.
     *
     * This quantifies how robust the relay method is to model uncertainty
     * and measurement noise. Essential for safety-critical tuning where
     * confidence bounds on Ku/Pu estimates are required.
     *
     * Ref: Robert & Casella 2004, Ch.3.
     * Complexity: O(n_trials * max_duration / sample_period)
     */
    if (!cfg || !result || cfg->n_trials < 5) return false;
    memset(result, 0, sizeof(*result));
    uint32_t seed = cfg->seed;
    double *Ku_arr = (double *)malloc(cfg->n_trials * sizeof(double));
    double *Pu_arr = (double *)malloc(cfg->n_trials * sizeof(double));
    if (!Ku_arr || !Pu_arr) { free(Ku_arr); free(Pu_arr); return false; }
    uint32_t trial, n_success = 0;
    for (trial = 0; trial < cfg->n_trials; trial++) {
        fopdt_model_t model = cfg->nominal_model;
        model.K *= 1.0 + cfg->K_uncertainty * mc_rand_gaussian(&seed);
        model.T *= 1.0 + cfg->T_uncertainty * mc_rand_gaussian(&seed);
        model.L *= 1.0 + cfg->L_uncertainty * mc_rand_gaussian(&seed);
        if (model.K <= 0.0) model.K = cfg->nominal_model.K * 0.1;
        if (model.T <= 0.0) model.T = cfg->nominal_model.T * 0.1;
        if (model.L <  0.0) model.L = 0.0;
        double Ts = cfg->sample_period, y = 0.0;
        double relay_out = -cfg->relay_amplitude;
        double prev_pv = 0.0;
        uint32_t steps = (uint32_t)(cfg->max_duration / Ts);
        if (steps > 5000) steps = 5000;
        double peak_hi = -1e300, peak_lo = 1e300;
        double cycle_start_time = 0.0;
        double sum_period = 0.0, sum_amplitude = 0.0;
        uint32_t cycle_count = 0; uint32_t step;
        for (step = 0; step < steps; step++) {
            double t = step * Ts;
            double a = exp(-Ts / model.T);
            double y_next = a * y + model.K * (1.0 - a) * relay_out;
            double noise = cfg->measurement_noise_std * mc_rand_gaussian(&seed);
            double pv = y_next + noise;
            double error = prev_pv - pv;
            double new_relay = relay_out;
            if (error > cfg->hysteresis_band && relay_out <= 0.0)
                new_relay = cfg->relay_amplitude;
            else if (error < -cfg->hysteresis_band && relay_out >= 0.0)
                new_relay = -cfg->relay_amplitude;
            if (relay_out != new_relay) {
                if (cycle_start_time > 0.0) {
                    double period = t - cycle_start_time;
                    double amplitude = (peak_hi - peak_lo) * 0.5;
                    if (period > 0.0 && amplitude > 0.0) {
                        sum_period += period;
                        sum_amplitude += amplitude;
                        cycle_count++;
                    }
                }
                cycle_start_time = t;
                peak_hi = -1e300; peak_lo = 1e300;
            }
            if (pv > peak_hi) peak_hi = pv;
            if (pv < peak_lo) peak_lo = pv;
            relay_out = new_relay; y = y_next; prev_pv = pv;
        }
        if (cycle_count >= 3) {
            double avg_period = sum_period / (double)cycle_count;
            double avg_amplitude = sum_amplitude / (double)cycle_count;
            double Ku_est;
            if (cfg->hysteresis_band > 0.0) {
                double a2v = avg_amplitude * avg_amplitude;
                double e2v = cfg->hysteresis_band * cfg->hysteresis_band;
                Ku_est = (a2v > e2v) ?
                    (4.0 * cfg->relay_amplitude) / (M_PI * sqrt(a2v - e2v))
                    : 1e300;
            } else {
                Ku_est = (4.0 * cfg->relay_amplitude) / (M_PI * avg_amplitude);
            }
            if (Ku_est < 1e200 && avg_period > 0.0 && n_success < cfg->n_trials) {
                Ku_arr[n_success] = Ku_est;
                Pu_arr[n_success] = avg_period;
                n_success++;
            }
        }
    }
    if (n_success < 3) { free(Ku_arr); free(Pu_arr); return false; }
    qsort(Ku_arr, n_success, sizeof(double), mc_cmp_double);
    qsort(Pu_arr, n_success, sizeof(double), mc_cmp_double);
    double sum_Ku = 0.0, sum2_Ku = 0.0, sum_Pu = 0.0, sum2_Pu = 0.0;
    uint32_t i; double nf = (double)n_success;
    for (i = 0; i < n_success; i++) {
        sum_Ku  += Ku_arr[i]; sum2_Ku += Ku_arr[i] * Ku_arr[i];
        sum_Pu  += Pu_arr[i]; sum2_Pu += Pu_arr[i] * Pu_arr[i];
    }
    result->Ku_mean = sum_Ku / nf;
    result->Ku_std  = sqrt((sum2_Ku - sum_Ku*sum_Ku/nf) / (nf - 1.0));
    result->Ku_p5   = Ku_arr[(int)(0.05 * nf)];
    result->Ku_p95  = Ku_arr[(int)(0.95 * nf)];
    result->Pu_mean = sum_Pu / nf;
    result->Pu_std  = sqrt((sum2_Pu - sum_Pu*sum_Pu/nf) / (nf - 1.0));
    result->Pu_p5   = Pu_arr[(int)(0.05 * nf)];
    result->Pu_p95  = Pu_arr[(int)(0.95 * nf)];
    result->success_rate = nf / (double)cfg->n_trials;
    result->n_successful = n_success; result->n_total = cfg->n_trials;
    free(Ku_arr); free(Pu_arr); return true;
}

void bayesian_ku_estimate(const double *amplitudes, int n_measurements,
                           double d, double mu_0, double sigma_0,
                           double sigma_n,
                           double *mu_post, double *sigma_post)
{
    if (!amplitudes || n_measurements <= 0) {
        if (mu_post)   *mu_post   = mu_0;
        if (sigma_post) *sigma_post = sigma_0;
        return;
    }
    double J;
    if (mu_0 > 1e-10) J = -4.0 * d / (M_PI * mu_0 * mu_0);
    else {
        if (mu_post) *mu_post = 0.0;
        if (sigma_post) *sigma_post = sigma_0;
        return;
    }
    double h_mu0 = (4.0 * d) / (M_PI * mu_0);
    double sum_residual = 0.0; int i;
    for (i = 0; i < n_measurements; i++)
        sum_residual += amplitudes[i] - h_mu0;
    double prior_prec = 1.0 / (sigma_0 * sigma_0);
    double Nf = (double)n_measurements;
    double lik_prec = Nf * J * J / (sigma_n * sigma_n);
    double post_prec = prior_prec + lik_prec;
    double post_var = 1.0 / (post_prec > 1e-10 ? post_prec : 1e-10);
    double post_mu = mu_0 > 1e-10
        ? post_var * (mu_0 * prior_prec
          + (J / (sigma_n * sigma_n)) * sum_residual
          + J * J * Nf * mu_0 / (sigma_n * sigma_n))
        : mu_0;
    if (mu_post)   *mu_post   = post_mu;
    if (sigma_post) *sigma_post = sqrt(post_var);
}

void bayesian_ku_credible_interval(double mu_post, double sigma_post,
                                    double *lower, double *upper)
{
    if (lower) *lower = mu_post - 1.96 * sigma_post;
    if (upper) *upper = mu_post + 1.96 * sigma_post;
    if (lower && *lower < 0.0) *lower = 1e-6;
}

double bayesian_log_evidence(const double *amplitudes, int n_measurements,
                              double d, double mu_0, double sigma_0,
                              double sigma_n)
{
    if (!amplitudes || n_measurements <= 0) return -1e300;
    double mu_p, sigma_p;
    bayesian_ku_estimate(amplitudes, n_measurements, d, mu_0, sigma_0,
                          sigma_n, &mu_p, &sigma_p);
    double a_pred = (mu_p > 1e-10) ? (4.0 * d) / (M_PI * mu_p) : 0.0;
    double sum_sq = 0.0; int i;
    for (i = 0; i < n_measurements; i++) {
        double resid = amplitudes[i] - a_pred;
        sum_sq += resid * resid;
    }
    double Nf = (double)n_measurements;
    return -0.5 * Nf * log(2.0 * M_PI * sigma_n * sigma_n)
           - 0.5 * sum_sq / (sigma_n * sigma_n)
           + 0.5 * log((sigma_p * sigma_p) / (sigma_0 * sigma_0));
}

double time_varying_relay_amplitude(double d_0, double t, double param,
                                     tv_relay_schedule_t schedule)
{
    if (t < 0.0) t = 0.0;
    switch (schedule) {
    case TV_RELAY_EXPONENTIAL: return d_0 * exp(param * t);
    case TV_RELAY_LINEAR:      return d_0 + param * t;
    case TV_RELAY_SINUSOIDAL: {
        double period = (param > 0.0) ? param : 1.0;
        return d_0 * (1.0 + 0.3 * sin(2.0 * M_PI * t / period));
    }
    default: return d_0;
    }
}

double estimate_process_gain_drift(const double *Ku_values,
                                    const double *t_values,
                                    int n_experiments,
                                    double *r_squared)
{
    if (!Ku_values || !t_values || n_experiments < 3) {
        if (r_squared) *r_squared = 0.0;
        return 0.0;
    }
    double sum_t = 0.0, sum_Ku = 0.0; int i;
    for (i = 0; i < n_experiments; i++) {
        sum_t += t_values[i]; sum_Ku += Ku_values[i];
    }
    double t_bar = sum_t / (double)n_experiments;
    double Ku_bar = sum_Ku / (double)n_experiments;
    double S_xt = 0.0, S_tt = 0.0;
    for (i = 0; i < n_experiments; i++) {
        double dt = t_values[i] - t_bar;
        double dK = Ku_values[i] - Ku_bar;
        S_xt += dt * dK; S_tt += dt * dt;
    }
    if (fabs(S_tt) < 1e-10) { if (r_squared) *r_squared = 0.0; return 0.0; }
    double drift_rate = S_xt / S_tt;
    double intercept = Ku_bar - drift_rate * t_bar;
    double SS_res = 0.0, SS_tot = 0.0;
    for (i = 0; i < n_experiments; i++) {
        double Ku_pred = intercept + drift_rate * t_values[i];
        double resid = Ku_values[i] - Ku_pred;
        double dev   = Ku_values[i] - Ku_bar;
        SS_res += resid * resid; SS_tot += dev * dev;
    }
    if (r_squared)
        *r_squared = (SS_tot > 1e-10) ? (1.0 - SS_res / SS_tot) : 0.0;
    return drift_rate;
}

double adaptive_relay_policy(double current_d, double measured_snr,
                              double target_snr, double d_min, double d_max)
{
    if (measured_snr <= 0.0 || target_snr <= 0.0) return current_d;
    double snr_min = 0.1 * target_snr;
    if (measured_snr < snr_min) measured_snr = snr_min;
    double factor = target_snr / measured_snr;
    if (factor > 3.0) factor = 3.0;
    if (factor < 0.33) factor = 0.33;
    double d_new = current_d * factor;
    if (d_new < d_min) d_new = d_min;
    if (d_new > d_max) d_new = d_max;
    return d_new;
}
