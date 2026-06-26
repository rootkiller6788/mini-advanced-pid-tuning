#ifndef RELAY_ADVANCED_ANALYSIS_H
#define RELAY_ADVANCED_ANALYSIS_H

/**
 * @file    relay_advanced_analysis.h
 * @brief   Advanced Relay Feedback Analysis L8
 *
 * Implements advanced analysis: Lyapunov stability verification,
 * Monte Carlo simulation, Bayesian uncertainty quantification,
 * and time-varying relay strategies.
 *
 * Knowledge Mapping:
 *   L8 (Advanced):  Lyapunov stability, Monte Carlo simulation,
 *                    Bayesian estimation, time-varying relay
 *
 * References:
 *   Khalil, "Nonlinear Systems", 3rd Ed., 2002.
 *   Gelman et al., "Bayesian Data Analysis", 3rd Ed., 2014.
 *   Robert & Casella, "Monte Carlo Statistical Methods", 2004.
 */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include "relay_feedback_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* L8: Lyapunov energy function for limit cycle stability */
double lyapunov_limit_cycle_energy(double amplitude, double amplitude_dot,
                                    double omega_u);

/* L8: Check Lyapunov stability over one period */
bool lyapunov_limit_cycle_stable(const double *amplitudes,
                                  const double *amplitudes_dot,
                                  int n_samples, double epsilon);

/* L8: Estimate basin of attraction radius */
double lyapunov_basin_of_attraction(double Ku, double a_star,
                                     double d, double epsilon,
                                     double step_size, int max_iter);

/* L8: Monte Carlo relay experiment configuration */
typedef struct {
    fopdt_model_t  nominal_model;
    double         K_uncertainty;
    double         T_uncertainty;
    double         L_uncertainty;
    double         measurement_noise_std;
    double         relay_amplitude;
    double         hysteresis_band;
    double         sample_period;
    double         max_duration;
    uint32_t       n_trials;
    uint32_t       seed;
} monte_carlo_config_t;

/* L8: Monte Carlo result summary */
typedef struct {
    double  Ku_mean;
    double  Ku_std;
    double  Ku_p5;
    double  Ku_p95;
    double  Pu_mean;
    double  Pu_std;
    double  Pu_p5;
    double  Pu_p95;
    double  success_rate;
    uint32_t n_successful;
    uint32_t n_total;
} monte_carlo_result_t;

/* L8: Run Monte Carlo simulation of relay experiments */
bool monte_carlo_relay_experiment(const monte_carlo_config_t *cfg,
                                   monte_carlo_result_t *result);

/* L8: Bayesian Ku posterior estimation */
void bayesian_ku_estimate(const double *amplitudes, int n_measurements,
                           double d, double mu_0, double sigma_0,
                           double sigma_n,
                           double *mu_post, double *sigma_post);

/* L8: Bayesian 95% credible interval */
void bayesian_ku_credible_interval(double mu_post, double sigma_post,
                                    double *lower, double *upper);

/* L8: Bayesian model evidence (log marginal likelihood) */
double bayesian_log_evidence(const double *amplitudes, int n_measurements,
                              double d, double mu_0, double sigma_0,
                              double sigma_n);

/* L8: Time-varying relay schedule types */
typedef enum {
    TV_RELAY_CONSTANT     = 0,
    TV_RELAY_EXPONENTIAL  = 1,
    TV_RELAY_LINEAR       = 2,
    TV_RELAY_SINUSOIDAL   = 3
} tv_relay_schedule_t;

/* L8: Compute time-varying relay amplitude */
double time_varying_relay_amplitude(double d_0, double t, double param,
                                     tv_relay_schedule_t schedule);

/* L8: Estimate process gain drift from sequential experiments */
double estimate_process_gain_drift(const double *Ku_values,
                                    const double *t_values,
                                    int n_experiments,
                                    double *r_squared);

/* L8: Adaptive relay policy based on measured SNR */
double adaptive_relay_policy(double current_d, double measured_snr,
                              double target_snr, double d_min, double d_max);

#ifdef __cplusplus
}
#endif

#endif /* RELAY_ADVANCED_ANALYSIS_H */
