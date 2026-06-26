/**
 * @file mfpo_core.c
 * @brief Core utilities for Model-Free PID Optimization
 *
 * Implements PID controller simulation, closed-loop step response evaluation,
 * performance index computation, and common utility functions shared across
 * all optimization algorithms.
 *
 * @section knowledge Knowledge Coverage
 * - L1: PID equation (parallel form), performance index definitions
 * - L2: Feedback loop simulation, anti-windup, actuator saturation
 * - L3: Discrete-time PID implementation (positional form with filtering)
 * - L6: Step response analysis — canonical control engineering problem
 */

#define _USE_MATH_DEFINES
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "../include/mfpo_types.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==========================================================================
 * L1: Performance Index Conversion
 * ========================================================================== */

const char* mfpo_perf_index_name(mfpo_perf_index_t idx)
{
    static const char *names[] = {
        "ISE", "IAE", "ITAE", "ITSE", "MSD", "CUSTOM"
    };
    if (idx >= MFPO_ISE && idx <= MFPO_CUSTOM) {
        return names[idx];
    }
    return "UNKNOWN";
}

/* ==========================================================================
 * L3: History Management
 * ========================================================================== */

mfpo_history_t* mfpo_history_create(int capacity)
{
    mfpo_history_t *h = (mfpo_history_t*)malloc(sizeof(mfpo_history_t));
    if (!h) return NULL;
    h->entries = (mfpo_history_entry_t*)malloc(
        (size_t)capacity * sizeof(mfpo_history_entry_t));
    if (!h->entries) {
        free(h);
        return NULL;
    }
    h->capacity = capacity;
    h->length = 0;
    return h;
}

void mfpo_history_append(mfpo_history_t *h, int iter, double cost,
                         double Kp, double Ki, double Kd)
{
    if (!h || h->length >= h->capacity) return;
    h->entries[h->length].iteration = iter;
    h->entries[h->length].cost      = cost;
    h->entries[h->length].Kp        = Kp;
    h->entries[h->length].Ki        = Ki;
    h->entries[h->length].Kd        = Kd;
    h->length++;
}

void mfpo_history_free(mfpo_history_t *h)
{
    if (!h) return;
    free(h->entries);
    free(h);
}

/* ==========================================================================
 * L2: PID Controller Simulation — Discrete-Time Parallel Form
 *
 * Parallel form: u(t) = Kp*e(t) + Ki*∫e(τ)dτ + Kd*de(t)/dt
 *
 * Discrete-time (backward Euler):
 *   u[k] = Kp * e[k] + Ki * Ts * Σe[i] + (Kd/Ts) * (e[k] - e[k-1])
 *
 * With derivative filtering (low-pass on derivative term):
 *   D[k] = (Kd/(Ts+Tf)) * (e[k]-e[k-1]) + (Tf/(Ts+Tf)) * D[k-1]
 *
 * With back-calculation anti-windup (tracking):
 *   if u_sat ≠ u_raw: I[k] += Kb * Ts * (u_sat - u_raw)
 * ========================================================================== */

/**
 * Simulate PID-controlled closed-loop step response for FOPDT plant.
 *
 * @param params      PID parameters [Kp, Ki, Kd]
 * @param plant       FOPDT plant model
 * @param sim_cfg     Simulation configuration
 * @param metrics_out Output step response metrics (can be NULL)
 * @return Performance index value (cost to be minimized)
 *
 * @note Time complexity: O(N) where N = sim_time / sim_dt
 * @note Spatial complexity: O(1) — uses fixed-size buffers for delay line
 */
double mfpo_pid_step_response(const mfpo_pid_params_t *params,
                               const mfpo_fopdt_model_t *plant,
                               const mfpo_sim_config_t *sim_cfg,
                               mfpo_step_metrics_t *metrics_out)
{
    if (!params || !plant || !sim_cfg) return 1e308; /* sentinel for error */

    double Kp = params->Kp;
    double Ki = params->Ki;
    double Kd = params->Kd;
    double K  = plant->K;
    double tau = plant->tau;
    double theta = plant->theta;

    double dt = sim_cfg->sim_dt;
    double T_end = sim_cfg->sim_time;
    double sp = sim_cfg->setpoint;
    double sp_change_t = sim_cfg->setpoint_change_time;
    double Ld = sim_cfg->load_disturbance;
    double Ld_t = sim_cfg->load_disturbance_time;
    int n_steps = (int)(T_end / dt) + 1;

    /* Anti-windup */
    int anti_windup = sim_cfg->anti_windup;
    double Kb = sim_cfg->tracking_gain; /* back-calculation gain */
    double u_min = sim_cfg->actuator_min;
    double u_max = sim_cfg->actuator_max;

    /* Delay line for dead time (circular buffer) */
    int delay_steps = (int)(theta / dt) + 1;
    if (delay_steps < 1) delay_steps = 1;
    double *delay_line = (double*)calloc((size_t)delay_steps, sizeof(double));
    if (!delay_line) return 1e308;
    int delay_idx = 0;

    /* PID state */
    double integral = 0.0;
    double prev_error = 0.0;
    double deriv_filter = 0.0;  /* derivative filter state */
    double Tf = 0.0;             /* derivative filter time constant */
    if (Kp > 1e-12) {
        /* Tf = Td/N, Td = Kd/Kp, use N=10 by default */
        double Td = Kd / Kp;
        Tf = Td / 10.0;
    }

    /* Performance index accumulators */
    double ise = 0.0, iae = 0.0, itae = 0.0, itse = 0.0;

    /* Step response metrics tracking */
    int    rise_started = 0;
    double rise_10_t = T_end, rise_90_t = T_end;
    double peak_val = -1e308;
    double peak_t = 0.0;
    int    settling_count = 0;
    int    settling_required = (int)(0.02 * T_end / dt); /* 2% of runtime */
    if (settling_required < 10) settling_required = 10;
    double settling_t = T_end;
    int    settling_found = 0;
    double final_error = 0.0;
    double process_val = 0.0;

    for (int k = 0; k < n_steps; k++) {
        double t = k * dt;

        /* Read process output from delay line (delayed by theta) */
        double y_delayed = delay_line[delay_idx];

        /* Compute error */
        double current_sp = sp;
        if (t >= sp_change_t) {
            current_sp = sp; /* step change already applied at t=0 */
            /* For load disturbance test, setpoint may change later */
        }
        double error = current_sp - y_delayed;

        /* PID computation */
        double P_term = Kp * error;

        /* Integral with anti-windup */
        integral += Ki * dt * error;
        double I_term = integral;

        /* Derivative with filtering */
        if (Kd > 1e-12 && (dt + Tf) > 1e-12) {
            double raw_deriv = (error - prev_error) / dt;
            deriv_filter = (Kd * raw_deriv * dt + Tf * deriv_filter) / (dt + Tf);
        }
        double D_term = deriv_filter;

        double u_raw = P_term + I_term + D_term;

        /* Load disturbance */
        if (t >= Ld_t) {
            u_raw += Ld;
        }

        /* Actuator saturation */
        double u_sat = u_raw;
        if (u_sat > u_max) u_sat = u_max;
        if (u_sat < u_min) u_sat = u_min;

        /* Back-calculation anti-windup */
        if (anti_windup && Kp > 1e-12) {
            double u_diff = u_sat - u_raw;
            integral += Kb * dt * u_diff;
        }

        /* Plant dynamics: FOPDT — Euler integration for 1st order */
        double y_plant = 0.0;
        if (tau > 1e-12) {
            double dy = (K * u_sat - y_delayed) / tau;
            y_plant = y_delayed + dy * dt; /* forward Euler */
        } else {
            /* Pure gain (no dynamics, tau ≈ 0) */
            y_plant = K * u_sat;
        }

        /* Store in delay line */
        delay_line[delay_idx] = y_plant;
        delay_idx = (delay_idx + 1) % delay_steps;

        /* Performance index accumulation */
        double abs_err = fabs(error);
        double sqr_err = error * error;
        ise  += sqr_err * dt;
        iae  += abs_err * dt;
        itae += t * abs_err * dt;
        itse += t * sqr_err * dt;

        /* Step response metrics */
        if (t >= 0.1) { /* skip initial transient */
            /* Rise time */
            if (!rise_started && y_plant >= 0.1 * sp) {
                rise_started = 1;
                rise_10_t = t;
            }
            if (rise_started && y_plant >= 0.9 * sp && rise_90_t > T_end - dt) {
                rise_90_t = t;
            }

            /* Overshoot / peak */
            if (y_plant > peak_val) {
                peak_val = y_plant;
                peak_t = t;
            }

            /* Settling time: staying within ±2% of setpoint */
            if (fabs(y_plant - sp) < 0.02 * fabs(sp)) {
                if (!settling_found) {
                    settling_count++;
                    if (settling_count >= settling_required) {
                        settling_t = t - settling_required * dt;
                        settling_found = 1;
                    }
                }
            } else {
                settling_count = 0;
                settling_found = 0;
            }
        }

        prev_error = error;
        process_val = y_plant;
    }

    /* Final error */
    final_error = sp - process_val;

    free(delay_line);

    /* Fill metrics if requested */
    if (metrics_out) {
        metrics_out->rise_time = (rise_90_t - rise_10_t);
        metrics_out->settling_time = settling_t;
        metrics_out->overshoot_pct = (peak_val > sp && sp > 1e-12) ?
            ((peak_val - sp) / sp * 100.0) : 0.0;
        metrics_out->peak_time = peak_t;
        metrics_out->steady_state_error = final_error;
        metrics_out->iae = iae;
        metrics_out->ise = ise;
    }

    /* Return performance index based on config */
    switch (sim_cfg->perf_index) {
        case MFPO_ISE:  return ise;
        case MFPO_IAE:  return iae;
        case MFPO_ITAE: return itae;
        case MFPO_ITSE: return itse;
        case MFPO_MSD:  return (n_steps > 0) ? ise / (double)n_steps : ise;
        default:        return iae;
    }
}

/* ==========================================================================
 * L6: Canonical Problem — Second-Order Plant Simulation
 *
 * SOPDT transfer function:
 *   G(s) = K * ω_n² / (s² + 2ζω_n s + ω_n²) * e^{-θs}
 *
 * State-space realization (controllable canonical form):
 *   dx₁/dt = x₂
 *   dx₂/dt = -ω_n² * x₁ - 2ζω_n * x₂ + K * ω_n² * u
 *   y = x₁
 * ========================================================================== */

double mfpo_pid_step_response_sopdt(const mfpo_pid_params_t *params,
                                     const mfpo_sopdt_model_t *plant,
                                     const mfpo_sim_config_t *sim_cfg,
                                     mfpo_step_metrics_t *metrics_out)
{
    if (!params || !plant || !sim_cfg) return 1e308;

    double Kp = params->Kp, Ki = params->Ki, Kd = params->Kd;
    double K = plant->K, tau1 = plant->tau1, theta = plant->theta;
    double zeta, wn;

    if (plant->use_zeta) {
        zeta = plant->zeta;
        wn = 1.0 / tau1; /* tau1 as 1/wn in this mode */
    } else {
        double tau2 = plant->tau2;
        /* From standard form: s² + 2ζωn s + ωn² = (τ₁s+1)(τ₂s+1) = τ₁τ₂s² + (τ₁+τ₂)s + 1 */
        wn = (tau1 * tau2 > 1e-12) ? 1.0 / sqrt(tau1 * tau2) : 1.0;
        zeta = (tau1 + tau2) * wn / 2.0;
    }

    double dt = sim_cfg->sim_dt;
    double T_end = sim_cfg->sim_time;
    double sp = sim_cfg->setpoint;
    int n_steps = (int)(T_end / dt) + 1;

    int delay_steps = (int)(theta / dt) + 1;
    if (delay_steps < 1) delay_steps = 1;
    double *delay_line = (double*)calloc((size_t)delay_steps, sizeof(double));
    if (!delay_line) return 1e308;
    int delay_idx = 0;

    double integral = 0.0, prev_error = 0.0, deriv_filter = 0.0;
    double Tf = 0.0;
    if (Kp > 1e-12) { double Td = Kd / Kp; Tf = Td / 10.0; }

    double ise = 0.0, iae = 0.0, itae = 0.0;
    /* SOPDT state: x1=y, x2=dy/dt */
    double x1 = 0.0, x2 = 0.0;

    for (int k = 0; k < n_steps; k++) {
        double t = k * dt;
        double y_delayed = delay_line[delay_idx];

        double error = sp - y_delayed;
        double P_term = Kp * error;
        integral += Ki * dt * error;
        double I_term = integral;
        if (Kd > 1e-12 && (dt + Tf) > 1e-12) {
            double raw_deriv = (error - prev_error) / dt;
            deriv_filter = (Kd * raw_deriv * dt + Tf * deriv_filter) / (dt + Tf);
        }
        double D_term = deriv_filter;
        double u_raw = P_term + I_term + D_term;

        double u_sat = u_raw;
        if (u_sat > sim_cfg->actuator_max) u_sat = sim_cfg->actuator_max;
        if (u_sat < sim_cfg->actuator_min) u_sat = sim_cfg->actuator_min;

        /* SOPDT state update via forward Euler */
        double dx1 = x2;
        double dx2 = -wn * wn * x1 - 2.0 * zeta * wn * x2 + K * wn * wn * u_sat;
        double y_new = x1;

        x1 += dx1 * dt;
        x2 += dx2 * dt;

        delay_line[delay_idx] = y_new;
        delay_idx = (delay_idx + 1) % delay_steps;

        double abs_err = fabs(error), sqr_err = error * error;
        ise  += sqr_err * dt;
        iae  += abs_err * dt;
        itae += t * abs_err * dt;

        prev_error = error;
    }

    free(delay_line);

    if (metrics_out) {
        memset(metrics_out, 0, sizeof(mfpo_step_metrics_t));
        metrics_out->iae = iae;
        metrics_out->ise = ise;
    }

    switch (sim_cfg->perf_index) {
        case MFPO_ISE:  return ise;
        case MFPO_IAE:  return iae;
        case MFPO_ITAE: return itae;
        default:        return iae;
    }
}

/* ==========================================================================
 * L2: Convenience — Create Default Simulation Config
 * ========================================================================== */

/**
 * Initialize simulation configuration with sensible defaults for a
 * unit step response test over 20 seconds with 0.01s timestep.
 */
void mfpo_sim_config_default(mfpo_sim_config_t *cfg)
{
    if (!cfg) return;
    cfg->sim_time         = 20.0;
    cfg->sim_dt           = 0.01;
    cfg->setpoint         = 1.0;
    cfg->setpoint_change_time = 1.0;
    cfg->load_disturbance      = 0.0;
    cfg->load_disturbance_time = 10.0;
    cfg->perf_index       = MFPO_IAE;
    cfg->actuator_min     = -10.0;
    cfg->actuator_max     = 10.0;
    cfg->anti_windup      = 1;
    cfg->tracking_gain    = 1.0;
}

/* ==========================================================================
 * L1: Vector Operations for 3D Parameter Space
 * ========================================================================== */

/** Euclidean distance between two 3D points */
double mfpo_vec3_distance(const double a[3], const double b[3])
{
    double dx = a[0] - b[0];
    double dy = a[1] - b[1];
    double dz = a[2] - b[2];
    return sqrt(dx*dx + dy*dy + dz*dz);
}

/** Copy 3-vector src → dst */
void mfpo_vec3_copy(const double src[3], double dst[3])
{
    dst[0] = src[0];
    dst[1] = src[1];
    dst[2] = src[2];
}

/** Scale 3-vector in-place */
void mfpo_vec3_scale(double v[3], double s)
{
    v[0] *= s;
    v[1] *= s;
    v[2] *= s;
}

/** Add two 3-vectors: res = a + b */
void mfpo_vec3_add(const double a[3], const double b[3], double res[3])
{
    res[0] = a[0] + b[0];
    res[1] = a[1] + b[1];
    res[2] = a[2] + b[2];
}

/** Subtract two 3-vectors: res = a - b */
void mfpo_vec3_sub(const double a[3], const double b[3], double res[3])
{
    res[0] = a[0] - b[0];
    res[1] = a[1] - b[1];
    res[2] = a[2] - b[2];
}

/** L2 norm of 3-vector */
double mfpo_vec3_norm(const double v[3])
{
    return sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
}

/** Dot product of two 3-vectors */
double mfpo_vec3_dot(const double a[3], const double b[3])
{
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

/** Linear interpolation between two 3-vectors */
void mfpo_vec3_lerp(const double a[3], const double b[3], double t, double res[3])
{
    res[0] = a[0] + t * (b[0] - a[0]);
    res[1] = a[1] + t * (b[1] - a[1]);
    res[2] = a[2] + t * (b[2] - a[2]);
}

/* ==========================================================================
 * L2: Pseudo-Random Number Generator (Linear Congruential Generator)
 *
 * LCG parameters from Numerical Recipes (Park & Miller minimal standard):
 *   X_{n+1} = (16807 * X_n) mod (2^31 - 1)
 * Period: 2^31 - 2 ≈ 2.1×10^9
 *
 * Provides reproducible stochasticity for optimization algorithms.
 * ========================================================================== */

static unsigned int mfpo_lcg_state = 123456789u;

void mfpo_rand_seed(unsigned int seed)
{
    mfpo_lcg_state = (seed != 0) ? seed : 123456789u;
}

/** Generate uniform random number in [0, 1) using LCG */
double mfpo_rand_uniform(void)
{
    mfpo_lcg_state = (unsigned int)(((unsigned long long)mfpo_lcg_state * 16807ull) % 2147483647ull);
    return (double)mfpo_lcg_state / 2147483647.0;
}

/** Generate Gaussian random number using Box-Muller transform */
double mfpo_rand_gaussian(void)
{
    double u1 = mfpo_rand_uniform();
    double u2 = mfpo_rand_uniform();
    /* Avoid log(0) */
    if (u1 < 1e-12) u1 = 1e-12;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

/** Generate Bernoulli ±1 with equal probability */
double mfpo_rand_bernoulli(void)
{
    return (mfpo_rand_uniform() < 0.5) ? -1.0 : 1.0;
}

/** Generate random PID parameters within bounds */
void mfpo_rand_pid_params(mfpo_pid_params_t *p, const mfpo_param_bounds_t *b)
{
    if (!p || !b) return;
    p->Kp = b->Kp_min + mfpo_rand_uniform() * (b->Kp_max - b->Kp_min);
    p->Ki = b->Ki_min + mfpo_rand_uniform() * (b->Ki_max - b->Ki_min);
    p->Kd = b->Kd_min + mfpo_rand_uniform() * (b->Kd_max - b->Kd_min);
}

/* ==========================================================================
 * L4: FOPDT Model from Step Test (Area Method)
 *
 * Given process reaction curve data, fit a FOPDT model using the
 * area method (Astrom & Hagglund, 1995, Section 2.7):
 *
 *   K = Δy / Δu (static gain)
 *   T_ar = ∫_0^∞ (y_ss - y(t)) / Δy dt  (average residence time)
 *   τ + θ = T_ar
 *   τ = e * T_ar / θ determined via tangent method
 *
 * This provides a model for simulation-based evaluation, not for
 * the optimization itself (which remains model-free).
 * ========================================================================== */

/**
 * Estimate FOPDT parameters from step response data using the
 * two-point method (Sundaresan & Krishnaswamy, 1978).
 *
 * @param t        Time vector
 * @param y        Output vector
 * @param n        Number of data points
 * @param y0       Initial output
 * @param du       Input step magnitude
 * @param model    Output FOPDT model
 * @return 0 on success, -1 if data insufficient
 */
int mfpo_fopdt_estimate(const double *t, const double *y, int n,
                         double y0, double du, mfpo_fopdt_model_t *model)
{
    if (!t || !y || !model || n < 10 || fabs(du) < 1e-12) return -1;

    /* Find steady-state gain */
    double y_ss = y[0];
    /* Average last 20% of data for steady state estimate */
    int n_avg = n / 5;
    if (n_avg < 3) n_avg = 3;
    double sum_y = 0.0;
    for (int i = n - n_avg; i < n; i++) sum_y += y[i];
    y_ss = sum_y / (double)n_avg;

    model->K = (y_ss - y0) / du;

    if (fabs(model->K) < 1e-12) return -1;

    /* Find times at 28.3% and 63.2% of final value (two-point method) */
    double y_283 = y0 + 0.283 * (y_ss - y0);
    double y_632 = y0 + 0.632 * (y_ss - y0);

    double t_283 = t[n-1], t_632 = t[n-1];
    int found_283 = 0, found_632 = 0;

    for (int i = 1; i < n; i++) {
        if (!found_283 && y[i] >= y_283) {
            /* Linear interpolation */
            double frac = (y_283 - y[i-1]) / (y[i] - y[i-1] + 1e-12);
            t_283 = t[i-1] + frac * (t[i] - t[i-1]);
            found_283 = 1;
        }
        if (!found_632 && y[i] >= y_632) {
            double frac = (y_632 - y[i-1]) / (y[i] - y[i-1] + 1e-12);
            t_632 = t[i-1] + frac * (t[i] - t[i-1]);
            found_632 = 1;
        }
        if (found_283 && found_632) break;
    }

    if (!found_283 || !found_632) return -1;

    /* For FOPDT: t_28.3% = θ + τ/3, t_63.2% = θ + τ */
    /* Solving: τ = 1.5 * (t_63.2% - t_28.3%) */
    model->tau = 1.5 * (t_632 - t_283);
    model->theta = t_632 - model->tau;

    if (model->tau < 0.0) model->tau = 0.01;
    if (model->theta < 0.0) model->theta = 0.0;

    return 0;
}

/* ==========================================================================
 * L3: Default FOPDT Plant — Canonical Test Case
 *
 * Process with K=1, τ=2, θ=0.5 — a typical "lag-dominant" process
 * commonly used in PID tuning benchmarks.
 * ========================================================================== */

void mfpo_fopdt_default(mfpo_fopdt_model_t *plant)
{
    if (!plant) return;
    plant->K     = 1.0;
    plant->tau   = 2.0;
    plant->theta = 0.5;
}

/* ==========================================================================
 * L4: SIMC Tuning Rule (Skogestad 2003) — Reference Baseline
 *
 * Provides a model-based baseline to compare model-free optimization
 * against. The SIMC rule gives:
 *
 *   Kc = τ / (K * (θ + τ_c))
 *   τ_I = min(τ, 4*(θ + τ_c))
 *   τ_D = 0  (for PI control)
 *
 * τ_c is the desired closed-loop time constant (τ_c = θ is recommended).
 * ========================================================================== */

void mfpo_simc_tune(const mfpo_fopdt_model_t *plant, double tau_c,
                    mfpo_pid_params_t *params)
{
    if (!plant || !params) return;
    double K = plant->K, tau = plant->tau, theta = plant->theta;

    if (fabs(K) < 1e-12) { params->Kp = 0; params->Ki = 0; params->Kd = 0; return; }

    double Kc = tau / (K * (theta + tau_c));
    double Ti = (tau < 4.0 * (theta + tau_c)) ? tau : (4.0 * (theta + tau_c));

    params->Kp = Kc;
    params->Ki = (Ti > 1e-12) ? (Kc / Ti) : 0.0;
    params->Kd = 0.0; /* SIMC PI; add D for lag-dominant */
}

/* ==========================================================================
 * L4: Ziegler-Nichols Ultimate Gain Method — Reference Baseline
 *
 * Ku = ultimate gain (gain at which system oscillates with constant amplitude)
 * Pu = ultimate period
 *
 * Classic ZN tuning:
 *   P:  Kp = 0.5*Ku
 *   PI: Kp = 0.45*Ku, Ti = Pu/1.2
 *   PID: Kp = 0.6*Ku, Ti = Pu/2, Td = Pu/8
 * ========================================================================== */

void mfpo_zn_tune(double Ku, double Pu, mfpo_pid_params_t *params)
{
    if (!params) return;
    params->Kp = 0.6 * Ku;
    double Ti = Pu / 2.0;
    double Td = Pu / 8.0;
    params->Ki = (Ti > 1e-12) ? (params->Kp / Ti) : 0.0;
    params->Kd = params->Kp * Td;
}

/* ==========================================================================
 * L2: Cost Function Wrappers — Connect Optimization to PID Simulation
 * ========================================================================== */

/** Optimization context bundling plant model and simulation config */
typedef struct {
    mfpo_fopdt_model_t plant;
    mfpo_sim_config_t  sim;
} mfpo_opt_context_t;

/** Standard objective: simulate PID and return cost */
double mfpo_default_objective(const mfpo_pid_params_t *params, void *userdata)
{
    mfpo_opt_context_t *ctx = (mfpo_opt_context_t*)userdata;
    if (!ctx) return 1e308;
    /* Penalize invalid parameters */
    if (params->Kp < -1e6 || params->Kp > 1e6) return 1e308;
    if (params->Ki < -1e6 || params->Ki > 1e6) return 1e308;
    if (params->Kd < -1e6 || params->Kd > 1e6) return 1e308;
    /* Non-negative gains typical but not enforced here */
    return mfpo_pid_step_response(params, &ctx->plant, &ctx->sim, NULL);
}

/** Create default optimization context */
mfpo_opt_context_t* mfpo_opt_context_create(void)
{
    mfpo_opt_context_t *ctx = (mfpo_opt_context_t*)malloc(sizeof(mfpo_opt_context_t));
    if (!ctx) return NULL;
    mfpo_fopdt_default(&ctx->plant);
    mfpo_sim_config_default(&ctx->sim);
    return ctx;
}

void mfpo_opt_context_free(mfpo_opt_context_t *ctx)
{
    free(ctx);
}
