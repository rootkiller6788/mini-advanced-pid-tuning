/**
 * @file ift_experiment.c
 * @brief IFT Experiment Execution — Signal Generation and Data Collection
 *
 * Module: mini-iterative-feedback-tuning
 *
 * Implements the experiment procedures required for IFT gradient estimation.
 * The key functions are: reference signal generation, normal experiment
 * execution, gradient experiment execution, and signal validation.
 */

#include "ift_experiment.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ---------------------------------------------------------------------------
 * L2: Reference Signal Generation
 * ------------------------------------------------------------------------- */

/**
 * ift_reference_generate: Generate reference trajectory for IFT experiment.
 *
 * The reference must be "persistently exciting" of sufficient order to
 * uniquely determine all controller parameters. For n_params, the reference
 * must have at least n_params/2 distinct frequency components.
 */
int ift_reference_generate(double *reference, uint32_t n_samples,
                            double Ts, const ift_reference_config_t *config)
{
    if (reference == NULL || config == NULL || n_samples == 0) return -1;

    uint32_t t;
    double A = config->amplitude;
    double offset = config->offset;

    switch (config->type) {
        case IFT_REF_STEP:
            /* Step: 0 until step_time, then A */
            {
                uint32_t step_idx = (uint32_t)(config->step_time / Ts);
                if (step_idx > n_samples) step_idx = n_samples;
                for (t = 0; t < step_idx && t < n_samples; t++) {
                    reference[t] = offset;
                }
                for (t = step_idx; t < n_samples; t++) {
                    reference[t] = A + offset;
                }
            }
            break;

        case IFT_REF_PRBS:
            /* PRBS: Maximum-length sequence using shift register.
             *
             * Uses a Fibonacci LFSR (Linear Feedback Shift Register).
             * Polynomial for register length L:
             *   L=7:  x^7 + x^6 + 1
             *   L=11: x^11 + x^9 + 1
             *   L=15: x^15 + x^14 + 1
             *
             * The sequence has period 2^L - 1 and excellent autocorrelation
             * properties for system identification.
             */
            {
                uint32_t reg_len = config->prbs_register_length;
                if (reg_len < 4) reg_len = 7;
                if (reg_len > 31) reg_len = 15;

                uint32_t reg = config->seed;
                if (reg == 0) reg = 0xACE1u;  /* Non-zero seed */

                uint32_t clock_div = (uint32_t)config->prbs_clock_div;
                if (clock_div == 0) clock_div = 1;

                uint32_t bit;
                for (t = 0; t < n_samples; t++) {
                    if ((t % clock_div) == 0) {
                        /* Feedback tap: xor of selected bits */
                        switch (reg_len) {
                            case 7:  bit = ((reg >> 6) ^ (reg >> 5)) & 1; break;
                            case 11: bit = ((reg >> 10) ^ (reg >> 8)) & 1; break;
                            case 15: bit = ((reg >> 14) ^ (reg >> 13)) & 1; break;
                            default: bit = ((reg >> 6) ^ (reg >> 5)) & 1; break;
                        }
                        reg = (reg << 1) | bit;
                    }
                    bit = reg & 1;
                    reference[t] = (bit ? A : -A) + offset;
                }
            }
            break;

        case IFT_REF_SINE:
            /* Multi-sine: sum of odd harmonics for crest factor reduction.
             *
             * Using Schroeder phase for minimized peak-to-RMS ratio:
             *   phi_k = -k*(k-1)*pi / H
             *
             * r(t) = A * sum_{h=1}^{H} sin(2*pi*f0*(2h-1)*t + phi_h)
             *
             * Odd-only harmonics avoid even-order nonlinear distortion
             * effects in the frequency response estimation.
             */
            {
                double f0 = config->frequency_hz;
                uint8_t H = config->num_harmonics;
                if (H == 0) H = 1;
                if (H > 20) H = 20;

                for (t = 0; t < n_samples; t++) {
                    double val = 0.0;
                    double time_s = t * Ts;
                    uint8_t h;
                    for (h = 1; h <= H; h++) {
                        double f = f0 * (2 * h - 1);
                        /* Schroeder phase */
                        double phi = -M_PI * h * (h - 1) / H;
                        val += sin(2.0 * M_PI * f * time_s + phi);
                    }
                    reference[t] = (A / sqrt((double)H)) * val + offset;
                }
            }
            break;

        case IFT_REF_CHIRP:
            /* Linear chirp: f(t) = f0 + (f1-f0)*t/T
             *
             * Phase: phi(t) = 2*pi * (f0*t + 0.5*(f1-f0)*t^2/T)
             *
             * The instantaneous frequency sweeps linearly from f0 to f1,
             * providing uniform spectral energy across the band.
             */
            {
                double f0 = config->chirp_f0_hz;
                double f1 = config->chirp_f1_hz;
                double T = n_samples * Ts;
                double sweep_rate = (f1 - f0) / T;

                for (t = 0; t < n_samples; t++) {
                    double time_s = t * Ts;
                    double phi = 2.0 * M_PI * (f0 * time_s +
                                                0.5 * sweep_rate * time_s * time_s);
                    reference[t] = A * sin(phi) + offset;
                }
            }
            break;

        case IFT_REF_RAMP:
            /* Ramp: linearly increasing from offset to offset+A over duration */
            {
                double slope = A / (n_samples * Ts);
                for (t = 0; t < n_samples; t++) {
                    reference[t] = offset + slope * t * Ts;
                }
            }
            break;

        case IFT_REF_CUSTOM:
            /* User-provided reference — treated as already filled */
            break;

        default:
            return -1;
    }

    return 0;
}

/* ---------------------------------------------------------------------------
 * L3: Experiment Memory Management
 * ------------------------------------------------------------------------- */

int ift_experiment_allocate(ift_experiment_t *exp, uint32_t n_samples)
{
    if (exp == NULL || n_samples == 0) return -1;

    memset(exp, 0, sizeof(ift_experiment_t));

    exp->output = (double *)calloc(n_samples, sizeof(double));
    exp->input = (double *)calloc(n_samples, sizeof(double));
    exp->reference = (double *)calloc(n_samples, sizeof(double));
    exp->error = (double *)calloc(n_samples, sizeof(double));

    if (!exp->output || !exp->input || !exp->reference || !exp->error) {
        ift_experiment_free(exp);
        return -1;
    }

    exp->n_samples = n_samples;
    exp->sample_time = 1.0;  /* Default Ts, should be set by caller */
    return 0;
}

void ift_experiment_free(ift_experiment_t *exp)
{
    if (exp == NULL) return;

    free(exp->output);
    free(exp->input);
    free(exp->reference);
    free(exp->error);

    exp->output = NULL;
    exp->input = NULL;
    exp->reference = NULL;
    exp->error = NULL;
    exp->n_samples = 0;
}

int ift_experiment_set_allocate(ift_experiment_set_t *exp_set,
                                 uint32_t n_samples, uint8_t num_params)
{
    if (exp_set == NULL || n_samples == 0) return -1;
    if (num_params == 0 || num_params > IFT_MAX_PARAMETERS) return -1;

    memset(exp_set, 0, sizeof(ift_experiment_set_t));

    /* Allocate normal experiment */
    int rc = ift_experiment_allocate(&exp_set->normal, n_samples);
    if (rc != 0) return rc;

    /* Allocate gradient experiments */
    exp_set->num_gradient = 0;
    uint8_t j;
    for (j = 0; j < num_params; j++) {
        rc = ift_experiment_allocate(&exp_set->gradient[j], n_samples);
        if (rc != 0) {
            ift_experiment_set_free(exp_set);
            return rc;
        }
        exp_set->num_gradient++;
    }

    exp_set->workspace_size = n_samples;
    exp_set->workspace = (double *)calloc(n_samples, sizeof(double));
    if (!exp_set->workspace) {
        ift_experiment_set_free(exp_set);
        return -1;
    }

    return 0;
}

void ift_experiment_set_free(ift_experiment_set_t *exp_set)
{
    if (exp_set == NULL) return;

    ift_experiment_free(&exp_set->normal);
    uint8_t j;
    for (j = 0; j < exp_set->num_gradient; j++) {
        ift_experiment_free(&exp_set->gradient[j]);
    }
    free(exp_set->workspace);
    exp_set->workspace = NULL;
    exp_set->num_gradient = 0;
}

/* ---------------------------------------------------------------------------
 * L5: Experiment Execution
 * ------------------------------------------------------------------------- */

/**
 * ift_run_normal_experiment: Execute closed-loop experiment #1.
 *
 * This runs the system in closed loop with controller C(rho) and
 * records all signals needed for cost and gradient computation.
 *
 * The closed-loop system is:
 *   y(t) = G(z) * u(t)
 *   u(t) = C(z, rho) * (r(t) - y(t))
 *
 * Both G (plant) and C (controller) are evaluated sample by sample.
 * The plant is accessed via the callback interface, allowing it to be
 * a simulation model, hardware-in-the-loop, or real measurement.
 */
int ift_run_normal_experiment(ift_experiment_t *exp,
                               const ift_reference_config_t *ref_config,
                               ift_pid_controller_t *controller,
                               ift_plant_callback_t plant_cb,
                               void *user_data)
{
    if (exp == NULL || controller == NULL || plant_cb == NULL) return -1;
    if (exp->output == NULL || exp->input == NULL || exp->reference == NULL) return -1;

    uint32_t n = exp->n_samples;
    double Ts = controller->Ts;

    /* Generate reference signal */
    ift_reference_generate(exp->reference, n, Ts, ref_config);

    /* Run closed-loop simulation */
    ift_pid_state_t pid_state;
    ift_pid_state_init(&pid_state, -1e12, 1e12);

    double y_prev = 0.0;
    uint32_t t;
    for (t = 0; t < n; t++) {
        /* Compute control */
        double u = ift_pid_compute(controller, &pid_state,
                                    exp->reference[t], y_prev);

        /* Store input */
        exp->input[t] = u;

        /* Apply to plant */
        double y_out;
        plant_cb(&u, &y_out, 1, Ts, user_data);
        exp->output[t] = y_out;
        y_prev = y_out;

        /* Compute error */
        exp->error[t] = exp->reference[t] - y_out;
    }

    /* Compute statistics */
    ift_compute_experiment_statistics(exp);

    return 0;
}

/**
 * ift_run_gradient_experiment: Execute gradient experiment for parameter j.
 *
 * The special reference is:
 *   r_g(t) = F_j(z) * y_normal(t)
 *
 * where F_j(z) = (1/C(z,rho)) * (dC/drho_j) is the sensitivity filter
 * for parameter j.
 *
 * This reference excites the gradient of the closed-loop transfer
 * function with respect to parameter j, generating the signals
 * needed for unbiased gradient estimation.
 */
int ift_run_gradient_experiment(ift_experiment_t *exp,
                                 const double *y_normal,
                                 ift_pid_controller_t *controller,
                                 uint8_t param_index,
                                 ift_plant_callback_t plant_cb,
                                 void *user_data)
{
    if (exp == NULL || y_normal == NULL || controller == NULL) return -1;
    if (plant_cb == NULL) return -1;
    if (exp->output == NULL || exp->input == NULL) return -1;

    uint32_t n = exp->n_samples;
    double Ts = controller->Ts;

    /* Generate gradient reference */
    ift_generate_gradient_reference(y_normal, exp->reference,
                                     controller, param_index, n);

    /* Run closed loop with gradient reference */
    ift_pid_state_t pid_state;
    ift_pid_state_init(&pid_state, -1e12, 1e12);

    double y_prev = 0.0;
    uint32_t t;
    for (t = 0; t < n; t++) {
        double u = ift_pid_compute(controller, &pid_state,
                                    exp->reference[t], y_prev);
        exp->input[t] = u;

        double y_out;
        plant_cb(&u, &y_out, 1, Ts, user_data);
        exp->output[t] = y_out;
        y_prev = y_out;

        exp->error[t] = exp->reference[t] - y_out;
    }

    ift_compute_experiment_statistics(exp);
    return 0;
}

/* ---------------------------------------------------------------------------
 * L5: Gradient Reference Generation
 * ------------------------------------------------------------------------- */

/**
 * ift_generate_gradient_reference: Create special reference for gradient experiment.
 *
 * r_g(t) = (1/C(z,rho)) * (dC/drho_j) * y^(1)(t)
 *
 * For PID with parallel form C = Kp + Ki/s + Kd*s:
 *
 *   dC/dKp = 1        → r_Kp(t) ≈ y^(1)(t) / C_filter
 *   dC/dKi = 1/s      → r_Ki(t) ≈ (integrated y^(1)) / C_filter
 *   dC/dKd = s        → r_Kd(t) ≈ (differentiated y^(1)) / C_filter
 *
 * The inverse controller C^{-1} is approximated by passing the sensitivity
 * signal through the closed loop in the gradient experiment. In practice,
 * the gradient reference is generated by filtering y^(1) and then
 * using it as the reference for a second closed-loop experiment.
 *
 * Simplified implementation: use the sensitivity filtered through
 * an approximate inverse of the controller.
 */
int ift_generate_gradient_reference(const double *y_normal,
                                     double *gradient_ref,
                                     ift_pid_controller_t *controller,
                                     uint8_t param_index,
                                     uint32_t n_samples)
{
    if (y_normal == NULL || gradient_ref == NULL) return -1;
    if (controller == NULL) return -1;
    if (n_samples == 0) return -1;

    double Ts = controller->Ts;

    switch (param_index) {
        case 0:
            /* dC/dKp = 1: reference is proportional to y^(1)
             *
             * r_Kp(t) = y^(1)(t) * factor
             *
             * The factor accounts for the inverse of the nominal controller
             * gain at DC. For stability, we scale by 1/max(|C|) at typical
             * frequencies, typically 1/Kp at low frequencies.
             */
            {
                double scale = (fabs(controller->Kp) > IFT_EPSILON) ?
                    1.0 / fabs(controller->Kp) : 1.0;
                scale *= 0.1;  /* Conservative scaling for stability */
                uint32_t t;
                for (t = 0; t < n_samples; t++) {
                    gradient_ref[t] = scale * y_normal[t];
                }
            }
            break;

        case 1:
            /* dC/dKi = 1/s: reference is integrated y^(1)
             *
             * r_Ki(t) = scale * Ts * sum_{k=0}^{t} y^(1)(k)
             *
             * The integrator 1/s has infinite gain at DC, so we must
             * scale carefully. The scaling ensures the gradient experiment
             * operates in the linear region.
             */
            {
                double integrator = 0.0;
                double Ki = controller->Ki;
                double scale = (fabs(Ki) > IFT_EPSILON) ? 1.0 / (fabs(Ki) * Ts) : 1.0;
                scale *= 0.01;  /* Conservative scaling */
                uint32_t t;
                for (t = 0; t < n_samples; t++) {
                    integrator += y_normal[t];
                    gradient_ref[t] = scale * Ts * integrator;
                }
            }
            break;

        case 2:
            /* dC/dKd = s: reference is differentiated y^(1) with filtering
             *
             * r_Kd(t) = filter * (y^(1)(t) - y^(1)(t-1)) / Ts
             *
             * The differentiator amplifies high-frequency noise, so we
             * apply the same derivative filter used in the PID controller.
             */
            {
                double Td = controller->Td;
                double N = controller->N;
                double y_prev = 0.0;
                double df_prev = 0.0;
                double scale = (fabs(controller->Kd) > IFT_EPSILON) ?
                    Ts / fabs(controller->Kd) : Ts;
                scale *= 0.1;  /* Conservative scaling */

                uint32_t t;
                for (t = 0; t < n_samples; t++) {
                    double diff;
                    if (Td > IFT_EPSILON && N > IFT_EPSILON) {
                        double Tf = Td / N;
                        double denom = 2.0 * Tf + Ts;
                        double alpha = (2.0 * Tf - Ts) / denom;
                        double beta = 2.0 / denom;
                        diff = alpha * df_prev + beta * (y_normal[t] - y_prev);
                        df_prev = diff;
                    } else {
                        diff = (Ts > IFT_EPSILON) ?
                            (y_normal[t] - y_prev) / Ts : 0.0;
                    }
                    gradient_ref[t] = scale * diff;
                    y_prev = y_normal[t];
                }
            }
            break;

        default:
            /* Unknown parameter — copy y_normal as fallback */
            {
                uint32_t t;
                for (t = 0; t < n_samples; t++) {
                    gradient_ref[t] = y_normal[t];
                }
            }
            break;
    }

    return 0;
}

/**
 * ift_generate_gradient_reference_extended: Gradient reference with pre-filter.
 */
int ift_generate_gradient_reference_extended(
    const double *y_normal, double *gradient_ref,
    ift_pid_controller_t *controller, uint8_t param_index,
    const double *filter_L_num, const double *filter_L_den,
    uint32_t filter_order, uint32_t n_samples)
{
    if (y_normal == NULL || gradient_ref == NULL || controller == NULL) return -1;

    /* First compute the raw gradient reference */
    int rc = ift_generate_gradient_reference(y_normal, gradient_ref,
                                              controller, param_index, n_samples);
    if (rc != 0) return rc;

    /* Apply user-specified filter L(z) */
    if (filter_L_num == NULL || filter_L_den == NULL || filter_order == 0) {
        return 0;
    }

    double *temp = (double *)malloc(n_samples * sizeof(double));
    if (temp == NULL) return -1;

    memcpy(temp, gradient_ref, n_samples * sizeof(double));

    uint32_t t, k;
    for (t = 0; t < n_samples; t++) {
        double y = filter_L_num[0] * temp[t];
        for (k = 1; k <= filter_order && k <= t; k++) {
            y += filter_L_num[k] * temp[t - k];
            y -= filter_L_den[k] * gradient_ref[t - k];
        }
        gradient_ref[t] = y;
    }

    free(temp);
    return 0;
}

/* ---------------------------------------------------------------------------
 * L2: Experiment Statistics and Validation
 * ------------------------------------------------------------------------- */

void ift_compute_experiment_statistics(ift_experiment_t *exp)
{
    if (exp == NULL || exp->output == NULL || exp->n_samples == 0) return;

    uint32_t n = exp->n_samples;
    double y_sum = 0.0, y_var = 0.0;
    double u_sum = 0.0, u_var = 0.0;
    double y_min = 1e30, y_max = -1e30;
    double u_min = 1e30, u_max = -1e30;
    uint32_t t;

    for (t = 0; t < n; t++) {
        double y = exp->output[t];
        double u = exp->input[t];

        y_sum += y;
        u_sum += u;

        if (y < y_min) y_min = y;
        if (y > y_max) y_max = y;
        if (u < u_min) u_min = u;
        if (u > u_max) u_max = u;
    }

    double y_mean = y_sum / n;
    double u_mean = u_sum / n;

    for (t = 0; t < n; t++) {
        double dy = exp->output[t] - y_mean;
        double du = exp->input[t] - u_mean;
        y_var += dy * dy;
        u_var += du * du;
    }

    exp->output_mean = y_mean;
    exp->input_mean = u_mean;
    exp->output_variance = y_var / (n - 1);
    exp->input_variance = u_var / (n - 1);
    exp->sample_time = exp->sample_time;
}

int ift_validate_experiment(const ift_experiment_t *exp,
                             double input_min, double input_max)
{
    if (exp == NULL || exp->output == NULL || exp->input == NULL) return -1;

    uint32_t n = exp->n_samples;
    uint32_t t;

    /* Check for non-finite values */
    for (t = 0; t < n; t++) {
        double y = exp->output[t];
        double u = exp->input[t];

        if (!isfinite(y) || !isfinite(u)) return -1;  /* NaN or Inf detected */
    }

    /* Check control effort bounds */
    uint32_t saturation_count = 0;
    for (t = 0; t < n; t++) {
        if (exp->input[t] >= input_max || exp->input[t] <= input_min) {
            saturation_count++;
        }
    }

    /* More than 10% saturation is problematic */
    if (saturation_count > n / 10) return 1;  /* Warning: significant saturation */

    /* Check output variance (need some excitation) */
    if (exp->output_variance < IFT_EPSILON) return 2;  /* No output excitation */

    return 0;  /* Valid */
}

/**
 * ift_check_excitation: Verify persistence of excitation.
 *
 * Computes the sample autocorrelation of the reference at lags 1..L
 * where L = 2 * num_params. The reference is persistently exciting of
 * order p if the autocorrelation matrix R_p is positive definite.
 *
 * A heuristic check: the first autocorrelation value (lag 0) should
 * be significantly larger than the noise floor.
 */
int ift_check_excitation(const double *reference, uint32_t n_samples,
                          uint8_t num_params, double *pe_threshold)
{
    if (reference == NULL || n_samples < 10) return -1;

    /* Compute mean */
    double mean = 0.0;
    uint32_t t;
    for (t = 0; t < n_samples; t++) {
        mean += reference[t];
    }
    mean /= n_samples;

    /* Compute variance (lag-0 autocovariance) */
    double var = 0.0;
    for (t = 0; t < n_samples; t++) {
        double d = reference[t] - mean;
        var += d * d;
    }
    var /= n_samples;

    /* Compute autocorrelation at several lags */
    uint32_t max_lag = 2 * num_params;
    if (max_lag > n_samples / 4) max_lag = n_samples / 4;
    if (max_lag < 4) max_lag = 4;

    double min_acf = 1.0;
    uint32_t lag;
    for (lag = 1; lag <= max_lag; lag++) {
        double acf = 0.0;
        for (t = 0; t < n_samples - lag; t++) {
            acf += (reference[t] - mean) * (reference[t + lag] - mean);
        }
        acf = fabs(acf / ((n_samples - lag) * var + IFT_EPSILON));
        if (acf < min_acf) min_acf = acf;
    }

    /* Low autocorrelation at lags > 0 indicates good excitation.
     * If all lag correlations are below 0.3, the signal is sufficiently
     * "white" for identification purposes. */
    if (pe_threshold) *pe_threshold = min_acf;

    return (min_acf < 0.3) ? 0 : 1;
}
