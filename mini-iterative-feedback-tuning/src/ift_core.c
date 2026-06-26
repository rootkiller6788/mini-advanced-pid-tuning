/**
 * @file ift_core.c
 * @brief Core IFT Algorithm Implementation
 *
 * Module: mini-iterative-feedback-tuning
 *
 * Implements the complete Iterative Feedback Tuning algorithm as described
 * in Hjalmarsson et al. (1998). This file contains the main loop,
 * configuration management, and cost function computations.
 */

#include "ift_core.h"
#include "ift_controller.h"
#include "ift_experiment.h"
#include "ift_gradient.h"
#include "ift_convergence.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ---------------------------------------------------------------------------
 * L1: Configuration Initialization
 * ------------------------------------------------------------------------- */

/**
 * ift_config_init_default: Set reasonable default IFT configuration.
 *
 * These defaults correspond to a typical industrial tuning scenario:
 *   - Basic IFT variant (3 experiments per iteration for 3-param PID)
 *   - ISE cost (penalizes tracking error and control effort)
 *   - Constant step-size (simplest strategy, gamma=0.5 is conservative)
 *   - 1024 samples per experiment at 1 ms sampling
 *   - Grad tolerance 1e-4, max 200 iterations
 */
void ift_config_init_default(ift_config_t *config)
{
    if (config == NULL) return;
    memset(config, 0, sizeof(ift_config_t));

    config->variant = IFT_VARIANT_BASIC;
    config->cost_type = IFT_COST_ISE;
    config->stepsize_rule = IFT_STEPSIZE_CONSTANT;
    config->num_samples = 1024;
    config->sample_time = 0.001;   /* 1 ms */
    config->experiment_length = config->num_samples * config->sample_time;
    config->gamma = 0.5;
    config->lambda = 1e-4;
    config->hessian_regularization = 1e-6;
    config->input_min = -10.0;
    config->input_max = 10.0;
    config->use_frequency_filtering = 0;
    config->low_pass_freq_hz = 100.0;
    config->high_pass_freq_hz = 0.01;

    /* Default parameter bounds for PID gains */
    uint8_t i;
    for (i = 0; i < IFT_MAX_PARAMETERS; i++) {
        config->param_min[i] = 0.0;
        config->param_max[i] = 1e6;
    }

    /* Convergence defaults */
    ift_convergence_init(&config->convergence,
                          1e-4,   /* grad tolerance */
                          1e-8,   /* param tolerance */
                          1e-10,  /* cost tolerance */
                          200,    /* max iterations */
                          20);    /* stagnation limit */
}

/* ---------------------------------------------------------------------------
 * L2: State Management
 * ------------------------------------------------------------------------- */

/**
 * ift_state_allocate: Allocate experiment data buffers.
 *
 * Allocates:
 *   - normal_output[IFT_MAX_SAMPLES]
 *   - normal_input[IFT_MAX_SAMPLES]
 *   - gradient_output[IFT_MAX_SAMPLES]
 *   - gradient_input[IFT_MAX_SAMPLES]
 *   - reference[IFT_MAX_SAMPLES]
 *   - workspace1[IFT_MAX_SAMPLES]
 *   - workspace2[IFT_MAX_SAMPLES]
 *
 * All buffers are zero-initialized.
 */
int ift_state_allocate(ift_state_t *state)
{
    if (state == NULL) return -1;

    uint32_t n = state->config.num_samples;
    if (n == 0 || n > IFT_MAX_SAMPLES) return -1;

    /* Free any previous allocation */
    ift_state_free(state);

    state->normal_output = (double *)calloc(n, sizeof(double));
    state->normal_input = (double *)calloc(n, sizeof(double));
    state->gradient_output = (double *)calloc(n, sizeof(double));
    state->gradient_input = (double *)calloc(n, sizeof(double));
    state->reference = (double *)calloc(n, sizeof(double));
    state->workspace1 = (double *)calloc(n, sizeof(double));
    state->workspace2 = (double *)calloc(n, sizeof(double));

    if (!state->normal_output || !state->normal_input ||
        !state->gradient_output || !state->gradient_input ||
        !state->reference || !state->workspace1 || !state->workspace2) {
        ift_state_free(state);
        return -1;
    }

    state->status = IFT_STATUS_IDLE;
    return 0;
}

void ift_state_free(ift_state_t *state)
{
    if (state == NULL) return;

    free(state->normal_output);
    free(state->normal_input);
    free(state->gradient_output);
    free(state->gradient_input);
    free(state->reference);
    free(state->workspace1);
    free(state->workspace2);

    state->normal_output = NULL;
    state->normal_input = NULL;
    state->gradient_output = NULL;
    state->gradient_input = NULL;
    state->reference = NULL;
    state->workspace1 = NULL;
    state->workspace2 = NULL;
}

void ift_state_reset(ift_state_t *state)
{
    if (state == NULL) return;

    uint32_t n = state->config.num_samples;

    if (state->normal_output) memset(state->normal_output, 0, n * sizeof(double));
    if (state->normal_input)  memset(state->normal_input, 0, n * sizeof(double));
    if (state->gradient_output) memset(state->gradient_output, 0, n * sizeof(double));
    if (state->gradient_input)  memset(state->gradient_input, 0, n * sizeof(double));
    if (state->reference)     memset(state->reference, 0, n * sizeof(double));
    if (state->workspace1)    memset(state->workspace1, 0, n * sizeof(double));
    if (state->workspace2)    memset(state->workspace2, 0, n * sizeof(double));

    memcpy(&state->params, &state->config.initial_params, sizeof(ift_param_vector_t));
    memset(&state->params_prev, 0, sizeof(ift_param_vector_t));
    memset(&state->gradient, 0, sizeof(ift_gradient_t));
    memset(&state->cost, 0, sizeof(ift_cost_t));
    memset(state->hessian, 0, sizeof(state->hessian));
    memset(state->hessian_inv, 0, sizeof(state->hessian_inv));

    state->iteration = 0;
    state->step_size_current = state->config.gamma;
    state->use_hessian = 0;
    state->status = IFT_STATUS_IDLE;

    /* Reset convergence counters */
    ift_convergence_reset(&state->config.convergence);
}

/* ---------------------------------------------------------------------------
 * L5: IFT Iteration — the core algorithm
 * ------------------------------------------------------------------------- */

/**
 * ift_run_iteration: Execute one IFT iteration.
 *
 * This is the core IFT algorithm for one iteration k:
 *
 * Step 1: Normal experiment
 *   - Run closed loop with current controller C(rho_k)
 *   - Collect y^(1)(t), u^(1)(t) for t=1..N
 *   - Compute cost J(rho_k)
 *
 * Step 2: Gradient experiment(s)
 *   - For each parameter j:
 *     a. Generate gradient reference:
 *        r_grad(t) = (1/C) * (dC/drho_j) * y^(1)(t)
 *     b. Run closed loop with this special reference
 *     c. Collect y_j^(2)(t), u_j^(2)(t)
 *
 * Step 3: Gradient estimation
 *   - est_grad[j] = (1/N) * sum_t[ y^(1)(t) * y_j^(2)(t) + ... ]
 *   - Optionally compute Hessian for Newton-type step
 *
 * Step 4: Step-size computation
 *   - Compute step-size gamma_k using selected rule
 *
 * Step 5: Parameter update
 *   - rho_{k+1} = rho_k - gamma_k * R^{-1} * grad_J
 *   - Project onto feasible set
 *
 * Step 6: Convergence check
 *   - Evaluate all convergence criteria
 */
int ift_run_iteration(ift_state_t *state,
                       ift_plant_callback_t plant_output_cb,
                       ift_reference_callback_t reference_cb,
                       void *user_data)
{
    if (state == NULL || plant_output_cb == NULL || reference_cb == NULL) {
        if (state) state->status = IFT_STATUS_INVALID_CONFIG;
        return -1;
    }

    state->status = IFT_STATUS_RUNNING;

    uint32_t n = state->config.num_samples;
    double lambda = state->config.lambda;
    uint8_t n_p = state->params.num_params;
    if (n_p == 0 || n_p > IFT_MAX_PARAMETERS) {
        state->status = IFT_STATUS_INVALID_CONFIG;
        return -1;
    }

    /* ------------------------------------------------------------------
     * Step 1: Normal Experiment
     * ------------------------------------------------------------------ */

    /* Generate reference signal */
    if (reference_cb(state->reference, n, state->config.sample_time, user_data) != 0) {
        state->status = IFT_STATUS_ERROR;
        return -1;
    }

    /* Construct PID controller from current parameters */
    ift_pid_controller_t pid;
    int rc = ift_pid_init(&pid, IFT_CTRL_PID_PARALLEL,
                           state->params.values[0],
                           (n_p >= 2) ? state->params.values[1] : 0.0,
                           (n_p >= 3) ? state->params.values[2] : 0.0,
                           state->config.sample_time, 10.0);
    if (rc != 0) {
        state->status = IFT_STATUS_ERROR;
        return -1;
    }

    /* Run closed-loop simulation/measurement of normal experiment */
    ift_pid_state_t pid_state;
    ift_pid_state_init(&pid_state, state->config.input_min, state->config.input_max);

    for (uint32_t t = 0; t < n; t++) {
        double y = (t == 0) ? 0.0 : state->normal_output[t - 1];
        double u = ift_pid_compute(&pid, &pid_state, state->reference[t], y);

        /* Clamp control signal */
        if (u > state->config.input_max) u = state->config.input_max;
        if (u < state->config.input_min) u = state->config.input_min;

        state->normal_input[t] = u;

        /* Apply to plant (single step) */
        double plant_out;
        if (plant_output_cb(&u, &plant_out, 1, state->config.sample_time, user_data) == 0) {
            state->normal_output[t] = plant_out;
        } else {
            state->normal_output[t] = 0.0;
        }
    }

    /* Compute cost from normal experiment data */
    double output_pow, input_pow;
    state->cost.cost = ift_compute_cost_ise(state->normal_output,
                                              state->normal_input,
                                              n, lambda,
                                              &output_pow, &input_pow);
    state->cost.output_power = output_pow;
    state->cost.input_power = input_pow;
    state->cost.lambda = lambda;

    /* ------------------------------------------------------------------
     * Step 2-3: Gradient Experiments and Gradient Estimation
     * ------------------------------------------------------------------ */

    /* Arrays of pointers to gradient signals for each parameter */
    double *grad_outputs[IFT_MAX_PARAMETERS];
    double *grad_inputs[IFT_MAX_PARAMETERS];

    for (uint8_t j = 0; j < n_p; j++) {
        /* Generate gradient reference: r_g = (1/C)*(dC/drho_j) * y_norm */
        ift_generate_gradient_reference(state->normal_output, state->reference,
                                         &pid, j, n);

        /* Run gradient experiment */
        ift_pid_reset_state(&pid_state);
        for (uint32_t t = 0; t < n; t++) {
            double y = (t == 0) ? 0.0 : state->gradient_output[t - 1];
            double u = ift_pid_compute(&pid, &pid_state, state->reference[t], y);

            if (u > state->config.input_max) u = state->config.input_max;
            if (u < state->config.input_min) u = state->config.input_min;

            double plant_out;
            if (plant_output_cb(&u, &plant_out, 1, state->config.sample_time, user_data) == 0) {
                state->gradient_output[t] = plant_out;
            } else {
                state->gradient_output[t] = 0.0;
            }
            state->gradient_input[t] = u;
        }

        /* Copy to gradient arrays — allocate temporary storage */
        grad_outputs[j] = (double *)malloc(n * sizeof(double));
        grad_inputs[j] = (double *)malloc(n * sizeof(double));
        if (grad_outputs[j] && grad_inputs[j]) {
            memcpy(grad_outputs[j], state->gradient_output, n * sizeof(double));
            memcpy(grad_inputs[j], state->gradient_input, n * sizeof(double));
        }
    }

    /* Estimate gradient */
    ift_estimate_gradient_basic(state->normal_output, state->normal_input,
                                 grad_outputs, grad_inputs,
                                 n, lambda, &state->gradient, n_p);

    /* Free temporary gradient storage */
    for (uint8_t j = 0; j < n_p; j++) {
        free(grad_outputs[j]);
        free(grad_inputs[j]);
        grad_outputs[j] = NULL;
        grad_inputs[j] = NULL;
    }

    /* ------------------------------------------------------------------
     * Step 4: Step-size computation
     * ------------------------------------------------------------------ */

    switch (state->config.stepsize_rule) {
        case IFT_STEPSIZE_CONSTANT:
            state->step_size_current = ift_stepsize_constant(state->config.gamma,
                                                              state->iteration);
            break;
        case IFT_STEPSIZE_BOLD_DRIVER: {
            static uint32_t success_count = 0;
            state->step_size_current = ift_stepsize_bold_driver(
                state->step_size_current,
                state->cost.cost,
                state->cost.cost_prev,
                &success_count);
            break;
        }
        case IFT_STEPSIZE_ROBBINS_MONRO:
            state->step_size_current = ift_stepsize_robbins_monro(
                state->iteration, 1.0, IFT_RM_A, IFT_RM_ALPHA);
            break;
        default:
            state->step_size_current = state->config.gamma;
            break;
    }

    /* ------------------------------------------------------------------
     * Step 5: Parameter update
     * ------------------------------------------------------------------ */

    state->params_prev = state->params;
    ift_update_parameters_projected_gradient(&state->params,
                                              &state->gradient,
                                              state->step_size_current,
                                              n_p,
                                              state->config.param_min,
                                              state->config.param_max);

    /* ------------------------------------------------------------------
     * Step 6: Convergence check
     * ------------------------------------------------------------------ */

    state->cost.cost_prev = state->cost.cost;
    state->iteration++;

    int converged = ift_check_convergence(&state->config.convergence,
                                           &state->gradient,
                                           &state->params,
                                           &state->params_prev,
                                           state->cost.cost,
                                           state->cost.cost_prev);

    if (converged) {
        state->status = IFT_STATUS_CONVERGED;
    }

    return converged ? 1 : 0;
}

/* ---------------------------------------------------------------------------
 * L5: Full IFT Run
 * ------------------------------------------------------------------------- */

int ift_run_full(ift_state_t *state,
                  ift_result_t *result,
                  ift_plant_callback_t plant_output_cb,
                  ift_reference_callback_t reference_cb,
                  void *user_data)
{
    if (state == NULL || result == NULL ||
        plant_output_cb == NULL || reference_cb == NULL) {
        return -1;
    }

    ift_state_reset(state);
    state->status = IFT_STATUS_RUNNING;

    /* Store initial parameters and cost */
    result->initial_params = state->params;
    state->cost.cost_initial = state->cost.cost;
    state->cost.cost_prev = state->cost.cost;

    /* Run normal experiment once to compute initial cost */
    ift_pid_controller_t pid0;
    ift_pid_init(&pid0, IFT_CTRL_PID_PARALLEL,
                  state->params.values[0],
                  (state->params.num_params >= 2) ? state->params.values[1] : 0.0,
                  (state->params.num_params >= 3) ? state->params.values[2] : 0.0,
                  state->config.sample_time, 10.0);

    if (reference_cb(state->reference, state->config.num_samples,
                     state->config.sample_time, user_data) != 0) {
        return -1;
    }

    ift_pid_state_t pid_state;
    ift_pid_state_init(&pid_state, state->config.input_min, state->config.input_max);

    for (uint32_t t = 0; t < state->config.num_samples; t++) {
        double y = (t == 0) ? 0.0 : state->normal_output[t - 1];
        double u = ift_pid_compute(&pid0, &pid_state, state->reference[t], y);
        if (u > state->config.input_max) u = state->config.input_max;
        if (u < state->config.input_min) u = state->config.input_min;
        state->normal_input[t] = u;
        double plant_out = 0.0;
        plant_output_cb(&u, &plant_out, 1, state->config.sample_time, user_data);
        state->normal_output[t] = plant_out;
    }

    double op, ip;
    state->cost.cost = ift_compute_cost_ise(state->normal_output,
                                              state->normal_input,
                                              state->config.num_samples,
                                              state->config.lambda, &op, &ip);
    state->cost.cost_initial = state->cost.cost;
    result->initial_cost = state->cost;

    /* Record initial cost */
    if (result->cost_history && result->history_length > 0) {
        result->cost_history[0] = state->cost.cost;
    }

    /* Main IFT loop */
    uint32_t max_iter = state->config.convergence.max_iterations;
    uint32_t k;
    for (k = 0; k < max_iter; k++) {
        int rc = ift_run_iteration(state, plant_output_cb, reference_cb, user_data);
        if (rc < 0) {
            state->status = IFT_STATUS_ERROR;
            result->terminate_reason = IFT_CONVERGE_GRADIENT;
            break;
        }

        /* Record cost history */
        if (result->cost_history && k + 1 < result->history_length) {
            result->cost_history[k + 1] = state->cost.cost;
        }

        if (rc == 1) {
            /* Converged */
            break;
        }
    }

    /* Populate result structure */
    result->final_params = state->params;
    result->final_cost = state->cost;
    result->terminate_reason = state->config.convergence.reason;
    result->total_iterations = state->iteration;
    /* Each iteration runs 1 + n_params experiments */
    result->total_experiments = (state->iteration) * (1 + state->params.num_params);
    result->total_experiment_time = result->total_experiments *
        state->config.experiment_length;

    if (state->cost.cost_initial > IFT_EPSILON) {
        result->cost_improvement_pct = 100.0 *
            (state->cost.cost_initial - state->cost.cost) / state->cost.cost_initial;
    } else {
        result->cost_improvement_pct = 0.0;
    }

    result->gradient_norm_final = state->gradient.norm;

    return (state->status == IFT_STATUS_CONVERGED) ? 0 : 1;
}

/**
 * ift_result_init: Initialize result structure with history buffer.
 */
int ift_result_init(ift_result_t *result, uint32_t max_iterations)
{
    if (result == NULL) return -1;
    memset(result, 0, sizeof(ift_result_t));

    if (max_iterations > 0) {
        result->cost_history = (double *)calloc(max_iterations + 1, sizeof(double));
        if (result->cost_history == NULL) return -1;
        result->history_length = max_iterations + 1;
    }

    return 0;
}

void ift_result_free(ift_result_t *result)
{
    if (result == NULL) return;
    free(result->cost_history);
    result->cost_history = NULL;
    result->history_length = 0;
}

/* ---------------------------------------------------------------------------
 * L1: Cost Function Implementations
 * ------------------------------------------------------------------------- */

/**
 * ift_compute_cost_ise: Integral Squared Error cost.
 *
 * J = 1/(2N) * sum( y_t^2 + lambda * u_t^2 )
 *
 * This is the classic quadratic cost used in IFT. It penalizes
 * tracking error (through y_t) and control effort (through u_t).
 *
 * For tracking problems, y_t = r_t - y_meas_t is the tracking error.
 * For regulation problems, y_t is the output itself (reference = 0).
 */
double ift_compute_cost_ise(const double *output, const double *input,
                             uint32_t n_samples, double lambda,
                             double *output_power, double *input_power)
{
    if (output == NULL || input == NULL || n_samples == 0) return -1.0;

    double sum_yy = 0.0, sum_uu = 0.0;
    uint32_t i;
    for (i = 0; i < n_samples; i++) {
        double y = output[i];
        double u = input[i];
        sum_yy += y * y;
        sum_uu += u * u;
    }

    if (output_power) *output_power = sum_yy / n_samples;
    if (input_power)  *input_power = sum_uu / n_samples;

    return 0.5 * (sum_yy + lambda * sum_uu) / n_samples;
}

/**
 * ift_compute_cost_itae: Integral Time-weighted Absolute Error cost.
 *
 * J = 1/(2N) * sum( t*Ts * |y_t| + lambda * t*Ts * |u_t| )
 *
 * The time weight penalizes late errors more heavily, encouraging
 * faster settling time. This is a common industrial criterion.
 */
double ift_compute_cost_itae(const double *output, const double *input,
                              uint32_t n_samples, double lambda, double Ts,
                              double *output_power, double *input_power)
{
    if (output == NULL || input == NULL || n_samples == 0) return -1.0;

    double sum = 0.0, sum_yy = 0.0, sum_uu = 0.0;
    uint32_t i;
    for (i = 0; i < n_samples; i++) {
        double t = (double)(i + 1) * Ts;
        double wy = fabs(output[i]);
        double wu = fabs(input[i]);
        sum += t * (wy + lambda * wu);
        sum_yy += output[i] * output[i];
        sum_uu += input[i] * input[i];
    }

    if (output_power) *output_power = sum_yy / n_samples;
    if (input_power)  *input_power = sum_uu / n_samples;

    return 0.5 * sum / n_samples;
}

/**
 * ift_compute_cost_gmv: Generalized Minimum Variance cost.
 *
 * J = 1/(2N) * sum( (P*y)_t^2 + lambda * (Q*u)_t^2 )
 *
 * where P and Q are FIR pre-filters applied to output and input
 * before computing the quadratic penalty.
 *
 * This generalizes the standard criterion to allow frequency weighting.
 */
double ift_compute_cost_gmv(const double *output, const double *input,
                             uint32_t n_samples, double lambda,
                             const double *p_filter, const double *q_filter,
                             uint32_t filter_len,
                             double *output_power, double *input_power)
{
    if (output == NULL || input == NULL || n_samples == 0) return -1.0;

    double sum_yy = 0.0, sum_uu = 0.0;
    uint32_t i, k;

    for (i = 0; i < n_samples; i++) {
        /* Apply P filter to output */
        double py = 0.0;
        if (p_filter) {
            for (k = 0; k < filter_len && k <= i; k++) {
                py += p_filter[k] * output[i - k];
            }
        } else {
            py = output[i];
        }

        /* Apply Q filter to input */
        double qu = 0.0;
        if (q_filter) {
            for (k = 0; k < filter_len && k <= i; k++) {
                qu += q_filter[k] * input[i - k];
            }
        } else {
            qu = input[i];
        }

        sum_yy += py * py;
        sum_uu += qu * qu;
    }

    if (output_power) *output_power = sum_yy / n_samples;
    if (input_power)  *input_power = sum_uu / n_samples;

    return 0.5 * (sum_yy + lambda * sum_uu) / n_samples;
}
