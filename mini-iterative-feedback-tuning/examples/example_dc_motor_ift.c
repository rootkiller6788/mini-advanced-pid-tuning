/**
 * @file example_dc_motor_ift.c
 * @brief IFT for DC Motor Speed Control — Full End-to-End Example
 *
 * This example demonstrates Iterative Feedback Tuning for tuning a PID
 * controller for a DC motor speed regulation application.
 *
 * Plant model (first-order with time delay):
 *   G(s) = K / (tau*s + 1) * exp(-theta*s)
 *   K = 1.0 (rad/s/V), tau = 0.05s, theta = 0.005s
 *
 * Initial PID (poorly tuned):
 *   Kp = 0.5, Ki = 2.0, Kd = 0.01
 *
 * IFT iteratively improves the controller using only closed-loop
 * data, without knowledge of the plant parameters.
 *
 * Reference curriculum:
 *   MIT 6.302, Stanford ENGR205, Purdue ME 575
 */

#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include "../include/ift_core.h"
#include "../include/ift_controller.h"
#include "../include/ift_experiment.h"
#include "../include/ift_convergence.h"

/* DC motor plant model */
typedef struct {
    double K;        /* DC gain (rad/s/V) */
    double tau;      /* Time constant (s) */
    double theta;    /* Dead time (s) */
    double *state;   /* State buffer for discrete-time simulation */
    double *delay_buf; /* Delay line */
    uint32_t delay_samples;
    uint32_t delay_idx;
} dc_motor_t;

void dc_motor_init(dc_motor_t *motor, double K, double tau, double theta,
                    double Ts, uint32_t n_samples) {
    motor->K = K;
    motor->tau = tau;
    motor->theta = theta;
    motor->state = (double *)calloc(n_samples, sizeof(double));
    motor->delay_samples = (uint32_t)(theta / Ts);
    if (motor->delay_samples < 1) motor->delay_samples = 1;
    motor->delay_buf = (double *)calloc(motor->delay_samples + 1, sizeof(double));
    motor->delay_idx = 0;
    motor->state[0] = 0.0;
}

void dc_motor_free(dc_motor_t *motor) {
    free(motor->state);
    free(motor->delay_buf);
}

/* Plant callback: apply input, return output (discrete first-order + delay) */
int dc_motor_plant_cb(const double *input, double *output,
                       uint32_t n_samples, double Ts, void *user_data) {
    dc_motor_t *motor = (dc_motor_t *)user_data;
    uint32_t i;
    for (i = 0; i < n_samples; i++) {
        double u = input[i];
        /* First-order dynamics: y(k+1) = y(k) + Ts*(K*u(k) - y(k))/tau */
        double y_prev = motor->state[0];
        double y_new = y_prev + Ts * (motor->K * u - y_prev) / motor->tau;

        /* Apply delay (circular buffer) */
        motor->delay_buf[motor->delay_idx] = y_new;
        motor->delay_idx = (motor->delay_idx + 1) % (motor->delay_samples + 1);
        uint32_t delayed_idx = (motor->delay_idx + 1) % (motor->delay_samples + 1);
        output[i] = motor->delay_buf[delayed_idx];

        motor->state[0] = y_new;
    }
    return 0;
}

/* Reference callback: step from 0 to 1 at t=0.1s */
int step_reference_cb(double *reference, uint32_t n_samples, double Ts,
                       void *user_data) {
    (void)user_data;
    ift_reference_config_t ref_cfg;
    memset(&ref_cfg, 0, sizeof(ref_cfg));
    ref_cfg.type = IFT_REF_STEP;
    ref_cfg.amplitude = 1.0;
    ref_cfg.offset = 0.0;
    ref_cfg.step_time = 0.1;
    return ift_reference_generate(reference, n_samples, Ts, &ref_cfg);
}

int main(void) {
    printf("=== IFT DC Motor Speed Control Example ===\n\n");

    double Ts = 0.001;  /* 1 ms sampling */
    uint32_t N = 1000;  /* 1 second experiment */

    /* Initialize plant */
    dc_motor_t motor;
    dc_motor_init(&motor, 1.0, 0.05, 0.005, Ts, N);

    /* Initialize IFT */
    ift_state_t state;
    memset(&state, 0, sizeof(state));
    ift_config_init_default(&state.config);
    state.config.num_samples = N;
    state.config.sample_time = Ts;
    state.config.gamma = 0.3;
    state.config.lambda = 0.001;
    state.config.convergence.max_iterations = 20;
    state.config.convergence.grad_tolerance = 0.01;

    /* Initial PID: [Kp, Ki, Kd] = [0.5, 2.0, 0.01] */
    state.config.initial_params.num_params = 3;
    state.config.initial_params.values[0] = 0.5;
    state.config.initial_params.values[1] = 2.0;
    state.config.initial_params.values[2] = 0.01;

    ift_state_allocate(&state);
    ift_state_reset(&state);

    ift_result_t result;
    ift_result_init(&result, state.config.convergence.max_iterations);

    printf("Initial PID: Kp=%.3f, Ki=%.3f, Kd=%.3f\n",
           state.params.values[0], state.params.values[1], state.params.values[2]);

    /* Run IFT */
    int rc = ift_run_full(&state, &result, dc_motor_plant_cb,
                           step_reference_cb, &motor);

    printf("\n--- IFT Results ---\n");
    printf("Status: %s\n", (rc == 0) ? "Converged" : "Max iterations");
    printf("Iterations: %u\n", result.total_iterations);
    printf("Experiments run: %u\n", result.total_experiments);
    printf("Total experiment time: %.2f s\n", result.total_experiment_time);
    printf("\nFinal PID: Kp=%.4f, Ki=%.4f, Kd=%.4f\n",
           result.final_params.values[0],
           result.final_params.values[1],
           result.final_params.values[2]);
    printf("Initial cost: %.6f\n", result.initial_cost.cost);
    printf("Final cost: %.6f\n", result.final_cost.cost);
    printf("Improvement: %.2f%%\n", result.cost_improvement_pct);
    printf("Final gradient norm: %.6f\n", result.gradient_norm_final);

    printf("\nCost history:\n");
    uint32_t i;
    for (i = 0; i <= result.total_iterations && i < result.history_length; i++) {
        printf("  Iter %2u: J = %.6f\n", i, result.cost_history[i]);
    }

    /* Cleanup */
    ift_result_free(&result);
    ift_state_free(&state);
    dc_motor_free(&motor);

    printf("\n=== Example Complete ===\n");
    return 0;
}
