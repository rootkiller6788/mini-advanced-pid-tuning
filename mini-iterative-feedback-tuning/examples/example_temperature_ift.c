/**
 * @file example_temperature_ift.c
 * @brief IFT for Temperature Control — Process Control Application
 *
 * Demonstrates IFT applied to a temperature control loop, a classic
 * industrial process control problem. The plant is a second-order
 * system with slow dynamics, typical of thermal processes.
 *
 * Plant model (second-order):
 *   G(s) = K / ((tau1*s + 1)(tau2*s + 1))
 *   K = 2.0 (°C/%), tau1 = 10.0 s, tau2 = 2.0 s
 *
 * This represents a furnace or heat exchanger where:
 *   - The dominant time constant (tau1=10s) is the thermal mass
 *   - The secondary time constant (tau2=2s) is the sensor/actuator lag
 *
 * The process is slow, so experiments are long (2000s each).
 *
 * Curriculum: Purdue ME 575, RWTH Aachen ICS, Tsinghua Process Control
 */

#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include "../include/ift_core.h"
#include "../include/ift_controller.h"
#include "../include/ift_experiment.h"
#include "../include/ift_convergence.h"

/* Second-order temperature plant */
typedef struct {
    double K;
    double tau1, tau2;
    double y1, y2;  /* State: output of each first-order stage */
} temp_plant_t;

int temp_plant_cb(const double *input, double *output,
                   uint32_t n_samples, double Ts, void *user_data) {
    temp_plant_t *p = (temp_plant_t *)user_data;
    uint32_t i;
    for (i = 0; i < n_samples; i++) {
        double u = input[i];
        /* Stage 1: dy1/dt = (K*u - y1)/tau1 */
        p->y1 = p->y1 + Ts * (p->K * u - p->y1) / p->tau1;
        /* Stage 2: dy2/dt = (y1 - y2)/tau2 */
        p->y2 = p->y2 + Ts * (p->y1 - p->y2) / p->tau2;
        output[i] = p->y2;
    }
    return 0;
}

int prbs_reference_cb(double *reference, uint32_t n_samples, double Ts,
                       void *user_data) {
    (void)user_data;
    ift_reference_config_t ref_cfg;
    memset(&ref_cfg, 0, sizeof(ref_cfg));
    ref_cfg.type = IFT_REF_PRBS;
    ref_cfg.amplitude = 5.0;     /* ±5°C reference variation */
    ref_cfg.prbs_register_length = 11;
    ref_cfg.prbs_clock_div = 50; /* Slow clock for slow process */
    ref_cfg.seed = 0x5EED;
    return ift_reference_generate(reference, n_samples, Ts, &ref_cfg);
}

int main(void) {
    printf("=== IFT Temperature Control Example ===\n\n");
    printf("Plant: G(s) = 2.0 / ((10s+1)(2s+1))\n\n");

    double Ts = 0.1;     /* 100 ms sampling */
    uint32_t N = 5000;   /* 500 second experiment */

    /* Initialize temperature plant */
    temp_plant_t plant = {2.0, 10.0, 2.0, 0.0, 0.0};

    /* Initialize IFT */
    ift_state_t state;
    memset(&state, 0, sizeof(state));
    ift_config_init_default(&state.config);
    state.config.num_samples = N;
    state.config.sample_time = Ts;
    state.config.gamma = 0.1;        /* Conservative step-size */
    state.config.lambda = 0.01;      /* Moderate control penalty */
    state.config.convergence.max_iterations = 30;
    state.config.convergence.grad_tolerance = 0.005;
    state.config.input_min = -100.0; /* 0-100% actuator range */
    state.config.input_max = 100.0;

    /* Initial PI (no derivative for slow process): [Kp, Ki] = [1.0, 0.05] */
    state.config.initial_params.num_params = 2;
    state.config.initial_params.values[0] = 1.0;
    state.config.initial_params.values[1] = 0.05;

    ift_state_allocate(&state);
    ift_state_reset(&state);

    ift_result_t result;
    ift_result_init(&result, state.config.convergence.max_iterations);

    printf("Initial PI: Kp=%.3f, Ki=%.3f (Ti=%.1f s)\n",
           state.params.values[0], state.params.values[1],
           state.params.values[0] / (state.params.values[1] + 1e-12));

    /* Run IFT */
    printf("\nRunning IFT (this simulates %u experiments)...\n",
           state.config.convergence.max_iterations * 3);
    int rc = ift_run_full(&state, &result, temp_plant_cb,
                           prbs_reference_cb, &plant);

    printf("\n--- IFT Results ---\n");
    printf("Status: %s\n", (rc == 0) ? "Converged" : "Max iterations reached");
    printf("Iterations: %u\n", result.total_iterations);
    printf("Total experiments: %u\n", result.total_experiments);
    printf("Simulated experiment time: %.1f minutes\n",
           result.total_experiment_time / 60.0);

    printf("\nFinal PI: Kp=%.4f, Ki=%.4f (Ti=%.1f s)\n",
           result.final_params.values[0],
           result.final_params.values[1],
           result.final_params.values[0] / (fabs(result.final_params.values[1]) > 1e-12 ?
                                            result.final_params.values[1] : 1e-12));

    printf("Cost improvement: %.2f%%\n", result.cost_improvement_pct);
    printf("Final gradient norm: %.6f\n", result.gradient_norm_final);
    printf("Termination reason: ");
    switch (result.terminate_reason) {
        case IFT_CONVERGE_GRADIENT:  printf("Gradient norm < tolerance\n"); break;
        case IFT_CONVERGE_PARAMETER: printf("Parameter change < tolerance\n"); break;
        case IFT_CONVERGE_COST:      printf("Cost improvement < tolerance\n"); break;
        case IFT_CONVERGE_MAX_ITER:  printf("Maximum iterations reached\n"); break;
        case IFT_CONVERGE_STAGNATION:printf("Stagnation detected\n"); break;
        default: printf("Unknown\n");
    }

    /* Cost history summary */
    printf("\nCost history (first/last 3):\n");
    uint32_t i;
    for (i = 0; i < 3 && i < result.history_length; i++) {
        printf("  Iter %2u: J = %.6f\n", i, result.cost_history[i]);
    }
    if (result.total_iterations > 3) {
        printf("  ...\n");
        for (i = result.total_iterations - 2; i <= result.total_iterations &&
             i < result.history_length; i++) {
            printf("  Iter %2u: J = %.6f\n", i, result.cost_history[i]);
        }
    }

    ift_result_free(&result);
    ift_state_free(&state);

    printf("\n=== Example Complete ===\n");
    return 0;
}
