/**
 * @file example_level_control_ift.c
 * @brief IFT for Liquid Level Control — Integrating Process Application
 *
 * Demonstrates IFT on an integrating process (liquid tank level control),
 * which is fundamentally different from self-regulating processes because
 * the plant has a pole at the origin.
 *
 * Plant model (integrating):
 *   G(s) = K / (s * (tau*s + 1))
 *   K = 0.5 (m/s per % valve), tau = 3.0 s (actuator lag)
 *
 * Integrating processes are common in:
 *   - Tank level control (level integrates inflow - outflow)
 *   - Position control (velocity integrates to position)
 *   - Pressure control in sealed vessels
 *
 * Key challenge: Controller must provide stability for the integrator
 * while maintaining good disturbance rejection.
 *
 * Curriculum: MIT 6.302, Berkeley ME233, Georgia Tech ECE 6550
 */

#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include "../include/ift_core.h"
#include "../include/ift_controller.h"
#include "../include/ift_experiment.h"
#include "../include/ift_convergence.h"

/* Integrating tank plant */
typedef struct {
    double K;        /* Integrator gain (m/s per %) */
    double tau;      /* Actuator time constant (s) */
    double level;    /* Tank level (m) */
    double act_state; /* Actuator state */
} tank_plant_t;

int tank_plant_cb(const double *input, double *output,
                   uint32_t n_samples, double Ts, void *user_data) {
    tank_plant_t *p = (tank_plant_t *)user_data;
    uint32_t i;
    for (i = 0; i < n_samples; i++) {
        double u = input[i];
        /* Actuator dynamics: d(act)/dt = (u - act)/tau */
        p->act_state = p->act_state + Ts * (u - p->act_state) / p->tau;
        /* Integrator: d(level)/dt = K * act_state */
        p->level = p->level + Ts * p->K * p->act_state;
        /* Clamp level to physical range [0, 10] m */
        if (p->level < 0.0) p->level = 0.0;
        if (p->level > 10.0) p->level = 10.0;
        output[i] = p->level;
    }
    return 0;
}

int chirp_reference_cb(double *reference, uint32_t n_samples, double Ts,
                        void *user_data) {
    (void)user_data;
    ift_reference_config_t ref_cfg;
    memset(&ref_cfg, 0, sizeof(ref_cfg));
    ref_cfg.type = IFT_REF_CHIRP;
    ref_cfg.amplitude = 1.0;      /* ±1 m level variation */
    ref_cfg.chirp_f0_hz = 0.001;  /* Start: 0.001 Hz */
    ref_cfg.chirp_f1_hz = 0.2;    /* End: 0.2 Hz (sweep across bandwidth) */
    return ift_reference_generate(reference, n_samples, Ts, &ref_cfg);
}

int main(void) {
    printf("=== IFT Level Control Example (Integrating Process) ===\n\n");
    printf("Plant: G(s) = 0.5 / (s * (3s + 1))\n");
    printf("This is an integrating process (pole at origin).\n\n");

    double Ts = 0.05;    /* 50 ms sampling */
    uint32_t N = 4000;   /* 200 second experiment */

    /* Initialize level plant at 5.0 m */
    tank_plant_t plant = {0.5, 3.0, 5.0, 0.0};

    /* Initialize IFT */
    ift_state_t state;
    memset(&state, 0, sizeof(state));
    ift_config_init_default(&state.config);
    state.config.num_samples = N;
    state.config.sample_time = Ts;
    state.config.gamma = 0.05;       /* Very conservative for integrating process */
    state.config.lambda = 0.1;       /* Higher control penalty to prevent oscillation */
    state.config.convergence.max_iterations = 25;
    state.config.convergence.grad_tolerance = 0.01;
    state.config.input_min = -100.0;
    state.config.input_max = 100.0;

    /* Initial PI (PD without integration would not work for integrating plant):
     * [Kp, Ki] = [0.8, 0.1] */
    state.config.initial_params.num_params = 2;
    state.config.initial_params.values[0] = 0.8;
    state.config.initial_params.values[1] = 0.1;

    ift_state_allocate(&state);
    ift_state_reset(&state);

    ift_result_t result;
    ift_result_init(&result, state.config.convergence.max_iterations);

    printf("Initial PI: Kp=%.3f, Ki=%.3f\n",
           state.params.values[0], state.params.values[1]);

    /* Run IFT with chirp reference (broadband excitation) */
    printf("\nRunning IFT with chirp reference...\n");
    int rc = ift_run_full(&state, &result, tank_plant_cb,
                           chirp_reference_cb, &plant);

    printf("\n--- IFT Results ---\n");
    printf("Status: %s\n", (rc == 0) ? "Converged" : "Max iterations");
    printf("Iterations: %u\n", result.total_iterations);

    printf("\nFinal PI: Kp=%.4f, Ki=%.4f\n",
           result.final_params.values[0], result.final_params.values[1]);
    printf("Cost: %.6f → %.6f (%.2f%% improvement)\n",
           result.initial_cost.cost, result.final_cost.cost,
           result.cost_improvement_pct);

    /* Compare with initial controller */
    printf("\nCost comparison:\n");
    printf("  Initial: J0 = %.6f\n", result.initial_cost.cost);
    printf("  Final:   J* = %.6f\n", result.final_cost.cost);
    printf("  Output power: %.4f → %.4f\n",
           result.initial_cost.output_power, result.final_cost.output_power);
    printf("  Input power:  %.4f → %.4f\n",
           result.initial_cost.input_power, result.final_cost.input_power);

    /* Show parameter trajectory */
    printf("\nParameter trajectory (every 5th iteration):\n");
    printf("  Iter  |  Kp    |  Ki    |  Cost\n");
    printf("  ------+--------+--------+--------\n");
    uint32_t i;
    for (i = 0; i <= result.total_iterations && i < result.history_length; i += 5) {
        printf("  %4u  | %.4f | %.4f | %.6f\n",
               i,
               (i == 0) ? state.config.initial_params.values[0] : 0.0,
               (i == 0) ? state.config.initial_params.values[1] : 0.0,
               result.cost_history[i]);
    }
    /* Final iteration display */
    if (result.total_iterations % 5 != 0 && result.total_iterations > 0) {
        printf("  %4u  | %.4f | %.4f | %.6f\n",
               result.total_iterations,
               result.final_params.values[0],
               result.final_params.values[1],
               result.final_cost.cost);
    }

    ift_result_free(&result);
    ift_state_free(&state);

    printf("\n=== Example Complete ===\n");
    return 0;
}
