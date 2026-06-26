/**
 * @file example_temp.c
 * @brief End-to-end example: SIMC PID tuning for heat exchanger temperature
 *
 * Demonstrates SIMC tuning with derivative action for a lag-dominant
 * temperature control process.
 *
 * L6 canonical problem: Temperature control of a shell-and-tube heat exchanger.
 *
 * Process: k=1.5 [degC/%valve], tau=120s, theta=10s
 * tau/theta = 12 > 8 => lag-dominant, PID recommended.
 *
 * Reference: Skogestad (2003), sec 8.1 (Heat Exchanger Example)
 */

#include "simc_core.h"
#include "simc_tuning.h"
#include "simc_model.h"
#include "simc_robustness.h"
#include "simc_comparison.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("\n");
    printf("╔══════════════════════════════════════════════╗\n");
    printf("║  SIMC Temperature Control: Heat Exchanger    ║\n");
    printf("╚══════════════════════════════════════════════╝\n\n");

    /* Process: Heat exchanger temperature loop */
    simc_fopdt_t model = {1.5, 120.0, 10.0};

    printf("Process: Shell-and-tube heat exchanger\n");
    printf("  Gain  k     = %.1f degC / %%valve\n", model.k);
    printf("  Time const  = %.0f s\n", model.tau);
    printf("  Delay       = %.0f s\n", model.theta);
    printf("  tau/theta   = %.1f ", model.tau / model.theta);
    printf("(%s)\n", simc_is_lag_dominant(&model) ? "lag-dominant" : "balanced");
    printf("  Normalized dead time = %.3f\n",
           simc_normalized_dead_time(&model));
    printf("\n");

    /* SIMC PID tuning (lag-dominant -> derivative) */
    simc_tuning_spec_t spec;
    spec.tau_c          = model.theta;  /* tau_c = theta, standard */
    spec.ms_target      = 1.6;
    spec.use_derivative = 1;  /* Request derivative */
    spec.n_filter       = 10.0;

    simc_pid_params_t pid;
    if (simc_tune_fopdt(&model, &spec, &pid) != 0) {
        printf("ERROR: SIMC tuning failed!\n");
        return 1;
    }

    printf("SIMC PID Tuning:\n");
    printf("  Kc   = %.4f\n", pid.kc);
    printf("  tauI = %.1f s\n", pid.ti);
    printf("  tauD = %.1f s\n", pid.td);
    printf("  Filter N = %.0f\n", spec.n_filter);
    printf("\n");

    /* Simulate step response with PID */
    double ts = 0.5;  /* 500ms sampling */
    int n_steps = 3000;
    double setpoint = 80.0;  /* 80 degC */
    double y = 20.0;         /* Ambient start */
    double integral = 0.0;
    double prev_error = 0.0;
    double prev_y = 20.0;

    printf("Step response to setpoint = %.0f degC:\n", setpoint);
    printf("  %8s  %12s  %12s  %12s\n", "Time[s]", "Temp[degC]", "Valve[%%]", "Error[degC]");

    int i;
    for (i = 0; i < n_steps; i++) {
        double t = i * ts;
        double error = setpoint - y;

        /* PID control */
        double p_term = pid.kc * error;
        integral += (pid.kc / pid.ti) * error * ts;
        double d_term = 0.0;
        if (pid.td > 0.0 && pid.tf > 0.0) {
            /* Filtered derivative on measurement (D-on-PV) */
            d_term = -pid.kc * pid.td * (y - prev_y) / ts;
            /* Simple first-order filter: smooth d_term */
            /* (Full filter implementation would use state; simplified here) */
        }
        double u = p_term + integral + d_term;

        /* Clamp valve: 0-100% */
        if (u > 100.0) { u = 100.0; }
        if (u < 0.0)   { u = 0.0; }

        /* FOPDT process simulation (Euler) */
        double dy = (model.k * u - y + 20.0) / model.tau * ts;  /* +20 for ambient offset */
        /* Delay: simplest approach for this example - use delayed u */
        y += dy;

        /* Print every 50 seconds */
        if (i % 100 == 0) {
            printf("  %8.1f  %12.2f  %12.2f  %12.2f\n", t, y, u, error);
        }

        prev_y = y;
        prev_error = error;
        (void)prev_error;
    }

    /* Compare with Ziegler-Nichols */
    printf("\nComparison with Ziegler-Nichols:\n");
    simc_print_comparison_table(&model, stdout);

    /* Robustness */
    double ms = simc_compute_ms(&pid, &model, 200);
    double gm, pm;
    simc_compute_margins(&pid, &model, &gm, &pm, 200);

    printf("SIMC PID Robustness:\n");
    printf("  Ms = %.3f  |  GM = %.1f dB  |  PM = %.1f deg\n", ms, gm, pm);
    printf("  Rating: %s\n",
           ms < 1.4 ? "Excellent" :
           ms < 1.6 ? "Good" : "Acceptable");

    printf("\nTemperature control simulation complete.\n");
    return 0;
}
