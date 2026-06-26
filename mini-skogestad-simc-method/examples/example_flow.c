/**
 * @file example_flow.c
 * @brief End-to-end example: SIMC PI tuning for flow control loop
 *
 * Demonstrates SIMC tuning for a fast, delay-dominant flow loop where
 * derivative action is contraindicated (amplifies noise).
 *
 * L6 canonical problem: Flow control with orifice plate measurement.
 *
 * Process: k=0.8 [(m^3/h)/%valve], tau=3s, theta=1s
 * tau/theta = 3 < 8 => delay-dominant, PI recommended.
 *
 * The example also shows 2-DOF setpoint weighting to reduce overshoot
 * and compares SIMC with IMC and Lambda tuning.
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
    printf("║  SIMC Flow Control: Orifice Plate Loop       ║\n");
    printf("╚══════════════════════════════════════════════╝\n\n");

    /* Process: fast flow loop */
    simc_fopdt_t model = {0.8, 3.0, 1.0};

    printf("Process: Flow control loop (orifice plate)\n");
    printf("  Gain  k     = %.2f (m^3/h) / %%valve\n", model.k);
    printf("  Time const  = %.1f s\n", model.tau);
    printf("  Delay       = %.1f s\n", model.theta);
    printf("  tau/theta   = %.1f (%s)\n",
           model.tau / model.theta,
           simc_is_lag_dominant(&model) ? "lag-dominant" : "delay-dominant");
    printf("\n");

    /* SIMC PI tuning */
    simc_tuning_spec_t spec;
    spec.tau_c          = model.theta;  /* Standard */
    spec.ms_target      = 1.6;
    spec.use_derivative = 0;  /* No derivative on flow (noise sensitive) */
    spec.n_filter       = 20.0;  /* Stronger filter for noisy flow signal */

    simc_pid_params_t pid;
    if (simc_tune_fopdt(&model, &spec, &pid) != 0) {
        printf("ERROR: SIMC tuning failed!\n");
        return 1;
    }

    printf("SIMC PI Tuning:\n");
    printf("  Kc   = %.4f\n", pid.kc);
    printf("  tauI = %.2f s\n", pid.ti);
    printf("\n");

    /* Apply setpoint weighting for reduced overshoot */
    double beta = simc_recommend_beta(&pid, 0.10); /* 10% overshoot target */
    simc_apply_setpoint_weighting(&pid, beta, 0.0);
    printf("Setpoint weighting (2-DOF):\n");
    printf("  beta  = %.2f (reduced proportional kick)\n", pid.beta);
    printf("  gamma = %.2f (no derivative on setpoint)\n", pid.gamma);
    printf("  Expected overshoot: ~10%%\n\n");

    /* Simulate step response with PI + 2-DOF */
    double ts = 0.05;  /* 50ms sampling (fast loop) */
    int n_steps = 2000;
    double setpoint = 50.0;  /* 50 m^3/h */
    double y = 0.0;
    double integral = 0.0;
    double prev_y = 0.0; (void)prev_y;

    printf("Step response to setpoint = %.0f m^3/h:\n", setpoint);
    printf("  %8s  %12s  %12s  %12s\n", "Time[s]", "Flow[m3/h]", "Valve[%%]", "Error");

    int i;
    for (i = 0; i < n_steps; i++) {
        double t = i * ts;
        double error = setpoint - y;

        /* PI with setpoint weighting: e_p = beta*setpoint - y */
        double p_term = pid.kc * (pid.beta * setpoint - y);
        integral += (pid.kc / pid.ti) * error * ts;
        double u = p_term + integral;

        if (u > 100.0) u = 100.0;
        if (u < 0.0)   u = 0.0;

        /* FOPDT flow process */
        double dy = (model.k * u - y) / model.tau * ts;
        y += dy;

        if (i % 100 == 0) {
            printf("  %8.1f  %12.3f  %12.2f  %12.3f\n", t, y, u, error);
        }

        prev_y = y;
    }

    /* Method comparison */
    printf("\n=== Tuning Method Comparison ===\n");
    printf("(All methods applied to same process)\n\n");
    simc_print_comparison_table(&model, stdout);

    /* Robustness */
    double ms = simc_compute_ms(&pid, &model, 200);
    double gm, pm;
    simc_compute_margins(&pid, &model, &gm, &pm, 200);
    double dmax = simc_delay_margin(&pid, &model, 200);

    printf("SIMC PI with 2-DOF Robustness:\n");
    printf("  Ms              = %.3f\n", ms);
    printf("  Gain margin     = %.1f dB\n", gm);
    printf("  Phase margin    = %.1f deg\n", pm);
    printf("  Delay margin    = %.3f s\n", dmax);
    printf("  Interpretation:  %s\n",
           (pm > 45.0 && ms < 1.6) ? "Good robustness" :
           (pm > 30.0 && ms < 2.0) ? "Adequate" : "Marginal");

    printf("\nFlow control simulation complete.\n");
    return 0;
}
