/**
 * @file example_level.c
 * @brief End-to-end example: SIMC tuning for surge tank level control
 *
 * Demonstrates the complete SIMC workflow:
 *   1. Define the process (integrating tank)
 *   2. Apply SIMC tuning for level control
 *   3. Simulate closed-loop step response
 *   4. Analyze robustness margins
 *
 * This is a canonical L6 problem: level control of an integrating process.
 *
 * Process: Cylindrical tank, A=2 m^2 cross-section, max flow = 0.1 m^3/s,
 *          level measurement delay = 2 seconds.
 *
 * Integrating gain: k_prime = 1/A = 0.5 [m / (m^3/s)] = 0.5 [1/m^2]
 * Delay: theta = 2 seconds
 */

#include "simc_core.h"
#include "simc_tuning.h"
#include "simc_model.h"
#include "simc_robustness.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("\n");
    printf("╔══════════════════════════════════════════════╗\n");
    printf("║  SIMC Level Control: Surge Tank Example      ║\n");
    printf("╚══════════════════════════════════════════════╝\n\n");

    /* Step 1: Define process model */
    double tank_area = 2.0;    /* m^2 */
    double max_flow  = 0.1;    /* m^3/s */
    double delay     = 2.0;    /* seconds (measurement + valve) */

    printf("Process: Cylindrical surge tank\n");
    printf("  Cross-sectional area A = %.1f m^2\n", tank_area);
    printf("  Maximum flow rate     = %.3f m^3/s\n", max_flow);
    printf("  Measurement delay     = %.1f s\n", delay);

    /* Step 2: SIMC tuning for surge level (smooth control) */
    simc_integ_t integ_model;
    integ_model.k_prime = 1.0 / tank_area;  /* = 0.5 [1/m^2] */
    integ_model.theta   = delay;

    simc_tuning_spec_t spec;
    spec.tau_c          = 3.0 * delay;  /* Smooth: tau_c = 3*theta */
    spec.ms_target      = 1.3;
    spec.use_derivative = 0;
    spec.n_filter       = 10.0;

    simc_pid_params_t pid;
    if (simc_tune_pi_integrating(&integ_model, &spec, &pid) != 0) {
        printf("ERROR: SIMC tuning failed!\n");
        return 1;
    }

    printf("\nSIMC Tuning (Smooth Level Control):\n");
    printf("  Desired tau_c = %.1f s\n", spec.tau_c);
    printf("  Kc  = %.4f (proportional gain)\n", pid.kc);
    printf("  tauI = %.1f s (integral time)\n", pid.ti);
    printf("\n");

    /* Step 3: Simulate closed-loop step response */
    /* For integrating process with PI control, simulate 200 seconds */
    double ts = 0.1;  /* 100ms sampling */
    int n_steps = 2000;
    double setpoint = 1.0;  /* 1 meter level setpoint */
    double y = 0.0;          /* Initial level = 0 */
    double integral = 0.0;
    double u = 0.0;
    double prev_error = 0.0;

    printf("Step response to setpoint = %.1f m:\n", setpoint);
    printf("  %8s  %10s  %10s\n", "Time[s]", "Level[m]", "Flow[m3/s]");

    int i;
    for (i = 0; i < n_steps; i++) {
        double t = i * ts;
        double error = setpoint - y;

        /* PI controller with anti-windup on flow limits */
        double u_raw = pid.kc * error + integral;
        if (u_raw > max_flow) u_raw = max_flow;
        if (u_raw < 0.0) u_raw = 0.0;
        u = u_raw;

        /* Integrating process: dy/dt = k_prime * flow (simplified) */
        double dy = integ_model.k_prime * u * ts;
        y += dy;

        /* Integral update with anti-windup */
        if (pid.ti > 0.0) {
            double i_update = (pid.kc / pid.ti) * error * ts;
            /* Back-calculation: if saturated, don't increase integral further */
            if ((u_raw >= max_flow && error > 0) || (u_raw <= 0.0 && error < 0)) {
                /* Hold integral (anti-windup) */
            } else {
                integral += i_update;
            }
        }

        /* Print every 10 seconds */
        if (i % 100 == 0) {
            printf("  %8.1f  %10.4f  %10.4f\n", t, y, u);
        }

        prev_error = error;
        (void)prev_error;
    }

    /* Step 4: Robustness analysis (on equivalent FOPDT for margins) */
    simc_fopdt_t fopdt_equiv;
    fopdt_equiv.k     = integ_model.k_prime * 100.0;  /* Approx FOPDT */
    fopdt_equiv.tau   = 100.0;  /* Very large tau ~ integrating */
    fopdt_equiv.theta = delay;

    double ms = simc_compute_ms(&pid, &fopdt_equiv, 200);
    double gm, pm;
    simc_compute_margins(&pid, &fopdt_equiv, &gm, &pm, 200);

    printf("\nRobustness Analysis:\n");
    printf("  Maximum sensitivity Ms = %.3f\n", ms);
    printf("  Gain margin GM         = %.1f dB\n", gm);
    printf("  Phase margin PM        = %.1f degrees\n", pm);
    printf("  Interpretation: %s\n",
           ms < 1.4 ? "Robust (conservative)" :
           ms < 1.6 ? "Standard industrial" :
           ms < 2.0 ? "Aggressive (acceptable)" : "Unacceptable");

    printf("\nLevel control simulation complete.\n");
    return 0;
}
