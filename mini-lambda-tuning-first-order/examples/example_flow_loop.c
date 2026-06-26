/**
 * @file example_flow_loop.c
 * @brief L6 Canonical Problem: Flow Loop Lambda Tuning
 *
 * Demonstrates lambda tuning for a fast flow control loop.
 * Flow loops are the fastest process control loops in industry,
 * characterized by small time constants (1-10s), short dead times
 * (0.5-3s pipe transport delay), and noisy measurements.
 *
 * Process: FOPDT with K=1.5 m3/hr/%, T=5s, L=1s
 * Design: lambda=1.5s (lambda/L=1.5, fast response)
 *
 * L6 Canonical Problem - Reference:
 * Seborg, Edgar, Mellichamp (2016), Chapter 13.
 */

#include "lambda_tuning.h"
#include "lambda_analysis.h"
#include "lambda_identification.h"
#include "lambda_pid.h"
#include "lambda_discrete.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("============================================================\n");
    printf("  LAMBDA TUNING: FLOW LOOP EXAMPLE\n");
    printf("  Process Liquid Flow Control\n");
    printf("============================================================\n\n");

    /* Step 1: Define the process model
     *
     * Flow loops are fast: T=5s, L=1s.
     * L/T = 0.2: borderline for derivative. PI recommended.
     *
     * Flow measurements are typically noisy (turbulence, pump ripple).
     * Derivative action amplifies noise, so PI is standard for flow.
     */
    printf("Step 1: Process Model (FOPDT)\n");
    fopdt_model_t flow;
    flow.K = 1.5;     /* (m3/hr) per % valve */
    flow.T = 5.0;     /* seconds */
    flow.L = 1.0;     /* seconds - pipe transport delay */
    flow.y0 = 0.0;    /* m3/hr - initial flow (pump off) */
    flow.u0 = 33.0;   /* % - initial valve position */
    flow.bias = 50.0; /* m3/hr - operating flow rate */

    printf("  K = %.2f (m3/hr)/%%\n", flow.K);
    printf("  T = %.1f seconds\n", flow.T);
    printf("  L = %.1f seconds\n", flow.L);
    printf("  L/T ratio = %.2f (PI recommended, derivative avoided)\n",
           flow.L / flow.T);

    /* Step 2: Lambda selection for flow loop */
    printf("\nStep 2: Lambda Selection\n");
    double lambda_moderate = lambda_recommend_from_L(flow.L, 2);
    printf("  lambda/L=2.0 (moderate):   lambda=%.1f s\n", lambda_moderate);

    double lambda_aggressive = 1.0 * flow.L;
    printf("  lambda/L=1.0 (aggressive): lambda=%.1f s\n", lambda_aggressive);

    double lambda = 1.5;  /* lambda/L = 1.5, good balance for flow */
    printf("  Selected lambda=%.1f s (lambda/L=%.1f)\n",
           lambda, lambda / flow.L);

    /* Step 3: Lambda PI tuning */
    printf("\nStep 3: Lambda PI Tuning\n");
    double Kc, Ti;
    lambda_tuning_pi(&flow, lambda, &Kc, &Ti);
    printf("  Kc = %.4f  (controller gain)\n", Kc);
    printf("  Ti = %.1f s  (integral time)\n", Ti);

    /* Also compute SIMC for comparison */
    double Kc_simc, Ti_simc;
    lambda_skogestad_simc_pi(&flow, lambda, &Kc_simc, &Ti_simc);
    printf("  SIMC comparison: Kc=%.4f, Ti=%.1f s\n", Kc_simc, Ti_simc);

    /* Step 4: Robustness assessment */
    printf("\nStep 4: Robustness Assessment\n");
    lambda_design_t design_rob = {
        lambda, lambda / flow.L, 0, 0.1, 1.0, 0.0
    };
    lambda_tuning_result_t result;
    lambda_tuning_full(&flow, &design_rob, &result);
    lambda_print_tuning_report(&result);

    /* Step 5: Closed-loop simulation with measurement noise */
    printf("\nStep 5: Closed-Loop Simulation with Noise\n");
    sim_config_t sim;
    sim.process = flow;
    sim.controller.Kc_isa = Kc;
    sim.controller.Ti_isa = Ti;
    sim.controller.Td_isa = 0.0;
    sim.setpoint = 50.0;   /* Increase flow from 0 to 50 m3/hr */
    sim.sim_time = 60.0;   /* Simulate 60 seconds */
    sim.sim_dt = 0.05;     /* 50 ms step for fast dynamics */
    sim.enable_aw = 1;
    sim.u_min = 0.0;
    sim.u_max = 100.0;
    sim.noise_std = 0.3;   /* Flow measurement noise */

    int n_steps = (int)(sim.sim_time / sim.sim_dt) + 1;
    sim_result_t *sr = lambda_sim_result_allocate(n_steps);
    if (sr) {
        lambda_simulate_closed_loop(&sim, sr);
        printf("  IAE:              %.2f\n", sr->IAE);
        printf("  ISE:              %.2f\n", sr->ISE);
        printf("  TV (control):     %.3f\n", sr->TV);
        printf("  Overshoot:        %.1f %%\n", sr->overshoot_pct);
        printf("  Settling time:    %.2f seconds\n", sr->settling_time);
        if (sr->settling_time > 0)
            printf("  Achieved CL time: ~%.2f seconds\n",
                   sr->settling_time / 4.0);
        lambda_sim_result_free(sr);
    }

    /* Step 6: Discrete implementation for PLC/DCS */
    printf("\nStep 6: Discrete Implementation (PLC-ready)\n");
    double Ts = 0.1;  /* 100 ms scan period */
    discrete_pid_t dp;
    lambda_discrete_pid_init(&dp, Kc, Ti, 0.0, Ts, FORM_INCREMENTAL);
    lambda_discrete_pid_config(&dp, 0.0, 100.0, Ti * 0.3);
    printf("  Sampling period Ts = %.2f s\n", Ts);
    printf("  Discrete form: INCREMENTAL (velocity form)\n");
    printf("  Pre-computed coefficients:\n");
    printf("    a0 = %.6f  (proportional+integral+derivative)\n", dp.a0);
    printf("    a1 = %.6f  (previous error coefficient)\n", dp.a1);
    printf("    a2 = %.6f  (double previous error coefficient)\n", dp.a2);
    printf("  PLC implementation (velocity form):\n");
    printf("    du[k] = a0*e[k] + a1*e[k-1] + a2*e[k-2]\n");
    printf("    u[k] = clamp(u[k-1] + du[k], u_min, u_max)\n");

    /* Step 7: Verify anti-windup with saturation */
    printf("\nStep 7: Anti-Windup Verification\n");
    pid_state_t pid;
    lambda_pid_init(&pid, Kc, Ti, 0.0, Ts, 33.0, 50.0, 0.0);
    lambda_pid_set_limits(&pid, 0.0, 20.0, 0.0);
    lambda_pid_set_anti_windup(&pid, AW_BACK_CALCULATION, Ti * 0.3);

    double pv_aw = 0.0;
    double sp_aw = 50.0;
    double u_sat;
    printf("  Simulating with output limit = 20%%...\n");
    printf("  Time(s) |   PV    |   OP    | Sat?\n");
    printf("  --------|---------|---------|-----\n");

    for (int k = 0; k < 20; k++) {
        u_sat = lambda_pid_compute_isa(&pid, sp_aw, pv_aw, Ts);
        /* Simple process update */
        pv_aw += (u_sat - pv_aw) * Ts / flow.T;
        if (k % 5 == 0) {
            printf("  %6.1f  | %6.2f  | %6.2f  | %s\n",
                   k * Ts, pv_aw, u_sat,
                   (u_sat >= 19.99) ? "YES" : "no ");
        }
    }
    printf("  Anti-windup prevents integrator buildup during saturation.\n");

    printf("\n============================================================\n");
    printf("  Flow loop tuning complete.\n");
    printf("============================================================\n");

    return 0;
}