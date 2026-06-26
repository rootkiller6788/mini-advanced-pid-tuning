/**
 * @file example_temperature_loop.c
 * @brief L6 Canonical Problem: Temperature Loop Lambda Tuning
 *
 * Demonstrates the complete lambda tuning workflow for a
 * typical jacketed reactor temperature control loop.
 *
 * Process: FOPDT with K=1.2 degC/%, T=180s, L=30s
 * Design: lambda=60s (lambda/L=2.0, moderate robustness)
 */

#include "lambda_tuning.h"
#include "lambda_analysis.h"
#include "lambda_identification.h"
#include "lambda_pid.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("============================================================\n");
    printf("  LAMBDA TUNING: TEMPERATURE LOOP EXAMPLE\n");
    printf("  Jacketed Reactor Temperature Control\n");
    printf("============================================================\n\n");

    /* Step 1: Define the process model */
    printf("Step 1: Process Model (FOPDT)\n");
    printf("  G(s) = K*exp(-L*s) / (T*s + 1)\n");
    fopdt_model_t reactor;
    reactor.K = 1.2;     /* degC per % valve opening */
    reactor.T = 180.0;   /* seconds - jacket thermal time constant */
    reactor.L = 30.0;    /* seconds - transport delay */
    reactor.y0 = 25.0;   /* degC - ambient temperature */
    reactor.u0 = 50.0;   /* % - initial heating valve position */
    reactor.bias = 80.0; /* degC - operating temperature */

    printf("  K = %.2f degC/%%\n", reactor.K);
    printf("  T = %.1f seconds\n", reactor.T);
    printf("  L = %.1f seconds\n", reactor.L);
    printf("  L/T ratio = %.3f\n", reactor.L / reactor.T);
    printf("  (L/T < 0.2: lag-dominant, PI recommended)\n");

    /* Step 2: Choose lambda */
    printf("\nStep 2: Lambda Selection\n");
    double lambda = lambda_recommend_from_L(reactor.L, 2);
    printf("  Recommended lambda (moderate): %.1f seconds\n", lambda);
    printf("  lambda/L ratio = %.1f (>= 1.5 for robust design)\n", lambda / reactor.L);

    /* Step 3: Compute PI parameters (lag-dominant, PI sufficient) */
    printf("\nStep 3: Lambda PI Tuning\n");
    double Kc, Ti;
    lambda_tuning_pi(&reactor, lambda, &Kc, &Ti);
    printf("  Kc = %.4f\n", Kc);
    printf("  Ti = %.1f seconds\n", Ti);

    /* Step 4: Full quality assessment */
    printf("\nStep 4: Robustness Assessment\n");
    lambda_design_t design = {lambda, lambda/reactor.L, 0, 0.1, 1.0, 0.0};
    lambda_tuning_result_t result;
    lambda_tuning_full(&reactor, &design, &result);
    lambda_print_tuning_report(&result);

    /* Step 5: Verify */
    printf("\nStep 5: Verify robustness\n");
    int robust = lambda_verify_robustness(&result);
    printf("  Robustness check: %s\n",
           robust == 1 ? "ROBUST - safe to deploy" :
           robust == 0 ? "MARGINAL - review before deployment" :
                         "AGGRESSIVE - do not deploy without review");

    /* Step 6: Closed-loop simulation */
    printf("\nStep 6: Closed-Loop Simulation\n");
    sim_config_t sim;
    sim.process = reactor;
    sim.controller.Kc_isa = Kc;
    sim.controller.Ti_isa = Ti;
    sim.controller.Td_isa = 0.0;
    sim.setpoint = 80.0;  /* Heat to 80 degC */
    sim.sim_time = 1500.0;
    sim.sim_dt = 1.0;
    sim.enable_aw = 1;
    sim.u_min = 0.0;
    sim.u_max = 100.0;
    sim.noise_std = 0.05;

    int n_steps = (int)(sim.sim_time / sim.sim_dt) + 1;
    sim_result_t *sr = lambda_sim_result_allocate(n_steps);
    if (sr) {
        lambda_simulate_closed_loop(&sim, sr);
        printf("  IAE:              %.2f\n", sr->IAE);
        printf("  Overshoot:        %.1f %%\n", sr->overshoot_pct);
        printf("  Settling time:    %.1f seconds\n", sr->settling_time);
        if (sr->settling_time < sim.sim_time) {
            printf("  Closed-loop T_achieved: ~%.1f seconds\n",
                   sr->settling_time / 4.0);
        }
        lambda_sim_result_free(sr);
    }

    printf("\n============================================================\n");
    printf("  Temperature loop tuning complete.\n");
    printf("============================================================\n");

    return 0;
}
