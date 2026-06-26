/**
 * @file example_level_loop.c
 * @brief L6 Canonical Problem: Level Loop Lambda Tuning
 *
 * Demonstrates lambda tuning for a surge tank level control loop.
 * Level control has two distinct philosophies:
 *
 * 1. Tight level control: PI with moderate gain, used for boiler drums
 *    and reactor levels where level variation must be minimized.
 *
 * 2. Averaging level control: P-only or low-gain PI, used for surge
 *    tanks where the goal is to smooth downstream flow variations.
 *    Large lambda creates "averaging" behavior - the tank absorbs
 *    flow disturbances rather than passing them downstream.
 *
 * Process: FOPDT with K=0.8 %/%, T=300s, L=5s
 * Design: lambda=25s (lambda/L=5.0, averaging level control)
 *
 * L6 Canonical Problem - Reference:
 * Seborg, Edgar, Mellichamp (2016), Chapter 13.
 * Myke King (2016) "Process Control: A Practical Approach", Chapter 12.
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
    printf("  LAMBDA TUNING: LEVEL LOOP EXAMPLE\n");
    printf("  Surge Tank Averaging Level Control\n");
    printf("============================================================\n\n");

    /* Step 1: Define the process model
     *
     * Level loops are slow: T=300s, L=5s.
     * L/T = 0.017: strongly lag-dominant, PI is natural choice.
     *
     * For surge tanks, the goal is NOT tight level control.
     * Instead, we want the tank to absorb inflow disturbances
     * (averaging control) to smooth the outflow to downstream
     * processes. This requires a LARGE lambda.
     */
    printf("Step 1: Process Model (FOPDT)\n");
    fopdt_model_t tank;
    tank.K = 0.8;     /* % level per % valve (dimensionless gain) */
    tank.T = 300.0;   /* seconds - tank residence time */
    tank.L = 5.0;     /* seconds - sensor/actuator delay */
    tank.y0 = 50.0;   /* % - initial level (50% full) */
    tank.u0 = 50.0;   /* % - initial valve opening */
    tank.bias = 50.0; /* % - operating level */

    printf("  K = %.2f %% / %%\n", tank.K);
    printf("  T = %.1f seconds (%.1f minutes)\n", tank.T, tank.T / 60.0);
    printf("  L = %.1f seconds\n", tank.L);
    printf("  L/T ratio = %.3f (strongly lag-dominant)\n",
           tank.L / tank.T);

    /* Step 2: Lambda selection for level control
     *
     * For averaging level control, lambda should be much larger
     * than the dead time to achieve the smoothing objective.
     *
     * lambda/L = 3.0 => moderately aggressive level control
     * lambda/L = 5.0 => averaging level control (recommended)
     * lambda/L = 10.0 => very smooth, tank absorbs most disturbances
     */
    printf("\nStep 2: Lambda Selection for Averaging Control\n");
    double lambda_tight     = lambda_recommend_from_L(tank.L, 2);
    double lambda_averaging = 25.0;
    double lambda_smooth    = lambda_recommend_from_L(tank.L, 3);

    printf("  lambda/L=2.0 (tight level):  lambda=%.1f s\n", lambda_tight);
    printf("  lambda/L=5.0 (averaging):    lambda=%.1f s\n", lambda_averaging);
    printf("  lambda/L=3.0 (robust):       lambda=%.1f s\n", lambda_smooth);

    double lambda = lambda_averaging;
    printf("  Selected lambda=%.1f s (lambda/L=%.1f, averaging)\n",
           lambda, lambda / tank.L);

    /* Step 3: PI tuning for both strategies
     *
     * Formula: Kc = T / (K * (lambda + L))
     *          Ti = T
     *
     * For tight control (lambda=10s):  Kc = 300/(0.8*15) = 25.0
     * For averaging (lambda=25s):     Kc = 300/(0.8*30) = 12.5
     */
    printf("\nStep 3: Lambda PI Tuning Comparison\n");
    double Kc_avg, Ti_avg;
    lambda_tuning_pi(&tank, lambda_averaging, &Kc_avg, &Ti_avg);
    printf("  Averaging (lambda=%.0f): Kc=%.4f, Ti=%.1f s\n",
           lambda_averaging, Kc_avg, Ti_avg);

    double Kc_tight, Ti_tight;
    lambda_tuning_pi(&tank, lambda_tight, &Kc_tight, &Ti_tight);
    printf("  Tight     (lambda=%.0f): Kc=%.4f, Ti=%.1f s\n",
           lambda_tight, Kc_tight, Ti_tight);

    double Kc_smooth_val, Ti_smooth_val;
    lambda_tuning_pi(&tank, lambda_smooth, &Kc_smooth_val, &Ti_smooth_val);
    printf("  Smooth    (lambda=%.0f): Kc=%.4f, Ti=%.1f s\n",
           lambda_smooth, Kc_smooth_val, Ti_smooth_val);

    printf("\n  Averaging control uses lower Kc = less aggressive\n");
    printf("  valve movements, smoother downstream flow.\n");

    /* Step 4: Closed-loop simulation - averaging control
     *
     * Simulate a setpoint change from 50% to 60% level.
     */
    printf("\nStep 4: Averaging Level Control Simulation\n");
    sim_config_t sim;
    sim.process = tank;
    sim.controller.Kc_isa = Kc_avg;
    sim.controller.Ti_isa = Ti_avg;
    sim.controller.Td_isa = 0.0;
    sim.setpoint = 60.0;    /* Raise level from 50% to 60% */
    sim.sim_time = 3000.0;  /* Simulate for 50 minutes */
    sim.sim_dt = 1.0;       /* 1 second step (slow dynamics) */
    sim.enable_aw = 1;
    sim.u_min = 0.0;
    sim.u_max = 100.0;
    sim.noise_std = 0.1;    /* Minimal level sensor noise */

    int n_steps = (int)(sim.sim_time / sim.sim_dt) + 1;
    sim_result_t *sr = lambda_sim_result_allocate(n_steps);
    if (sr) {
        lambda_simulate_closed_loop(&sim, sr);
        printf("  Averaging control results:\n");
        printf("    IAE:              %.1f\n", sr->IAE);
        printf("    ISE:              %.1f\n", sr->ISE);
        printf("    TV (control):     %.3f\n", sr->TV);
        printf("    Overshoot:        %.1f %%\n", sr->overshoot_pct);
        printf("    Settling time:    %.0f sec (%.1f min)\n",
               sr->settling_time, sr->settling_time / 60.0);
        printf("    Achieved CL time: ~%.0f sec (%.1f min)\n",
               sr->settling_time / 4.0, sr->settling_time / 4.0 / 60.0);
        lambda_sim_result_free(sr);
    }

    /* Step 5: Compare with tight control simulation */
    printf("\nStep 5: Tight vs Averaging Control Comparison\n");
    sim.controller.Kc_isa = Kc_tight;
    sim.controller.Ti_isa = Ti_tight;
    sim_result_t *sr_tight = lambda_sim_result_allocate(n_steps);
    if (sr_tight) {
        lambda_simulate_closed_loop(&sim, sr_tight);
        printf("  Tight control results:\n");
        printf("    IAE:              %.1f\n", sr_tight->IAE);
        printf("    Settling time:    %.0f sec (%.1f min)\n",
               sr_tight->settling_time,
               sr_tight->settling_time / 60.0);
        printf("    TV (control):     %.3f\n", sr_tight->TV);
        printf("    Overshoot:        %.1f %%\n", sr_tight->overshoot_pct);
        lambda_sim_result_free(sr_tight);
    }

    /* Step 6: Disturbance rejection concept
     *
     * L6 Canonical Problem: Load disturbances are changes in
     * inflow to the surge tank. The controller must maintain
     * level by adjusting outflow. Averaging control smooths
     * the outflow response, reducing disturbance propagation.
     */
    printf("\nStep 6: Disturbance Rejection Analysis\n");
    printf("  With lambda/L=5.0 (averaging):\n");
    printf("    - Outflow changes are gradual\n");
    printf("    - Downstream processes see smoothed flow\n");
    printf("    - Level excursions are larger but acceptable\n");
    printf("  With lambda/L=2.0 (tight):\n");
    printf("    - Outflow changes quickly\n");
    printf("    - Disturbances pass through to downstream\n");
    printf("    - Level stays closer to setpoint\n");

    /* Step 7: P-Only Averaging Control
     *
     * For surge tanks, many practitioners use P-only control.
     * The proportional band is set to the allowable level range.
     * No integral action means the level can float within the
     * tank capacity, providing maximum smoothing.
     */
    printf("\nStep 7: P-Only Averaging Control\n");
    double Kc_p = 100.0 / 20.0;  /* 20% proportional band yields Kc=5 */
    printf("  P-only controller: Kc = %.2f\n", Kc_p);
    printf("  Proportional band = 20%% of level span\n");
    printf("  Without integral action, level floats within tank capacity.\n");
    printf("  This provides MAXIMUM outflow smoothing.\n");
    printf("  Steady-state offset is acceptable for surge tanks.\n");
    printf("  The tank itself acts as a low-pass filter for flow.\n");

    /* Step 8: Verification of robustness */
    printf("\nStep 8: Robustness Verification\n");
    lambda_design_t design_avg = {
        lambda_averaging,
        lambda_averaging / tank.L,
        0, 0.1, 1.0, 0.0
    };
    lambda_tuning_result_t result_avg;
    lambda_tuning_full(&tank, &design_avg, &result_avg);
    lambda_print_tuning_report(&result_avg);

    printf("\n============================================================\n");
    printf("  Level loop tuning complete.\n");
    printf("  Key insight: Lambda/L ratio controls the\n");
    printf("  tightness-vs-smoothing trade-off for surge tanks.\n");
    printf("============================================================\n");

    return 0;
}