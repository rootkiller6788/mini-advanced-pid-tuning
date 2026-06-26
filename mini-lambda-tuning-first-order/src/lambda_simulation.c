/**
 * @file lambda_simulation.c
 * @brief Process Simulation Utilities for Lambda Tuning
 *
 * Provides simulation utilities for testing lambda-tuned controllers.
 * Includes step response generation, disturbance simulation, and
 * comparison between different tuning methods.
 *
 * Knowledge Levels: L2 Core Concepts, L6 Canonical Problems
 */

#include "lambda_tuning.h"
#include "lambda_analysis.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/*===========================================================================
 * L2: Disturbance Simulation
 *===========================================================================*/

/**
 * Generate a load disturbance step at the process input
 *
 * L6 Canonical Problem: Load disturbances are changes in process
 * conditions that affect the PV. Examples: feed composition change,
 * ambient temperature change, downstream pressure change.
 *
 * This function adds a disturbance to the simulation by modifying
 * the effective input to the process model.
 */
double lambda_load_disturbance_step(double base_input, double disturbance,
                                     double t, double t_disturbance)
{
    if (t >= t_disturbance) {
        return base_input + disturbance;
    }
    return base_input;
}

/**
 * Simulate sinusoidal measurement noise
 *
 * L6: Measurement noise is ubiquitous in industrial processes.
 * Typical sources: electrical noise (50/60 Hz), sensor vibration,
 * process turbulence. A sinusoidal model captures periodic
 * noise components.
 */
double lambda_sinusoidal_noise(double amplitude, double frequency,
                                double t, double phase)
{
    return amplitude * sin(2.0 * M_PI * frequency * t + phase);
}

/*===========================================================================
 * L6: Multi-Loop Simulation Comparison
 *===========================================================================*/

/**
 * Compare multiple tuning methods on the same process
 *
 * L6 Canonical Problem: When commissioning a PID controller,
 * engineers often compare several tuning methods to select the
 * best one for the specific process requirements.
 *
 * This function runs simulations for lambda tuning, SIMC,
 * and CHR methods, computing performance indices for comparison.
 */
typedef struct {
    const char *method_name;
    double Kc;
    double Ti;
    double Td;
    double IAE;
    double ISE;
    double ITAE;
    double TV;
    double overshoot_pct;
    double settling_time;
} tuning_comparison_t;

int lambda_compare_tuning_methods(const fopdt_model_t *model,
                                   double lambda,
                                   tuning_comparison_t *comparisons,
                                   int max_methods)
{
    /* L6: Compare lambda, SIMC, CHR setpoint, CHR disturbance.
     *
     * Each method is simulated with a setpoint change and the
     * resulting performance indices are compared.
     */
    if (!model || !comparisons || max_methods < 1) return -1;

    int count = 0;

    /* Method 1: Lambda tuning (PI) */
    if (count < max_methods) {
        lambda_tuning_pi(model, lambda,
                         &comparisons[count].Kc,
                         &comparisons[count].Ti);
        comparisons[count].Td = 0.0;
        comparisons[count].method_name = "Lambda PI";
        count++;
    }

    /* Method 2: Lambda tuning (PID) */
    if (count < max_methods && model->L / model->T > 0.2) {
        lambda_tuning_pid(model, lambda,
                          &comparisons[count].Kc,
                          &comparisons[count].Ti,
                          &comparisons[count].Td);
        comparisons[count].method_name = "Lambda PID";
        count++;
    }

    /* Method 3: SIMC PI */
    if (count < max_methods) {
        lambda_skogestad_simc_pi(model, lambda,
                                  &comparisons[count].Kc,
                                  &comparisons[count].Ti);
        comparisons[count].Td = 0.0;
        comparisons[count].method_name = "SIMC PI";
        count++;
    }

    /* Method 4: CHR setpoint tracking */
    if (count < max_methods && model->L > 0.0) {
        lambda_chr_tuning(model, 0, 0,
                          &comparisons[count].Kc,
                          &comparisons[count].Ti,
                          &comparisons[count].Td);
        comparisons[count].method_name = "CHR Setpoint";
        count++;
    }

    /* Method 5: CHR disturbance rejection */
    if (count < max_methods && model->L > 0.0) {
        lambda_chr_tuning(model, 1, 0,
                          &comparisons[count].Kc,
                          &comparisons[count].Ti,
                          &comparisons[count].Td);
        comparisons[count].method_name = "CHR Disturb";
        count++;
    }

    /* Simulate each method */
    for (int i = 0; i < count; i++) {
        sim_config_t sim;
        memset(&sim, 0, sizeof(sim));
        sim.process = *model;
        sim.controller.Kc_isa = comparisons[i].Kc;
        sim.controller.Ti_isa = comparisons[i].Ti;
        sim.controller.Td_isa = comparisons[i].Td;
        sim.setpoint = 1.0;
        sim.sim_time = 20.0 * model->T;
        sim.sim_dt = model->T / 100.0;
        if (sim.sim_dt < 0.001) sim.sim_dt = 0.001;
        sim.enable_aw = 1;
        sim.u_min = -100.0;
        sim.u_max = 100.0;

        int n_steps = (int)(sim.sim_time / sim.sim_dt) + 1;
        sim_result_t *sr = lambda_sim_result_allocate(n_steps);
        if (!sr) continue;

        if (lambda_simulate_closed_loop(&sim, sr) == 0) {
            comparisons[i].IAE = sr->IAE;
            comparisons[i].ISE = sr->ISE;
            comparisons[i].ITAE = sr->ITAE;
            comparisons[i].TV = sr->TV;
            comparisons[i].overshoot_pct = sr->overshoot_pct;
            comparisons[i].settling_time = sr->settling_time;
        }
        lambda_sim_result_free(sr);
    }

    return count;
}

/**
 * Print comparison table of tuning methods
 */
void lambda_print_comparison(const tuning_comparison_t *comparisons, int n)
{
    printf("\n");
    printf("=====================================================================\n");
    printf("                TUNING METHOD COMPARISON\n");
    printf("=====================================================================\n");
    printf("%-16s %8s %8s %8s %8s %8s %8s %8s\n",
           "Method", "Kc", "Ti", "Td", "IAE", "ISE", "ITAE", "OS%");
    printf("---------------------------------------------------------------------\n");

    for (int i = 0; i < n; i++) {
        printf("%-16s %8.3f %8.2f %8.3f %8.3f %8.3f %8.1f %7.1f\n",
               comparisons[i].method_name,
               comparisons[i].Kc,
               comparisons[i].Ti,
               comparisons[i].Td,
               comparisons[i].IAE,
               comparisons[i].ISE,
               comparisons[i].ITAE,
               comparisons[i].overshoot_pct);
    }
    printf("=====================================================================\n");
}

/*===========================================================================
 * L6: Process-Specific Simulation Templates
 *===========================================================================*/

/**
 * Create a typical temperature loop FOPDT model
 *
 * L6 Canonical Problem: Temperature loops are the most common
 * PID applications. Typical dynamics:
 * - Time constant: 60-600 s (thermal mass)
 * - Dead time: 10-60 s (transport delay)
 * - Gain: 0.5-2.0 degC/% (heating/cooling efficiency)
 *
 * This represents a jacketed reactor temperature loop.
 * Reference: Seborg et al. (2016), Chapter 2.
 */
fopdt_model_t lambda_create_temperature_loop(void)
{
    fopdt_model_t m;
    m.K = 1.2;      /* degC/% valve opening */
    m.T = 180.0;    /* seconds - thermal time constant */
    m.L = 30.0;     /* seconds - jacket transport delay */
    m.bias = 80.0;  /* degC - operating point */
    m.y0 = 25.0;    /* degC - ambient temperature */
    m.u0 = 50.0;    /* % - initial valve opening */
    return m;
}

/**
 * Create a typical flow loop FOPDT model
 *
 * L6 Canonical Problem: Flow loops are the fastest process
 * control loops. Typical dynamics:
 * - Time constant: 1-10 s
 * - Dead time: 0.5-3 s (pipe transport delay)
 * - Gain: 0.5-2.0 (flow units/% valve)
 *
 * Flow loops typically use PI control (no derivative) due to
 * noise and fast dynamics. Lambda = 1-3 s is typical.
 */
fopdt_model_t lambda_create_flow_loop(void)
{
    fopdt_model_t m;
    m.K = 1.5;      /* m3/hr per % valve */
    m.T = 5.0;      /* seconds */
    m.L = 1.0;      /* seconds */
    m.bias = 50.0;  /* m3/hr */
    m.y0 = 0.0;
    m.u0 = 33.0;    /* % */
    return m;
}

/**
 * Create a typical level loop FOPDT model
 *
 * L6 Canonical Problem: Level control can be either tight
 * (e.g., boiler drum level) or averaging (e.g., surge tank).
 * Tight level uses PI with moderate gain; averaging uses
 * P-only or low-gain PI.
 *
 * Level is an integrating process for pump discharge,
 * but can be approximated as FOPDT with large T for
 * self-regulating configurations (gravity discharge).
 */
fopdt_model_t lambda_create_level_loop(void)
{
    fopdt_model_t m;
    m.K = 0.8;      /* % level per % valve */
    m.T = 300.0;    /* seconds - large tank */
    m.L = 5.0;      /* seconds */
    m.bias = 50.0;  /* % */
    m.y0 = 50.0;
    m.u0 = 50.0;
    return m;
}

/**
 * Create a typical pressure loop FOPDT model
 *
 * L6 Canonical Problem: Pressure loops are fast, similar to
 * flow loops. Gas pressure responds quickly to valve changes.
 *
 * Typical dynamics:
 * - Time constant: 2-20 s (gas volume)
 * - Dead time: 0.5-5 s
 */
fopdt_model_t lambda_create_pressure_loop(void)
{
    fopdt_model_t m;
    m.K = 2.0;      /* bar per % valve */
    m.T = 10.0;     /* seconds */
    m.L = 2.0;      /* seconds */
    m.bias = 5.0;   /* bar */
    m.y0 = 1.0;     /* bar (atmospheric) */
    m.u0 = 20.0;    /* % */
    return m;
}

/*===========================================================================
 * L8: Stiction Simulation
 *===========================================================================*/

/**
 * Simulate valve stiction in control loop
 *
 * L8 Advanced: Valve stiction (static friction) is the most common
 * cause of poor loop performance. It causes stick-slip motion:
 * the valve stem doesn't move until the controller output
 * overcomes static friction, then it jumps.
 *
 * Stiction model (Choudhury et al., 2005):
 * - deadband S: minimum change before movement
 * - stickband J: additional force to overcome static friction
 * - When |u - u_prev| < S: no movement
 * - When |u - u_prev| >= S + J: valve moves
 * - When S < |u - u_prev| < S+J: valve sticks
 *
 * Returns actual valve position after stiction.
 */
double lambda_stiction_model(double u_demanded, double *u_valve_prev,
                              double S, double J)
{
    if (!u_valve_prev) return u_demanded;

    double du = u_demanded - *u_valve_prev;
    double abs_du = fabs(du);

    if (abs_du < S) {
        /* Deadband: no movement */
        return *u_valve_prev;
    } else if (abs_du >= S + J) {
        /* Overcome stiction: valve moves */
        double u_new = u_demanded;
        *u_valve_prev = u_new;
        return u_new;
    } else {
        /* Stickband: valve may or may not move (probabilistic) */
        /* Simplified: moves to demanded position */
        *u_valve_prev = u_demanded;
        return u_demanded;
    }
}

/*===========================================================================
 * Utility: Print simulation summary
 *===========================================================================*/

void lambda_print_simulation_summary(const sim_result_t *result)
{
    if (!result) {
        printf("Error: NULL simulation result.\n");
        return;
    }

    printf("\n");
    printf("============================================================\n");
    printf("         SIMULATION RESULTS SUMMARY\n");
    printf("============================================================\n\n");
    printf("Performance Indices:\n");
    printf("  IAE:              %10.3f\n", result->IAE);
    printf("  ISE:              %10.3f\n", result->ISE);
    printf("  ITAE:             %10.1f\n", result->ITAE);
    printf("  TV (control):     %10.3f\n", result->TV);
    printf("\nTransient Response:\n");
    printf("  Overshoot:        %9.1f %%\n", result->overshoot_pct);
    printf("  Settling time:    %9.2f s\n", result->settling_time);
    printf("============================================================\n");
}
