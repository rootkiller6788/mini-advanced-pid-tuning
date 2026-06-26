/**
 * @file example_dc_motor.c
 * @brief L6-L7: DC Motor Speed Control PID Optimization
 *
 * Canonical problem: tune PID controller for a DC motor speed control loop
 * using model-free optimization. The motor transfer function (NASA benchmark):
 *
 *   G(s) = K / (Js + b)(Ls + R) + K²  ≈ K / (τ s + 1)
 *
 * Simplified FOPDT: K=150 RPM/V, τ=0.5s, θ=0.05s
 *
 * Three algorithms compete to find optimal PID parameters minimizing IAE.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/mfpo_types.h"
#include "../include/mfpo_nelder_mead.h"
#include "../include/mfpo_spsa.h"
#include "../include/mfpo_pso.h"

/* External */
extern double mfpo_pid_step_response(const mfpo_pid_params_t *params,
                                      const mfpo_fopdt_model_t *plant,
                                      const mfpo_sim_config_t *sim_cfg,
                                      mfpo_step_metrics_t *metrics_out);
extern void mfpo_sim_config_default(mfpo_sim_config_t *cfg);
extern void mfpo_rand_seed(unsigned int seed);

/* DC Motor plant: 12V, no-load 1000 RPM, τ=0.5s, small dead time */
static mfpo_fopdt_model_t g_dc_motor = {150.0, 0.5, 0.05};
static mfpo_sim_config_t g_sim;

static double motor_obj(const mfpo_pid_params_t *p, void *userdata)
{
    (void)userdata;
    return mfpo_pid_step_response(p, &g_dc_motor, &g_sim, NULL);
}

int main(void)
{
    printf("=== DC Motor Speed Control — Model-Free PID Optimization ===\n\n");

    /* Simulation config: 3-second test, 0.001s step */
    mfpo_sim_config_default(&g_sim);
    g_sim.sim_time = 3.0;
    g_sim.sim_dt = 0.001;
    g_sim.setpoint = 1000.0;  /* Setpoint: 1000 RPM */
    g_sim.setpoint_change_time = 0.2;
    g_sim.actuator_max = 12.0;   /* 12V max */
    g_sim.actuator_min = -12.0;
    g_sim.perf_index = MFPO_IAE;

    mfpo_param_bounds_t bounds = {0.0, 1.0, 0.0, 5.0, 0.0, 0.1};

    printf("Plant: DC Motor FOPDT(K=%.1f, tau=%.2f, theta=%.3f)\n",
           g_dc_motor.K, g_dc_motor.tau, g_dc_motor.theta);
    printf("Bounds: Kp [%.2f, %.2f], Ki [%.2f, %.2f], Kd [%.2f, %.2f]\n\n",
           bounds.Kp_min, bounds.Kp_max, bounds.Ki_min, bounds.Ki_max,
           bounds.Kd_min, bounds.Kd_max);

    /* ================================================================
     * Method 1: Nelder-Mead
     * ================================================================ */
    printf("--- Method 1: Nelder-Mead Simplex ---\n");
    {
        mfpo_nm_config_t cfg;
        mfpo_nm_config_init(&cfg);
        cfg.max_iter = 300;
        cfg.simplex_size = 0.05;
        cfg.tol_x = 1e-5;
        cfg.tol_f = 1e-4;

        double x0[3] = {0.05, 0.5, 0.001};
        mfpo_optim_result_t result;

        mfpo_nelder_mead_optimize(motor_obj, NULL, &bounds, x0, &cfg,
                                   &result, NULL);

        /* Evaluate final performance */
        mfpo_step_metrics_t metrics;
        mfpo_pid_step_response(&result.best_params, &g_dc_motor, &g_sim, &metrics);

        printf("  NM Result: Kp=%.4f, Ki=%.4f, Kd=%.4f\n",
               result.best_params.Kp, result.best_params.Ki, result.best_params.Kd);
        printf("  Cost (IAE): %.4f\n", result.best_cost);
        printf("  Rise: %.4fs, Settling: %.4fs, Overshoot: %.1f%%\n",
               metrics.rise_time, metrics.settling_time, metrics.overshoot_pct);
        printf("  Evals: %d, Converged: %s\n\n",
               result.func_evals, result.converged ? "YES" : "NO");
    }

    /* ================================================================
     * Method 2: SPSA
     * ================================================================ */
    printf("--- Method 2: SPSA (Stochastic) ---\n");
    {
        mfpo_spsa_config_t cfg;
        mfpo_spsa_config_init(&cfg);
        cfg.max_iter = 2000;
        cfg.a = 0.02;
        cfg.c = 0.005;
        cfg.n_grad_avg = 2;

        double x0[3] = {0.05, 0.5, 0.001};
        mfpo_optim_result_t result;

        mfpo_spsa_optimize(motor_obj, NULL, &bounds, x0, &cfg, &result, NULL);

        mfpo_step_metrics_t metrics;
        mfpo_pid_step_response(&result.best_params, &g_dc_motor, &g_sim, &metrics);

        printf("  SPSA Result: Kp=%.4f, Ki=%.4f, Kd=%.4f\n",
               result.best_params.Kp, result.best_params.Ki, result.best_params.Kd);
        printf("  Cost (IAE): %.4f\n", result.best_cost);
        printf("  Rise: %.4fs, Settling: %.4fs, Overshoot: %.1f%%\n",
               metrics.rise_time, metrics.settling_time, metrics.overshoot_pct);
        printf("  Evals: %d\n\n", result.func_evals);
    }

    /* ================================================================
     * Method 3: Particle Swarm Optimization
     * ================================================================ */
    printf("--- Method 3: Particle Swarm Optimization ---\n");
    {
        mfpo_pso_config_t cfg;
        mfpo_pso_config_init(&cfg);
        cfg.swarm_size = 30;
        cfg.max_iter = 100;
        cfg.v_max[0] = 0.1;
        cfg.v_max[1] = 0.5;
        cfg.v_max[2] = 0.01;

        double x0[3] = {0.05, 0.5, 0.001};
        mfpo_optim_result_t result;

        mfpo_pso_optimize(motor_obj, NULL, &bounds, x0, &cfg, &result, NULL);

        mfpo_step_metrics_t metrics;
        mfpo_pid_step_response(&result.best_params, &g_dc_motor, &g_sim, &metrics);

        printf("  PSO Result: Kp=%.4f, Ki=%.4f, Kd=%.4f\n",
               result.best_params.Kp, result.best_params.Ki, result.best_params.Kd);
        printf("  Cost (IAE): %.4f\n", result.best_cost);
        printf("  Rise: %.4fs, Settling: %.4fs, Overshoot: %.1f%%\n",
               metrics.rise_time, metrics.settling_time, metrics.overshoot_pct);
        printf("  Evals: %d\n\n", result.func_evals);
    }

    printf("=== DC Motor PID Optimization Complete ===\n");
    return 0;
}
