/**
 * @file example_flow_control.c
 * @brief L6-L7: Flow Control PID Optimization (ISA standard benchmark)
 *
 * Flow control is characterized by fast dynamics, no dead time,
 * and significant measurement noise. Typical FOPDT:
 *
 *   G(s) = K / (τ s + 1)   with K=0.8, τ=2s
 *
 * This example compares model-free PID optimization against the
 * SIMC analytical tuning rule as a performance baseline.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/mfpo_types.h"
#include "../include/mfpo_nelder_mead.h"
#include "../include/mfpo_pattern_search.h"
#include "../include/mfpo_pso.h"

extern double mfpo_pid_step_response(const mfpo_pid_params_t *params,
                                      const mfpo_fopdt_model_t *plant,
                                      const mfpo_sim_config_t *sim_cfg,
                                      mfpo_step_metrics_t *metrics_out);
extern void mfpo_sim_config_default(mfpo_sim_config_t *cfg);
extern void mfpo_simc_tune(const mfpo_fopdt_model_t *plant, double tau_c,
                            mfpo_pid_params_t *params);
extern void mfpo_rand_seed(unsigned int seed);

/* Flow process: fast, integrating-like, negligible dead time */
static mfpo_fopdt_model_t g_flow = {0.8, 2.0, 0.1};
static mfpo_sim_config_t g_sim;

static double flow_obj(const mfpo_pid_params_t *p, void *userdata)
{
    (void)userdata;
    return mfpo_pid_step_response(p, &g_flow, &g_sim, NULL);
}

int main(void)
{
    printf("=== Flow Control — Model-Free vs. Model-Based PID Tuning ===\n");
    printf("Plant: Flow FOPDT(K=%.1f, tau=%.1fs, theta=%.2fs)\n\n",
           g_flow.K, g_flow.tau, g_flow.theta);

    mfpo_sim_config_default(&g_sim);
    g_sim.sim_time = 30.0;
    g_sim.sim_dt = 0.01;
    g_sim.setpoint = 100.0;  /* 100 L/min */
    g_sim.setpoint_change_time = 1.0;
    g_sim.actuator_max = 100.0;
    g_sim.actuator_min = 0.0;
    g_sim.perf_index = MFPO_ITAE;  /* Penalize late errors in flow */
    g_sim.load_disturbance = 20.0;
    g_sim.load_disturbance_time = 18.0;

    printf("Performance Index: ITAE (penalizes late settling)\n\n");

    /* ================================================================
     * Baseline: SIMC Analytical Tuning
     * ================================================================ */
    printf("--- Baseline: SIMC Analytical PI Tuning ---\n");
    mfpo_pid_params_t simc_params;
    mfpo_simc_tune(&g_flow, g_flow.theta, &simc_params);

    {
        mfpo_step_metrics_t m;
        double cost = mfpo_pid_step_response(&simc_params, &g_flow, &g_sim, &m);
        printf("  SIMC PI: Kp=%.4f, Ki=%.4f, Kd=%.4f\n",
               simc_params.Kp, simc_params.Ki, simc_params.Kd);
        printf("  ITAE: %.4f | Rise: %.3fs | Overshoot: %.1f%% | Settling: %.3fs\n\n",
               cost, m.rise_time, m.overshoot_pct, m.settling_time);
    }

    /* ================================================================
     * Model-Free Optimization: Nelder-Mead
     * ================================================================ */
    printf("--- Nelder-Mead Model-Free Optimization ---\n");

    mfpo_param_bounds_t bounds = {0.0, 20.0, 0.0, 20.0, 0.0, 5.0};
    double x0[3] = {simc_params.Kp, simc_params.Ki, 0.1};

    {
        mfpo_nm_config_t cfg;
        mfpo_nm_config_init(&cfg);
        cfg.max_iter = 200;
        cfg.simplex_size = 0.2;
        mfpo_optim_result_t r;
        mfpo_nelder_mead_optimize(flow_obj, NULL, &bounds, x0, &cfg, &r, NULL);

        mfpo_step_metrics_t m;
        double cost = mfpo_pid_step_response(&r.best_params, &g_flow, &g_sim, &m);

        printf("  NM PID: Kp=%.4f, Ki=%.4f, Kd=%.4f\n",
               r.best_params.Kp, r.best_params.Ki, r.best_params.Kd);
        printf("  ITAE: %.4f | Rise: %.3fs | Overshoot: %.1f%% | Settling: %.3fs\n",
               cost, m.rise_time, m.overshoot_pct, m.settling_time);
        printf("  Improvement over SIMC: %.1f%%\n",
               (1.0 - cost / mfpo_pid_step_response(&simc_params, &g_flow, &g_sim, NULL)) * 100.0);
        printf("  Evals: %d\n\n", r.func_evals);
    }

    /* ================================================================
     * Model-Free Optimization: Pattern Search
     * ================================================================ */
    printf("--- Pattern Search Optimization ---\n");

    {
        mfpo_ps_config_t cfg;
        mfpo_ps_config_init(&cfg);
        cfg.max_iter = 200;
        cfg.step_init[0] = 0.5;
        cfg.step_init[1] = 0.5;
        cfg.step_init[2] = 0.1;
        mfpo_optim_result_t r;
        mfpo_pattern_search_optimize(flow_obj, NULL, &bounds, x0, &cfg, &r, NULL);

        mfpo_step_metrics_t m;
        double cost = mfpo_pid_step_response(&r.best_params, &g_flow, &g_sim, &m);

        printf("  PS PID: Kp=%.4f, Ki=%.4f, Kd=%.4f\n",
               r.best_params.Kp, r.best_params.Ki, r.best_params.Kd);
        printf("  ITAE: %.4f | Rise: %.3fs | Overshoot: %.1f%% | Settling: %.3fs\n",
               cost, m.rise_time, m.overshoot_pct, m.settling_time);
        printf("  Improvement over SIMC: %.1f%%\n",
               (1.0 - cost / mfpo_pid_step_response(&simc_params, &g_flow, &g_sim, NULL)) * 100.0);
        printf("  Evals: %d\n\n", r.func_evals);
    }

    /* ================================================================
     * Model-Free Optimization: PSO
     * ================================================================ */
    printf("--- Particle Swarm Optimization ---\n");

    {
        mfpo_pso_config_t cfg;
        mfpo_pso_config_init(&cfg);
        cfg.swarm_size = 25;
        cfg.max_iter = 80;
        cfg.v_max[0] = 0.5;
        cfg.v_max[1] = 0.5;
        cfg.v_max[2] = 0.1;
        mfpo_optim_result_t r;
        mfpo_pso_optimize(flow_obj, NULL, &bounds, x0, &cfg, &r, NULL);

        mfpo_step_metrics_t m;
        double cost = mfpo_pid_step_response(&r.best_params, &g_flow, &g_sim, &m);

        printf("  PSO PID: Kp=%.4f, Ki=%.4f, Kd=%.4f\n",
               r.best_params.Kp, r.best_params.Ki, r.best_params.Kd);
        printf("  ITAE: %.4f | Rise: %.3fs | Overshoot: %.1f%% | Settling: %.3fs\n",
               cost, m.rise_time, m.overshoot_pct, m.settling_time);
        printf("  Improvement over SIMC: %.1f%%\n",
               (1.0 - cost / mfpo_pid_step_response(&simc_params, &g_flow, &g_sim, NULL)) * 100.0);
        printf("  Evals: %d\n\n", r.func_evals);
    }

    printf("=== Flow Control Optimization Complete ===\n");
    return 0;
}
