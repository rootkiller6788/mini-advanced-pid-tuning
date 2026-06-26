/**
 * @file example_temperature.c
 * @brief L6-L7: Temperature Control PID Optimization (Detroit/NHS benchmark)
 *
 * Temperature control is the most common industrial PID application.
 * Process: heating tank with FOPDT model typical of thermal systems:
 *
 *   G(s) = K * exp(-θs) / (τ s + 1)
 *
 * K=2.0 °C/%, τ=120s, θ=15s — slow thermal process (Detroit furnace benchmark)
 *
 * Uses all 6 optimization algorithms and compares their convergence.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/mfpo_types.h"
#include "../include/mfpo_nelder_mead.h"
#include "../include/mfpo_spsa.h"
#include "../include/mfpo_bayesian.h"
#include "../include/mfpo_simulated_annealing.h"
#include "../include/mfpo_pattern_search.h"
#include "../include/mfpo_pso.h"

extern double mfpo_pid_step_response(const mfpo_pid_params_t *params,
                                      const mfpo_fopdt_model_t *plant,
                                      const mfpo_sim_config_t *sim_cfg,
                                      mfpo_step_metrics_t *metrics_out);
extern void mfpo_sim_config_default(mfpo_sim_config_t *cfg);
extern void mfpo_rand_seed(unsigned int seed);

/* Thermal process: K=2°C/%, τ=120s, θ=15s */
static mfpo_fopdt_model_t g_thermal = {2.0, 120.0, 15.0};
static mfpo_sim_config_t g_sim;

static double temp_obj(const mfpo_pid_params_t *p, void *userdata)
{
    (void)userdata;
    return mfpo_pid_step_response(p, &g_thermal, &g_sim, NULL);
}

static void print_result(const char *algo, const mfpo_optim_result_t *r)
{
    mfpo_step_metrics_t m;
    mfpo_pid_step_response(&r->best_params, &g_thermal, &g_sim, &m);

    printf("  %-12s: Kp=%-8.4f Ki=%-8.4f Kd=%-8.4f | IAE=%-8.2f | "
           "Rise=%-6.1fs Overshoot=%-5.1f%% | Evals=%d Conv=%s\n",
           algo,
           r->best_params.Kp, r->best_params.Ki, r->best_params.Kd,
           r->best_cost,
           m.rise_time, m.overshoot_pct,
           r->func_evals, r->converged ? "Y" : "N");
}

int main(void)
{
    printf("=== Temperature Control — Model-Free PID Optimization ===\n");
    printf("Plant: Thermal FOPDT(K=%.1f, tau=%.0fs, theta=%.0fs)\n\n",
           g_thermal.K, g_thermal.tau, g_thermal.theta);

    mfpo_sim_config_default(&g_sim);
    g_sim.sim_time = 600.0;  /* 10 minutes */
    g_sim.sim_dt = 0.1;
    g_sim.setpoint = 150.0;  /* 150°C setpoint */
    g_sim.setpoint_change_time = 20.0;
    g_sim.actuator_max = 100.0;
    g_sim.actuator_min = 0.0;
    g_sim.perf_index = MFPO_IAE;
    g_sim.load_disturbance = -10.0;  /* -10% cooling disturbance */
    g_sim.load_disturbance_time = 350.0;

    mfpo_param_bounds_t bounds = {0.0, 10.0, 0.0, 1.0, 0.0, 50.0};
    double x0[3] = {2.0, 0.05, 5.0};  /* Reasonable initial guess */

    printf("Bounds: Kp [0,10], Ki [0,1], Kd [0,50]\n");
    printf("Initial: Kp=%.2f, Ki=%.3f, Kd=%.1f\n\n", x0[0], x0[1], x0[2]);

    printf("%-12s  %-8s  %-8s  %-8s  %-8s  %-8s  %-8s  %-6s  %-4s\n",
           "Algorithm", "Kp", "Ki", "Kd", "IAE", "Rise", "Overshoot", "Evals", "Conv");
    printf("%s\n", "--------------------------------------------------------------------------------");

    mfpo_rand_seed(42);

    /* Nelder-Mead */
    {
        mfpo_nm_config_t cfg;
        mfpo_nm_config_init(&cfg);
        cfg.max_iter = 300;
        cfg.simplex_size = 0.5;
        mfpo_optim_result_t r;
        mfpo_nelder_mead_optimize(temp_obj, NULL, &bounds, x0, &cfg, &r, NULL);
        print_result("Nelder-Mead", &r);
    }

    /* Pattern Search */
    {
        mfpo_ps_config_t cfg;
        mfpo_ps_config_init(&cfg);
        cfg.max_iter = 300;
        cfg.step_init[0] = cfg.step_init[1] = cfg.step_init[2] = 0.5;
        mfpo_optim_result_t r;
        mfpo_pattern_search_optimize(temp_obj, NULL, &bounds, x0, &cfg, &r, NULL);
        print_result("Pattern Srch", &r);
    }

    /* Simulated Annealing */
    {
        mfpo_sa_config_t cfg;
        mfpo_sa_config_init(&cfg);
        cfg.T0 = 50.0;
        cfg.T_min = 1e-4;
        cfg.max_iter = 5000;
        mfpo_optim_result_t r;
        mfpo_simulated_annealing_optimize(temp_obj, NULL, &bounds, x0, &cfg, &r, NULL);
        print_result("Sim. Anneal", &r);
    }

    /* SPSA */
    {
        mfpo_spsa_config_t cfg;
        mfpo_spsa_config_init(&cfg);
        cfg.max_iter = 3000;
        cfg.a = 0.1;
        cfg.c = 0.05;
        mfpo_optim_result_t r;
        mfpo_spsa_optimize(temp_obj, NULL, &bounds, x0, &cfg, &r, NULL);
        print_result("SPSA", &r);
    }

    /* PSO */
    {
        mfpo_pso_config_t cfg;
        mfpo_pso_config_init(&cfg);
        cfg.swarm_size = 30;
        cfg.max_iter = 100;
        cfg.v_max[0] = 0.5;
        cfg.v_max[1] = 0.05;
        cfg.v_max[2] = 2.0;
        mfpo_optim_result_t r;
        mfpo_pso_optimize(temp_obj, NULL, &bounds, x0, &cfg, &r, NULL);
        print_result("PSO", &r);
    }

    /* Bayesian Optimization */
    {
        mfpo_bo_config_t cfg;
        mfpo_bo_config_init(&cfg);
        cfg.n_init = 8;
        cfg.max_iter = 20;
        cfg.max_eval = 80;
        mfpo_optim_result_t r;
        mfpo_bayesian_optimize(temp_obj, NULL, &bounds, x0, &cfg, &r, NULL);
        print_result("Bayesian Opt", &r);
    }

    printf("\n=== Temperature Control Optimization Complete ===\n");
    return 0;
}
