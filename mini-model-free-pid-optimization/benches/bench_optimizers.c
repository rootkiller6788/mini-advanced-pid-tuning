/**
 * @file bench_optimizers.c
 * @brief Performance benchmark: compare all 6 algorithms on standard problems
 */
#define _USE_MATH_DEFINES
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "../include/mfpo_types.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_E
#define M_E 2.71828182845904523536
#endif
#include "../include/mfpo_nelder_mead.h"
#include "../include/mfpo_spsa.h"
#include "../include/mfpo_bayesian.h"
#include "../include/mfpo_simulated_annealing.h"
#include "../include/mfpo_pattern_search.h"
#include "../include/mfpo_pso.h"

extern void mfpo_rand_seed(unsigned int seed);

static double sphere_obj(const mfpo_pid_params_t *p, void *userdata)
{
    (void)userdata;
    return p->Kp*p->Kp + p->Ki*p->Ki + p->Kd*p->Kd;
}

static double ackley_obj(const mfpo_pid_params_t *p, void *userdata)
{
    (void)userdata;
    double sum_sq = p->Kp*p->Kp + p->Ki*p->Ki + p->Kd*p->Kd;
    double sum_cos = cos(2.0*M_PI*p->Kp) + cos(2.0*M_PI*p->Ki)
                     + cos(2.0*M_PI*p->Kd);
    return -20.0 * exp(-0.2 * sqrt(sum_sq / 3.0))
           - exp(sum_cos / 3.0) + 20.0 + M_E;
}

typedef struct {
    const char *name;
    int (*optimize)(mfpo_objective_t, void*, const mfpo_param_bounds_t*,
                    const double[3], const void*, mfpo_optim_result_t*,
                    mfpo_history_t*);
    const void *cfg;
} bench_algo_t;

static void run_bench(const char *prob_name, mfpo_objective_t obj,
                      const bench_algo_t *algos, int n_algos)
{
    mfpo_param_bounds_t bounds = {-32, 32, -32, 32, -32, 32};
    double x0[3] = {5.0, 5.0, 5.0};

    printf("\n--- %s ---\n", prob_name);
    printf("%-16s %-10s %-12s %-12s\n", "Algorithm", "Cost", "Evals", "Time(ms)");
    printf("----------------------------------------------------\n");

    for (int i = 0; i < n_algos; i++) {
        mfpo_optim_result_t result;
        memset(&result, 0, sizeof(result));

        clock_t start = clock();
        algos[i].optimize(obj, NULL, &bounds, x0, algos[i].cfg, &result, NULL);
        clock_t end = clock();

        double ms = 1000.0 * (double)(end - start) / (double)CLOCKS_PER_SEC;

        printf("%-16s %-10.4f %-12d %-12.2f\n",
               algos[i].name, result.best_cost, result.func_evals, ms);
    }
}

int main(void)
{
    printf("=== Model-Free PID Optimization — Performance Benchmark ===\n");

    mfpo_rand_seed(12345);

    /* Configure all algorithms */
    mfpo_nm_config_t nm_cfg;
    mfpo_nm_config_init(&nm_cfg);
    nm_cfg.max_iter = 200;

    mfpo_spsa_config_t spsa_cfg;
    mfpo_spsa_config_init(&spsa_cfg);
    spsa_cfg.max_iter = 500;

    mfpo_bo_config_t bo_cfg;
    mfpo_bo_config_init(&bo_cfg);
    bo_cfg.n_init = 5;
    bo_cfg.max_iter = 10;
    bo_cfg.max_eval = 50;

    mfpo_sa_config_t sa_cfg;
    mfpo_sa_config_init(&sa_cfg);
    sa_cfg.max_iter = 2000;
    sa_cfg.T0 = 100.0;
    sa_cfg.T_min = 1e-4;

    mfpo_ps_config_t ps_cfg;
    mfpo_ps_config_init(&ps_cfg);
    ps_cfg.max_iter = 200;

    mfpo_pso_config_t pso_cfg;
    mfpo_pso_config_init(&pso_cfg);
    pso_cfg.swarm_size = 20;
    pso_cfg.max_iter = 50;

    bench_algo_t algos[] = {
        {"Nelder-Mead",    mfpo_nelder_mead_optimize,             &nm_cfg},
        {"SPSA",           mfpo_spsa_optimize,                    &spsa_cfg},
        {"Bayesian Opt",   mfpo_bayesian_optimize,                &bo_cfg},
        {"Sim. Annealing", mfpo_simulated_annealing_optimize,     &sa_cfg},
        {"Pattern Search", mfpo_pattern_search_optimize,          &ps_cfg},
        {"PSO",            mfpo_pso_optimize,                     &pso_cfg},
    };

    int n_algos = sizeof(algos) / sizeof(algos[0]);

    run_bench("Sphere (convex, simple)", sphere_obj, algos, n_algos);
    run_bench("Ackley (non-convex, multimodal)", ackley_obj, algos, n_algos);

    printf("\n=== Benchmark Complete ===\n");
    return 0;
}
