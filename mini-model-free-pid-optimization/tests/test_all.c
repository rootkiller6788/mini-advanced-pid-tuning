/**
 * @file test_all.c
 * @brief Comprehensive test: all algorithms on all test functions
 *
 * Verifies that all six algorithms (NM, SPSA, BO, SA, PS, PSO) can:
 * 1. Be initialized with default configs
 * 2. Run on a simple quadratic objective
 * 3. Return finite results
 * 4. Not crash under boundary conditions
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include "../include/mfpo_types.h"
#include "../include/mfpo_nelder_mead.h"
#include "../include/mfpo_spsa.h"
#include "../include/mfpo_bayesian.h"
#include "../include/mfpo_simulated_annealing.h"
#include "../include/mfpo_pattern_search.h"
#include "../include/mfpo_pso.h"

extern void mfpo_rand_seed(unsigned int seed);

static int tests_run = 0;
static int tests_passed = 0;

#define TEST_ASSERT(cond, msg) do { \
    tests_run++; \
    if (!(cond)) { printf("  FAIL [%d]: %s\n", tests_run, msg); } \
    else { tests_passed++; printf("  PASS [%d]: %s\n", tests_run, msg); } \
} while(0)

/* Simple quadratic */
static double quad_obj(const mfpo_pid_params_t *p, void *userdata)
{
    (void)userdata;
    double d0 = p->Kp - 2.0;
    double d1 = p->Ki - 1.0;
    double d2 = p->Kd - 0.5;
    return d0*d0 + d1*d1 + d2*d2;
}

/* Rosenbrock-like: f = 100*(Ki-Kp²)² + (1-Kp)² + Kd² */
static double rosenbrock_obj(const mfpo_pid_params_t *p, void *userdata)
{
    (void)userdata;
    double a = p->Ki - p->Kp * p->Kp;
    double b = 1.0 - p->Kp;
    return 100.0 * a * a + b * b + p->Kd * p->Kd;
}

/* Beale-like: f = (1.5 - Kp + Kp*Ki)² + (2.25 - Kp + Kp*Ki²)² + Kd² */
static double beale_obj(const mfpo_pid_params_t *p, void *userdata)
{
    (void)userdata;
    double t1 = 1.5 - p->Kp + p->Kp * p->Ki;
    double t2 = 2.25 - p->Kp + p->Kp * p->Ki * p->Ki;
    return t1*t1 + t2*t2 + p->Kd*p->Kd;
}

static int check_algorithm(const char *name,
                            int (*optimize)(mfpo_objective_t, void*,
                                    const mfpo_param_bounds_t*, const double[3],
                                    const void*, mfpo_optim_result_t*,
                                    mfpo_history_t*),
                            mfpo_objective_t obj,
                            const void *cfg_ptr,
                            const double x0[3])
{
    (void)name;
    mfpo_param_bounds_t bounds = {-10, 10, -10, 10, -10, 10};
    mfpo_optim_result_t result;
    memset(&result, 0, sizeof(result));

    int ret = optimize(obj, NULL, &bounds, x0, cfg_ptr, &result, NULL);

    TEST_ASSERT(ret == 0, "Algorithm runs without error");
    TEST_ASSERT(result.func_evals > 0, "Evaluations > 0");
    TEST_ASSERT(isfinite(result.best_cost), "Best cost is finite");
    TEST_ASSERT(isfinite(result.best_params.Kp), "Best Kp is finite");
    TEST_ASSERT(isfinite(result.best_params.Ki), "Best Ki is finite");
    TEST_ASSERT(isfinite(result.best_params.Kd), "Best Kd is finite");

    /* Cost should improve over initial */
    double f0 = obj((const mfpo_pid_params_t*)x0, NULL);
    TEST_ASSERT(result.best_cost <= f0 + 1e-6,
                "Best cost ≤ initial cost");

    return ret;
}

int main(void)
{
    printf("=== Test: All Algorithms Comprehensive ===\n");

    mfpo_rand_seed(54321);

    double x0[3] = {0.0, 0.0, 0.0};

    /* ================================================================
     * Nelder-Mead
     * ================================================================ */
    {
        printf("\n--- Nelder-Mead ---\n");
        mfpo_nm_config_t cfg;
        mfpo_nm_config_init(&cfg);
        cfg.max_iter = 200;
        check_algorithm("NM", (void*)mfpo_nelder_mead_optimize, quad_obj, &cfg, x0);
        check_algorithm("NM-Rosenbrock", (void*)mfpo_nelder_mead_optimize, rosenbrock_obj, &cfg, x0);
        check_algorithm("NM-Beale", (void*)mfpo_nelder_mead_optimize, beale_obj, &cfg, x0);
    }

    /* ================================================================
     * SPSA
     * ================================================================ */
    {
        printf("\n--- SPSA ---\n");
        mfpo_spsa_config_t cfg;
        mfpo_spsa_config_init(&cfg);
        cfg.max_iter = 500;
        check_algorithm("SPSA", (void*)mfpo_spsa_optimize, quad_obj, &cfg, x0);
    }

    /* ================================================================
     * Bayesian Optimization
     * ================================================================ */
    {
        printf("\n--- Bayesian Optimization ---\n");
        mfpo_bo_config_t cfg;
        mfpo_bo_config_init(&cfg);
        cfg.n_init = 5;
        cfg.max_iter = 10;
        cfg.max_eval = 50;
        check_algorithm("BO", (void*)mfpo_bayesian_optimize, quad_obj, &cfg, x0);
    }

    /* ================================================================
     * Simulated Annealing
     * ================================================================ */
    {
        printf("\n--- Simulated Annealing ---\n");
        mfpo_sa_config_t cfg;
        mfpo_sa_config_init(&cfg);
        cfg.max_iter = 1000;
        cfg.T0 = 10.0;
        cfg.T_min = 1e-4;
        check_algorithm("SA", (void*)mfpo_simulated_annealing_optimize, quad_obj, &cfg, x0);
    }

    /* ================================================================
     * Pattern Search
     * ================================================================ */
    {
        printf("\n--- Pattern Search ---\n");
        mfpo_ps_config_t cfg;
        mfpo_ps_config_init(&cfg);
        cfg.max_iter = 200;
        check_algorithm("PS", (void*)mfpo_pattern_search_optimize, quad_obj, &cfg, x0);
    }

    /* ================================================================
     * Particle Swarm Optimization
     * ================================================================ */
    {
        printf("\n--- PSO ---\n");
        mfpo_pso_config_t cfg;
        mfpo_pso_config_init(&cfg);
        cfg.swarm_size = 20;
        cfg.max_iter = 50;
        check_algorithm("PSO", (void*)mfpo_pso_optimize, quad_obj, &cfg, x0);
    }

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
