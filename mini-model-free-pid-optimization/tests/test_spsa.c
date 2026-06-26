/**
 * @file test_spsa.c
 * @brief Test SPSA algorithm: gain sequences, gradient approximation, optimization
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include "../include/mfpo_types.h"
#include "../include/mfpo_spsa.h"

extern double mfpo_rand_uniform(void);
extern void   mfpo_rand_seed(unsigned int seed);

static int tests_run = 0;
static int tests_passed = 0;

#define TEST_ASSERT(cond, msg) do { \
    tests_run++; \
    if (!(cond)) { printf("  FAIL [%d]: %s\n", tests_run, msg); } \
    else { tests_passed++; printf("  PASS [%d]: %s\n", tests_run, msg); } \
} while(0)

/* Simple quadratic objective */
static double quad_obj(const mfpo_pid_params_t *p, void *userdata)
{
    (void)userdata;
    double d0 = p->Kp - 2.0;
    double d1 = p->Ki - 1.0;
    double d2 = p->Kd - 0.5;
    return d0*d0 + d1*d1 + d2*d2;
}

static void test_gain_sequences(void)
{
    printf("\n--- Test: SPSA Gain Sequences ---\n");

    /* a_k decreases */
    double a0 = mfpo_spsa_gain_a(0.1, 100.0, 0.602, 0);
    double a1 = mfpo_spsa_gain_a(0.1, 100.0, 0.602, 1);
    double a10 = mfpo_spsa_gain_a(0.1, 100.0, 0.602, 10);
    TEST_ASSERT(a1 < a0, "Gain a_k decreases");
    TEST_ASSERT(a10 < a1, "Gain a_k continues decreasing");

    /* c_k decreases */
    double c1 = mfpo_spsa_gain_c(0.01, 0.101, 1);
    double c10 = mfpo_spsa_gain_c(0.01, 0.101, 10);
    TEST_ASSERT(c10 < c1, "Perturbation c_k decreases");
}

static void test_perturbation(void)
{
    printf("\n--- Test: SPSA Perturbation Generation ---\n");

    mfpo_rand_seed(42);
    double delta[3];

    /* Bernoulli: only ±1 */
    mfpo_spsa_generate_perturbation(delta, MFPO_SPSA_BERNOULLI);
    for (int i = 0; i < 3; i++) {
        TEST_ASSERT(fabs(delta[i] - 1.0) < 1e-10 || fabs(delta[i] + 1.0) < 1e-10,
                    "Bernoulli perturbation is ±1");
    }

    /* Segmented uniform: values in [-1, 1] */
    mfpo_spsa_generate_perturbation(delta, MFPO_SPSA_SEGMENTED_UNIFORM);
    for (int i = 0; i < 3; i++) {
        TEST_ASSERT(delta[i] >= -1.0 && delta[i] <= 1.0,
                    "Segmented uniform in [-1,1]");
    }
}

static void test_gradient_approximation(void)
{
    printf("\n--- Test: SPSA Gradient Approximation ---\n");

    /* At minimum (2, 1, 0.5), gradient should be near 0 */
    double x_opt[3] = {2.0, 1.0, 0.5};
    double delta[3] = {1.0, -1.0, 1.0};
    double grad[3];

    mfpo_spsa_gradient_approx(quad_obj, NULL, x_opt, delta, 0.01, grad);

    /* Gradient at optimum is zero — SPSA estimate should be small */
    double gnorm = mfpo_spsa_gradient_norm(grad);
    TEST_ASSERT(gnorm < 0.1, "Gradient near zero at optimum for quadratic");
}

static void test_bounds_projection(void)
{
    printf("\n--- Test: SPSA Bounds Projection ---\n");

    mfpo_param_bounds_t bounds = {0.0, 1.0, 0.0, 2.0, 0.0, 0.5};
    double x[3] = {1.5, -0.5, 0.3};

    mfpo_spsa_project_bounds(x, &bounds);

    TEST_ASSERT(fabs(x[0] - 1.0) < 1e-10, "Kp clamped to max");
    TEST_ASSERT(fabs(x[1] - 0.0) < 1e-10, "Ki clamped to min");
    TEST_ASSERT(fabs(x[2] - 0.3) < 1e-10, "Kd unchanged");
}

static void test_spsa_optimize(void)
{
    printf("\n--- Test: SPSA Optimization ---\n");

    mfpo_spsa_config_t cfg;
    mfpo_spsa_config_init(&cfg);
    cfg.max_iter = 1000;
    cfg.a = 0.5;
    cfg.c = 0.1;

    mfpo_param_bounds_t bounds = {-5, 5, -5, 5, -5, 5};
    double x0[3] = {0.0, 0.0, 0.0};
    mfpo_optim_result_t result;

    int ret = mfpo_spsa_optimize(quad_obj, NULL, &bounds, x0, &cfg, &result, NULL);

    TEST_ASSERT(ret == 0, "SPSA optimization succeeded");
    TEST_ASSERT(result.func_evals > 0, "Function evaluations performed");
    TEST_ASSERT(isfinite(result.best_cost), "Best cost is finite");

    /* With enough iterations, should get close */
    TEST_ASSERT(fabs(result.best_params.Kp - 2.0) < 1.0,
                "SPSA: Kp reasonably close to optimum");
    TEST_ASSERT(fabs(result.best_params.Ki - 1.0) < 1.0,
                "SPSA: Ki reasonably close to optimum");
}

static void test_config_init(void)
{
    printf("\n--- Test: SPSA Configuration Init ---\n");

    mfpo_spsa_config_t cfg;
    mfpo_spsa_config_init(&cfg);

    TEST_ASSERT(fabs(cfg.alpha - 0.602) < 1e-6, "Default alpha = 0.602");
    TEST_ASSERT(fabs(cfg.gamma - 0.101) < 1e-6, "Default gamma = 0.101");
    TEST_ASSERT(cfg.max_iter == 1000, "Default max_iter = 1000");
}

int main(void)
{
    printf("=== Test: mfpo_spsa ===\n");

    test_gain_sequences();
    test_perturbation();
    test_gradient_approximation();
    test_bounds_projection();
    test_spsa_optimize();
    test_config_init();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
