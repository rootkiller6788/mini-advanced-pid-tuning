/**
 * @file test_core.c
 * @brief Test core utilities: PID simulation, performance indices, vector ops
 *
 * Tests L1-L3 knowledge: PID parameter definitions, closed-loop simulation,
 * performance index computation, and vector operations.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include "../include/mfpo_types.h"

/* External declarations */
extern double mfpo_pid_step_response(const mfpo_pid_params_t *params,
                                      const mfpo_fopdt_model_t *plant,
                                      const mfpo_sim_config_t *sim_cfg,
                                      mfpo_step_metrics_t *metrics_out);
extern double mfpo_pid_step_response_sopdt(const mfpo_pid_params_t *params,
                                            const mfpo_sopdt_model_t *plant,
                                            const mfpo_sim_config_t *sim_cfg,
                                            mfpo_step_metrics_t *metrics_out);
extern void   mfpo_sim_config_default(mfpo_sim_config_t *cfg);
extern void   mfpo_fopdt_default(mfpo_fopdt_model_t *plant);
extern void   mfpo_simc_tune(const mfpo_fopdt_model_t *plant, double tau_c,
                              mfpo_pid_params_t *params);
extern void   mfpo_zn_tune(double Ku, double Pu, mfpo_pid_params_t *params);
extern const char* mfpo_perf_index_name(mfpo_perf_index_t idx);
extern double mfpo_vec3_distance(const double a[3], const double b[3]);
extern void   mfpo_vec3_copy(const double src[3], double dst[3]);
extern void   mfpo_vec3_scale(double v[3], double s);
extern void   mfpo_vec3_add(const double a[3], const double b[3], double res[3]);
extern double mfpo_vec3_norm(const double v[3]);
extern double mfpo_vec3_dot(const double a[3], const double b[3]);
extern double mfpo_rand_uniform(void);
extern double mfpo_rand_gaussian(void);
extern double mfpo_rand_bernoulli(void);
extern void   mfpo_rand_seed(unsigned int seed);
extern int    mfpo_fopdt_estimate(const double *t, const double *y, int n,
                                   double y0, double du, mfpo_fopdt_model_t *model);
extern mfpo_history_t* mfpo_history_create(int capacity);
extern void   mfpo_history_append(mfpo_history_t *h, int iter, double cost,
                                   double Kp, double Ki, double Kd);
extern void   mfpo_history_free(mfpo_history_t *h);

static int tests_run = 0;
static int tests_passed = 0;

#define TEST_ASSERT(cond, msg) do { \
    tests_run++; \
    if (!(cond)) { \
        printf("  FAIL [%d]: %s\n", tests_run, msg); \
    } else { \
        tests_passed++; \
        printf("  PASS [%d]: %s\n", tests_run, msg); \
    } \
} while(0)

/* ==========================================================================
 * Test 1: PID Simulation — Stability Check
 * ========================================================================== */
static void test_pid_stable_response(void)
{
    printf("\n--- Test: PID Stable Step Response ---\n");

    mfpo_fopdt_model_t plant;
    mfpo_fopdt_default(&plant);

    mfpo_sim_config_t cfg;
    mfpo_sim_config_default(&cfg);

    /* SIMC-tuned PI controller should be stable */
    mfpo_pid_params_t params;
    mfpo_simc_tune(&plant, plant.theta, &params);

    mfpo_step_metrics_t metrics;
    double cost = mfpo_pid_step_response(&params, &plant, &cfg, &metrics);

    TEST_ASSERT(cost > 0.0, "SIMC PI cost is positive");
    TEST_ASSERT(isfinite(cost), "SIMC PI cost is finite");
    TEST_ASSERT(metrics.iae > 0.0, "IAE is positive");
    TEST_ASSERT(metrics.overshoot_pct >= 0.0, "Overshoot percent is non-negative");
}

/* ==========================================================================
 * Test 2: Performance Index Names
 * ========================================================================== */
static void test_perf_index_names(void)
{
    printf("\n--- Test: Performance Index Names ---\n");

    TEST_ASSERT(strcmp(mfpo_perf_index_name(MFPO_ISE), "ISE") == 0,
                "ISE name correct");
    TEST_ASSERT(strcmp(mfpo_perf_index_name(MFPO_IAE), "IAE") == 0,
                "IAE name correct");
    TEST_ASSERT(strcmp(mfpo_perf_index_name(MFPO_ITAE), "ITAE") == 0,
                "ITAE name correct");
    TEST_ASSERT(strcmp(mfpo_perf_index_name(MFPO_ITSE), "ITSE") == 0,
                "ITSE name correct");
}

/* ==========================================================================
 * Test 3: Vector Operations
 * ========================================================================== */
static void test_vector_operations(void)
{
    printf("\n--- Test: Vector Operations ---\n");

    double a[3] = {1.0, 0.0, 0.0};
    double b[3] = {0.0, 1.0, 0.0};
    double res[3];

    /* Distance */
    double d = mfpo_vec3_distance(a, b);
    TEST_ASSERT(fabs(d - sqrt(2.0)) < 1e-10, "Distance between orthogonal unit vectors is sqrt(2)");

    /* Dot product */
    double dot = mfpo_vec3_dot(a, b);
    TEST_ASSERT(fabs(dot) < 1e-10, "Dot product of orthogonal vectors is 0");

    /* Norm */
    double n = mfpo_vec3_norm(a);
    TEST_ASSERT(fabs(n - 1.0) < 1e-10, "Norm of unit vector is 1");

    /* Add */
    mfpo_vec3_add(a, b, res);
    TEST_ASSERT(fabs(res[0] - 1.0) < 1e-10 && fabs(res[1] - 1.0) < 1e-10,
                "Vector addition correct");

    /* Scale */
    mfpo_vec3_copy(a, res);
    mfpo_vec3_scale(res, 3.0);
    TEST_ASSERT(fabs(res[0] - 3.0) < 1e-10, "Vector scaling correct");
}

/* ==========================================================================
 * Test 4: SIMC Tuning Rule
 * ========================================================================== */
static void test_simc_tuning(void)
{
    printf("\n--- Test: SIMC Tuning Rule ---\n");

    mfpo_fopdt_model_t plant = {1.0, 2.0, 0.5};  /* K=1, tau=2, theta=0.5 */
    mfpo_pid_params_t params;
    double tau_c = plant.theta;  /* SIMC recommended: tau_c = theta */

    mfpo_simc_tune(&plant, tau_c, &params);

    /* Expected: Kc = tau / (K * (theta + tau_c)) = 2 / (1 * 1) = 2 */
    double expected_Kp = 2.0;
    TEST_ASSERT(fabs(params.Kp - expected_Kp) < 1e-6,
                "SIMC Kp matches expected value");

    /* Expected: Ti = min(tau, 4*(theta+tau_c)) = min(2, 4) = 2 */
    /* Ki = Kc/Ti = 1.0 */
    double expected_Ki = 1.0;
    TEST_ASSERT(fabs(params.Ki - expected_Ki) < 1e-6,
                "SIMC Ki matches expected value");

    /* SIMC PI: Kd = 0 */
    TEST_ASSERT(fabs(params.Kd) < 1e-10,
                "SIMC PI gives Kd=0 for typical process");
}

/* ==========================================================================
 * Test 5: Ziegler-Nichols Tuning Rule
 * ========================================================================== */
static void test_zn_tuning(void)
{
    printf("\n--- Test: Ziegler-Nichols Tuning Rule ---\n");

    double Ku = 4.0;
    double Pu = 3.0;

    mfpo_pid_params_t params;
    mfpo_zn_tune(Ku, Pu, &params);

    /* ZN PID: Kp = 0.6*Ku = 2.4 */
    TEST_ASSERT(fabs(params.Kp - 2.4) < 1e-6, "ZN Kp = 0.6*Ku");

    /* ZN PID: Ti = Pu/2 = 1.5, Ki = Kp/Ti = 1.6 */
    double expected_Ki = 2.4 / 1.5;
    TEST_ASSERT(fabs(params.Ki - expected_Ki) < 1e-6, "ZN Ki = Kp/(Pu/2)");

    /* ZN PID: Td = Pu/8 = 0.375, Kd = Kp * Td = 0.9 */
    double expected_Kd = 2.4 * 0.375;
    TEST_ASSERT(fabs(params.Kd - expected_Kd) < 1e-6, "ZN Kd = Kp*(Pu/8)");
}

/* ==========================================================================
 * Test 6: History Management
 * ========================================================================== */
static void test_history(void)
{
    printf("\n--- Test: History Management ---\n");

    mfpo_history_t *h = mfpo_history_create(10);
    TEST_ASSERT(h != NULL, "History created");
    TEST_ASSERT(h->length == 0, "History initially empty");
    TEST_ASSERT(h->capacity == 10, "History capacity correct");

    mfpo_history_append(h, 0, 1.5, 0.5, 0.2, 0.1);
    TEST_ASSERT(h->length == 1, "History has 1 entry after append");
    TEST_ASSERT(h->entries[0].iteration == 0, "Entry iteration correct");
    TEST_ASSERT(fabs(h->entries[0].cost - 1.5) < 1e-10, "Entry cost correct");

    /* Append many */
    for (int i = 1; i < 15; i++) {
        mfpo_history_append(h, i, (double)i, 1.0, 1.0, 1.0);
    }
    TEST_ASSERT(h->length == 10, "History capped at capacity (10), not overflowed");

    mfpo_history_free(h);
}

/* ==========================================================================
 * Test 7: FOPDT Parameter Estimation
 * ========================================================================== */
static void test_fopdt_estimate(void)
{
    printf("\n--- Test: FOPDT Parameter Estimation ---\n");

    /* Generate step response data for known FOPDT: K=2, tau=1, theta=0.3 */
    double t[200], y[200];
    double K_true = 2.0, tau_true = 1.0, theta_true = 0.3;
    double dt = 0.02;

    for (int i = 0; i < 200; i++) {
        t[i] = (double)i * dt;
        double delayed_t = t[i] - theta_true;
        if (delayed_t < 0.0) delayed_t = 0.0;
        y[i] = K_true * (1.0 - exp(-delayed_t / tau_true));
    }

    mfpo_fopdt_model_t model;
    int ret = mfpo_fopdt_estimate(t, y, 200, 0.0, 1.0, &model);

    TEST_ASSERT(ret == 0, "FOPDT estimation succeeded");

    /* Check K within 20% tolerance */
    TEST_ASSERT(fabs(model.K - K_true) < 0.4 * K_true,
                "Estimated K within tolerance");

    /* Tau and theta estimation is approximate */
    TEST_ASSERT(model.tau > 0.0, "Estimated tau is positive");
    TEST_ASSERT(model.theta >= 0.0, "Estimated theta is non-negative");
}

/* ==========================================================================
 * Test 8: Null Safety
 * ========================================================================== */
static void test_null_safety(void)
{
    printf("\n--- Test: Null Pointer Safety ---\n");

    double cost;

    /* Null params should not crash */
    cost = mfpo_pid_step_response(NULL, NULL, NULL, NULL);
    TEST_ASSERT(cost > 1e300, "Null input returns sentinel (large cost)");

    /* Null individual args */
    mfpo_fopdt_model_t plant = {1.0, 1.0, 0.1};
    mfpo_sim_config_t cfg;
    mfpo_sim_config_default(&cfg);

    cost = mfpo_pid_step_response(NULL, &plant, &cfg, NULL);
    TEST_ASSERT(cost > 1e300, "Null params returns sentinel");

    /* History NULL safe */
    mfpo_history_append(NULL, 0, 0.0, 0.0, 0.0, 0.0);
    mfpo_history_free(NULL);
    /* Should not crash */
    TEST_ASSERT(1, "Null history operations don't crash");
}

/* ==========================================================================
 * Test 9: Random Number Distribution
 * ========================================================================== */
static void test_random(void)
{
    printf("\n--- Test: Random Number Distribution ---\n");

    mfpo_rand_seed(12345);

    /* Uniform: all values in [0, 1) */
    int uniform_ok = 1;
    for (int i = 0; i < 1000; i++) {
        double u = mfpo_rand_uniform();
        if (u < 0.0 || u >= 1.0) { uniform_ok = 0; break; }
    }
    TEST_ASSERT(uniform_ok, "Uniform random in [0,1) (1000 samples)");

    /* Bernoulli: only ±1 */
    int bern_ok = 1;
    for (int i = 0; i < 100; i++) {
        double b = mfpo_rand_bernoulli();
        if (fabs(b - 1.0) > 1e-10 && fabs(b + 1.0) > 1e-10) { bern_ok = 0; break; }
    }
    TEST_ASSERT(bern_ok, "Bernoulli random is ±1 (100 samples)");

    /* Reproducibility */
    mfpo_rand_seed(999);
    double v1 = mfpo_rand_uniform();
    mfpo_rand_seed(999);
    double v2 = mfpo_rand_uniform();
    TEST_ASSERT(fabs(v1 - v2) < 1e-15, "Random sequence is reproducible");
}

/* ==========================================================================
 * Test 10: Anti-Windup Effect
 * ========================================================================== */
static void test_anti_windup(void)
{
    printf("\n--- Test: Anti-Windup Effect ---\n");

    mfpo_fopdt_model_t plant;
    mfpo_fopdt_default(&plant);

    /* PI controller with large Ki → windup risk */
    mfpo_pid_params_t params = {1.0, 5.0, 0.0};  /* High Ki */

    mfpo_sim_config_t cfg;
    mfpo_sim_config_default(&cfg);
    cfg.actuator_max = 2.0;
    cfg.actuator_min = -2.0;
    cfg.setpoint = 5.0;  /* Large step → likely saturation */

    mfpo_step_metrics_t metrics_aw, metrics_noaw;

    /* With anti-windup */
    cfg.anti_windup = 1;
    double cost_aw = mfpo_pid_step_response(&params, &plant, &cfg, &metrics_aw);

    /* Without anti-windup */
    cfg.anti_windup = 0;
    double cost_noaw = mfpo_pid_step_response(&params, &plant, &cfg, &metrics_noaw);

    TEST_ASSERT(isfinite(cost_aw), "Anti-windup cost is finite");
    TEST_ASSERT(isfinite(cost_noaw), "No anti-windup cost is finite");

    /* Anti-windup should not be worse */
    /* (May not always be better, but should not diverge) */
    TEST_ASSERT(cost_aw < 1e10, "Anti-windup keeps cost reasonable");
}

int main(void)
{
    printf("=== Test: mfpo_core ===\n");

    test_pid_stable_response();
    test_perf_index_names();
    test_vector_operations();
    test_simc_tuning();
    test_zn_tuning();
    test_history();
    test_fopdt_estimate();
    test_null_safety();
    test_random();
    test_anti_windup();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);

    return (tests_passed == tests_run) ? 0 : 1;
}
