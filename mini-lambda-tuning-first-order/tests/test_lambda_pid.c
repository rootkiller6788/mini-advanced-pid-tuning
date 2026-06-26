/**
 * @file test_lambda_pid.c
 * @brief Tests for PID controller implementation
 */
#include "lambda_pid.h"
#include "lambda_analysis.h"
#include "lambda_discrete.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>

#define TEST_EPSILON 1e-6

static int test_count = 0;
static int pass_count = 0;

#define TEST(name) do { test_count++; printf("  TEST %s... ", name); } while(0)
#define PASS() do { pass_count++; printf("PASS\n"); } while(0)

static void test_pid_init(void)
{
    TEST("pid_init basic");
    pid_state_t pid;
    int ok = lambda_pid_init(&pid, 1.0, 10.0, 0.0, 0.1, 50.0, 50.0, 50.0);
    assert(ok == 0);
    assert(pid.initialized == 1);
    PASS();
}

static void test_pid_compute_isa_steady(void)
{
    TEST("pid_compute_isa at steady state");
    pid_state_t pid;
    lambda_pid_init(&pid, 1.0, 10.0, 0.0, 0.1, 50.0, 50.0, 50.0);
    double u = lambda_pid_compute_isa(&pid, 50.0, 50.0, 0.0);
    /* At steady state, output should stay near initial value */
    assert(fabs(u - 50.0) < 1.0);
    PASS();
}

static void test_pid_compute_isa_step(void)
{
    TEST("pid_compute_isa setpoint step response");
    pid_state_t pid;
    lambda_pid_init(&pid, 1.0, 10.0, 0.0, 0.1, 50.0, 50.0, 50.0);
    /* Step change in setpoint: error = +10 */
    double u = lambda_pid_compute_isa(&pid, 60.0, 50.0, 0.0);
    /* P action = 1.0 * (60-50) = 10, so output should change */
    assert(u > 50.0);
    PASS();
}

static void test_pid_setpoint_weight(void)
{
    TEST("pid_setpoint_weight reduces overshoot");
    pid_state_t pid1, pid2;
    lambda_pid_init(&pid1, 2.0, 10.0, 0.0, 0.1, 50.0, 50.0, 50.0);
    lambda_pid_init(&pid2, 2.0, 10.0, 0.0, 0.1, 50.0, 50.0, 50.0);
    lambda_pid_set_setpoint_weights(&pid2, 0.5, 0.0);
    /* With b=1.0 (default), P = Kc*(SP-PV) = 2*10 = 20 */
    /* With b=0.5, P = Kc*(0.5*SP-PV) = 2*(30-50) = -40 */
    double u1 = lambda_pid_compute_isa(&pid1, 60.0, 50.0, 0.0);
    double u2 = lambda_pid_compute_isa(&pid2, 60.0, 50.0, 0.0);
    /* u2 should be smaller since b<1 reduces proportional kick */
    assert(u2 < u1);
    PASS();
}

static void test_pid_anti_windup(void)
{
    TEST("pid_anti_windup prevents windup");
    pid_state_t pid;
    lambda_pid_init(&pid, 1.0, 10.0, 0.0, 0.1, 50.0, 50.0, 50.0);
    lambda_pid_set_limits(&pid, 0.0, 100.0, 0.0);
    lambda_pid_set_anti_windup(&pid, AW_BACK_CALCULATION, 5.0);
    /* Drive controller into saturation */
    for (int i = 0; i < 100; i++) {
        lambda_pid_compute_isa(&pid, 200.0, 50.0, 0.0);
    }
    double u = pid.u_sat;
    assert(u <= 100.0 + 0.1);  /* Should be limited */
    /* Integral should not wind up excessively */
    double I = lambda_pid_get_integral(&pid);
    assert(I < 500.0);  /* Bounded integral */
    PASS();
}

static void test_pid_parallel_form(void)
{
    TEST("pid_compute_parallel basic");
    pid_state_t pid;
    lambda_pid_init(&pid, 2.0, 10.0, 0.0, 0.1, 50.0, 50.0, 50.0);
    double u = lambda_pid_compute_parallel(&pid, 60.0, 50.0, 0.0);
    /* Parallel form should give similar output to ISA */
    assert(u > 50.0);
    PASS();
}

static void test_pid_series_form(void)
{
    TEST("pid_compute_series basic");
    pid_state_t pid;
    lambda_pid_init(&pid, 2.0, 10.0, 1.0, 0.1, 50.0, 50.0, 50.0);
    double u = lambda_pid_compute_series(&pid, 60.0, 50.0, 0.0);
    assert(u > 50.0);
    PASS();
}

static void test_discrete_pid_init(void)
{
    TEST("discrete_pid_init position form");
    discrete_pid_t dp;
    int ok = lambda_discrete_pid_init(&dp, 1.0, 10.0, 0.0, 0.1, FORM_POSITION);
    assert(ok == 0);
    assert(dp.Kc == 1.0);
    PASS();
}

static void test_discrete_pid_position(void)
{
    TEST("discrete_pid_position step response");
    discrete_pid_t dp;
    lambda_discrete_pid_init(&dp, 1.0, 10.0, 0.0, 0.1, FORM_POSITION);
    lambda_discrete_pid_config(&dp, 0.0, 100.0, 5.0);
    /* First call: P=10, I=0, D=0, u=10 */
    double u = lambda_discrete_pid_position(&dp, 60.0, 50.0);
    assert(u > 0.0);
    /* After iterations with sustained error, integral accumulates */
    for (int i = 0; i < 50; i++) {
        u = lambda_discrete_pid_position(&dp, 60.0, 50.0);
    }
    /* With a1=0.01, e=10: I grows by 0.1 per step, 50 steps => I=5, P=10, u~15 */
    assert(u > 10.0);
    PASS();
}

static void test_discrete_pid_incremental(void)
{
    TEST("discrete_pid_incremental step response");
    discrete_pid_t dp;
    lambda_discrete_pid_init(&dp, 1.0, 10.0, 0.0, 0.1, FORM_INCREMENTAL);
    lambda_discrete_pid_config(&dp, 0.0, 100.0, 5.0);
    double u = lambda_discrete_pid_incremental(&dp, 60.0, 50.0);
    assert(u > 0.0);
    /* Multiple calls with constant error accumulate output */
    for (int i = 0; i < 20; i++) {
        u = lambda_discrete_pid_incremental(&dp, 60.0, 50.0);
    }
    assert(u > 5.0);
    PASS();
}

static void test_tustin_discretize(void)
{
    TEST("tustin discretize coefficients");
    double a0, a1, a2;
    lambda_tustin_discretize(1.0, 10.0, 1.0, 0.1, &a0, &a1, &a2);
    assert(a0 > 0.0);
    assert(a1 < 0.0);  /* Typically negative for PID */
    assert(a2 > 0.0);
    PASS();
}

static void test_frequency_response(void)
{
    TEST("fopdt frequency response");
    fopdt_model_t m = {2.0, 10.0, 2.0, 0.0, 0.0, 0.0};
    freq_point_t fp;
    lambda_fopdt_freq_response(&m, 0.1, &fp);
    assert(fp.magnitude > 0.0);
    assert(fp.phase_deg < 0.0);  /* FOPDT has phase lag */
    PASS();
}

static void test_stability_margins(void)
{
    TEST("stability margins computation");
    fopdt_model_t m = {2.0, 10.0, 2.0, 0.0, 0.0, 0.0};
    double Kc, Ti;
    lambda_tuning_pi(&m, 4.0, &Kc, &Ti);
    stability_margins_t margins;
    int ok = lambda_stability_margins(&m, Kc, Ti, 100, 0.001, 10.0, &margins);
    assert(ok == 0);
    assert(margins.gain_margin > 1.5);
    assert(margins.phase_margin_deg > 30.0);
    PASS();
}

static void test_sensitivity_response(void)
{
    TEST("sensitivity response computation");
    fopdt_model_t m = {2.0, 10.0, 2.0, 0.0, 0.0, 0.0};
    double Kc, Ti;
    lambda_tuning_pi(&m, 4.0, &Kc, &Ti);
    freq_point_t S_fp;
    lambda_sensitivity_response(&m, Kc, Ti, 0.5, &S_fp);
    assert(S_fp.magnitude > 0.0);
    PASS();
}

static void test_sim_result_allocate_free(void)
{
    TEST("sim_result allocate/free");
    sim_result_t *sr = lambda_sim_result_allocate(100);
    assert(sr != NULL);
    assert(sr->n_steps == 100);
    lambda_sim_result_free(sr);
    PASS();
}

int main(void)
{
    printf("=== Lambda PID Controller Tests ===\n\n");
    test_pid_init();
    test_pid_compute_isa_steady();
    test_pid_compute_isa_step();
    test_pid_setpoint_weight();
    test_pid_anti_windup();
    test_pid_parallel_form();
    test_pid_series_form();
    test_discrete_pid_init();
    test_discrete_pid_position();
    test_discrete_pid_incremental();
    test_tustin_discretize();
    test_frequency_response();
    test_stability_margins();
    test_sensitivity_response();
    test_sim_result_allocate_free();
    printf("\n=== All tests completed (%d/%d passed) ===\n", pass_count, test_count);
    return (pass_count == test_count) ? 0 : 1;
}
