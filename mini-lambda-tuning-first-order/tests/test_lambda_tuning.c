/**
 * @file test_lambda_tuning.c
 * @brief Tests for core lambda tuning functions
 */
#include "lambda_tuning.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>

#define TEST_EPSILON 1e-9

static int test_count = 0;
static int pass_count = 0;

#define TEST(name) do { test_count++; printf("  TEST %s... ", name); } while(0)
#define PASS() do { pass_count++; printf("PASS\n"); } while(0)

static void test_fopdt_create(void)
{
    TEST("fopdt_create valid");
    fopdt_model_t *m = lambda_fopdt_create(2.0, 10.0, 1.0);
    assert(m != NULL);
    assert(fabs(m->K - 2.0) < TEST_EPSILON);
    assert(fabs(m->T - 10.0) < TEST_EPSILON);
    assert(fabs(m->L - 1.0) < TEST_EPSILON);
    lambda_fopdt_free(m);
    PASS();
}

static void test_fopdt_create_invalid(void)
{
    TEST("fopdt_create invalid params");
    assert(lambda_fopdt_create(0.0, 10.0, 1.0) == NULL);
    assert(lambda_fopdt_create(2.0, -1.0, 1.0) == NULL);
    PASS();
}

static void test_fopdt_step_response(void)
{
    TEST("fopdt_step_response at t before L");
    fopdt_model_t m = {2.0, 10.0, 5.0, 0.0, 0.0, 0.0};
    double y = lambda_fopdt_step_response(&m, 3.0, 1.0);
    assert(fabs(y - 0.0) < TEST_EPSILON);
    PASS();
}

static void test_fopdt_step_response_after_L(void)
{
    TEST("fopdt_step_response at t after L");
    fopdt_model_t m = {2.0, 10.0, 5.0, 0.0, 0.0, 0.0};
    double y = lambda_fopdt_step_response(&m, 15.0, 1.0);
    double expected = 2.0 * (1.0 - exp(-1.0));
    assert(fabs(y - expected) < 0.001);
    PASS();
}

static void test_lambda_tuning_pi(void)
{
    TEST("lambda_tuning_pi basic");
    fopdt_model_t m = {2.0, 10.0, 2.0, 0.0, 0.0, 0.0};
    double Kc, Ti;
    int ok = lambda_tuning_pi(&m, 4.0, &Kc, &Ti);
    assert(ok == 0);
    /* Kc = T/(K*(lambda+L)) = 10/(2*(4+2)) = 10/12 = 0.8333 */
    assert(fabs(Kc - 10.0/12.0) < TEST_EPSILON);
    assert(fabs(Ti - 10.0) < TEST_EPSILON);
    PASS();
}

static void test_lambda_tuning_pi_invalid(void)
{
    TEST("lambda_tuning_pi invalid params");
    fopdt_model_t m = {2.0, 10.0, 2.0, 0.0, 0.0, 0.0};
    double Kc, Ti;
    assert(lambda_tuning_pi(&m, 0.0, &Kc, &Ti) != 0);
    assert(lambda_tuning_pi(&m, -1.0, &Kc, &Ti) != 0);
    fopdt_model_t bad = {0.0, 10.0, 2.0, 0.0, 0.0, 0.0};
    assert(lambda_tuning_pi(&bad, 4.0, &Kc, &Ti) != 0);
    PASS();
}

static void test_lambda_tuning_pid(void)
{
    TEST("lambda_tuning_pid basic");
    fopdt_model_t m = {2.0, 10.0, 4.0, 0.0, 0.0, 0.0};
    double Kc, Ti, Td;
    int ok = lambda_tuning_pid(&m, 8.0, &Kc, &Ti, &Td);
    assert(ok == 0);
    /* T_eff = 12, lambda_eff = 10, Kc = 12/(2*10) = 0.6 */
    assert(fabs(Kc - 0.6) < TEST_EPSILON);
    assert(fabs(Ti - 12.0) < TEST_EPSILON);
    assert(fabs(Td - 40.0/24.0) < TEST_EPSILON);
    PASS();
}

static void test_lambda_tuning_full(void)
{
    TEST("lambda_tuning_full workflow");
    fopdt_model_t m = {2.0, 10.0, 2.0, 0.0, 0.0, 0.0};
    lambda_design_t design = {4.0, 2.0, 0, 0.1, 1.0, 0.0};
    lambda_tuning_result_t result;
    int ok = lambda_tuning_full(&m, &design, &result);
    assert(ok == 0);
    assert(result.pid.Kc_isa > 0.0);
    assert(result.pid.Ti_isa > 0.0);
    assert(result.lambda_over_L == 2.0);
    assert(result.Ms > 1.0);
    PASS();
}

static void test_pid_conversion_isa_to_parallel(void)
{
    TEST("PID conversion ISA to parallel");
    pid_params_t isa = {2.0, 10.0, 1.0, 8.0, 0, 0, 0, 0, 0, 0};
    double Kp, Ki, Kd;
    lambda_convert_isa_to_parallel(&isa, &Kp, &Ki, &Kd);
    assert(fabs(Kp - 2.0) < TEST_EPSILON);
    assert(fabs(Ki - 0.2) < TEST_EPSILON);
    assert(fabs(Kd - 2.0) < TEST_EPSILON);
    PASS();
}

static void test_pid_conversion_parallel_to_isa(void)
{
    TEST("PID conversion parallel to ISA");
    double Kc, Ti, Td;
    lambda_convert_parallel_to_isa(2.0, 0.2, 2.0, &Kc, &Ti, &Td);
    assert(fabs(Kc - 2.0) < TEST_EPSILON);
    assert(fabs(Ti - 10.0) < TEST_EPSILON);
    assert(fabs(Td - 1.0) < TEST_EPSILON);
    PASS();
}

static void test_pid_conversion_isa_to_series(void)
{
    TEST("PID conversion ISA to series");
    pid_params_t isa = {2.0, 10.0, 1.0, 8.0, 0, 0, 0, 0, 0, 0};
    pid_params_t series;
    int ok = lambda_convert_isa_to_series(&isa, &series);
    assert(ok == 0);
    assert(series.Kc_series > 0.0);
    assert(series.Ti_series > 0.0);
    PASS();
}

static void test_verify_robustness(void)
{
    TEST("verify robustness");
    lambda_tuning_result_t r;
    r.lambda_over_L = 2.0;
    assert(lambda_verify_robustness(&r) == 1);
    r.lambda_over_L = 1.2;
    assert(lambda_verify_robustness(&r) == 0);
    r.lambda_over_L = 0.5;
    assert(lambda_verify_robustness(&r) == -1);
    PASS();
}

static void test_skogestad_simc(void)
{
    TEST("Skogestad SIMC PI");
    fopdt_model_t m = {2.0, 20.0, 2.0, 0.0, 0.0, 0.0};
    double Kc, Ti;
    int ok = lambda_skogestad_simc_pi(&m, 4.0, &Kc, &Ti);
    assert(ok == 0);
    assert(fabs(Kc - 10.0/6.0) < TEST_EPSILON);
    assert(fabs(Ti - 20.0) < TEST_EPSILON);
    PASS();
}

static void test_chr_tuning(void)
{
    TEST("CHR tuning setpoint 0%");
    fopdt_model_t m = {2.0, 10.0, 2.0, 0.0, 0.0, 0.0};
    double Kc, Ti, Td;
    int ok = lambda_chr_tuning(&m, 0, 0, &Kc, &Ti, &Td);
    assert(ok == 0);
    assert(fabs(Kc - 0.875) < TEST_EPSILON);
    assert(fabs(Ti - 12.0) < TEST_EPSILON);
    PASS();
}

static void test_Ms_from_lambda(void)
{
    TEST("lambda from Ms target");
    fopdt_model_t m = {2.0, 10.0, 2.0, 0.0, 0.0, 0.0};
    double Kc, Ti;
    double lambda = lambda_from_Ms_target(&m, 1.5, &Kc, &Ti);
    assert(lambda > 0.0);
    assert(Kc > 0.0);
    double Ms = lambda_estimate_Ms(&m, Kc, Ti);
    assert(fabs(Ms - 1.5) < 0.3);
    PASS();
}

static void test_closed_loop_dynamics(void)
{
    TEST("closed-loop dynamics");
    fopdt_model_t m = {2.0, 10.0, 2.0, 0.0, 0.0, 0.0};
    double Kc, Ti;
    lambda_tuning_pi(&m, 4.0, &Kc, &Ti);
    double zeta, wn;
    lambda_closed_loop_dynamics(&m, Kc, Ti, &zeta, &wn);
    assert(wn > 0.0);
    assert(zeta > 0.0);
    PASS();
}

static void test_recommend_lambda(void)
{
    TEST("recommend lambda from L");
    assert(fabs(lambda_recommend_from_L(5.0, 2) - 10.0) < TEST_EPSILON);
    assert(fabs(lambda_recommend_from_L(5.0, 1) - 5.0) < TEST_EPSILON);
    assert(fabs(lambda_recommend_from_L(5.0, 3) - 15.0) < TEST_EPSILON);
    assert(lambda_recommend_from_L(-1.0, 1) < 0.0);
    PASS();
}

static void test_generate_step_curve(void)
{
    TEST("generate step curve");
    fopdt_model_t m = {2.0, 10.0, 2.0, 0.0, 0.0, 0.0};
    int n = 100;
    step_response_t *sr = lambda_step_allocate(n);
    assert(sr != NULL);
    /* Use dt=1.0 so t_max=100s = 10*T -> steady state is reached */
    int ok = lambda_generate_step_curve(&m, 1.0, 1.0, n, sr);
    assert(ok == 0);
    assert(fabs(sr->output[0] - 0.0) < TEST_EPSILON);
    /* y(t=99) = 2*(1-exp(-(99-2)/10)) = 2*(1-exp(-9.7)) ~ 2.0 */
    assert(fabs(sr->output[n-1] - 2.0) < 0.01);
    lambda_step_free(sr);
    PASS();
}

int main(void)
{
    printf("=== Lambda Tuning Core Tests ===\n\n");
    test_fopdt_create();
    test_fopdt_create_invalid();
    test_fopdt_step_response();
    test_fopdt_step_response_after_L();
    test_lambda_tuning_pi();
    test_lambda_tuning_pi_invalid();
    test_lambda_tuning_pid();
    test_lambda_tuning_full();
    test_pid_conversion_isa_to_parallel();
    test_pid_conversion_parallel_to_isa();
    test_pid_conversion_isa_to_series();
    test_verify_robustness();
    test_skogestad_simc();
    test_chr_tuning();
    test_Ms_from_lambda();
    test_closed_loop_dynamics();
    test_recommend_lambda();
    test_generate_step_curve();
    printf("\n=== All tests completed (%d/%d passed) ===\n", pass_count, test_count);
    return (pass_count == test_count) ? 0 : 1;
}
