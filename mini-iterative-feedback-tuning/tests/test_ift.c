#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#include <stdlib.h>
#include "../include/ift_core.h"
#include "../include/ift_controller.h"
#include "../include/ift_experiment.h"
#include "../include/ift_gradient.h"
#include "../include/ift_convergence.h"
#include "../include/ift_frequency.h"

static int tests_run = 0, tests_passed = 0, tests_failed = 0;
#define TEST(n) do { tests_run++; printf("  TEST %s ... ", n); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define FAIL(m) do { tests_failed++; printf("FAIL: %s\n", m); return; } while(0)
#define ASSERT_NEAR(a,b,e) if(fabs((a)-(b))>(e)){FAIL("near");}
#define ASSERT_EQ(a,b) if((a)!=(b)){FAIL("eq");}
#define ASSERT_TRUE(c) if(!(c)){FAIL("true");}

/* ---------------------------------------------------------------------------
 * L1: Configuration and State Tests
 * ------------------------------------------------------------------------- */

void test_config_init_default(void) {
    TEST("Config init default");
    ift_config_t config;
    ift_config_init_default(&config);
    ASSERT_EQ(config.variant, IFT_VARIANT_BASIC);
    ASSERT_EQ(config.cost_type, IFT_COST_ISE);
    ASSERT_NEAR(config.gamma, 0.5, 0.01);
    ASSERT_EQ(config.num_samples, 1024);
    ASSERT_TRUE(config.convergence.max_iterations == 200);
    PASS();
}

void test_state_allocate_free(void) {
    TEST("State allocate and free");
    ift_state_t state;
    memset(&state, 0, sizeof(state));
    ift_config_init_default(&state.config);
    state.config.num_samples = 256;
    ASSERT_EQ(ift_state_allocate(&state), 0);
    ASSERT_TRUE(state.normal_output != NULL);
    ASSERT_TRUE(state.normal_input != NULL);
    ift_state_free(&state);
    ASSERT_TRUE(state.normal_output == NULL);
    PASS();
}

void test_state_reset(void) {
    TEST("State reset");
    ift_state_t state;
    memset(&state, 0, sizeof(state));
    ift_config_init_default(&state.config);
    state.config.num_samples = 64;
    state.config.initial_params.num_params = 3;
    state.config.initial_params.values[0] = 1.0;
    state.config.initial_params.values[1] = 10.0;
    state.config.initial_params.values[2] = 0.1;
    ift_state_allocate(&state);
    ift_state_reset(&state);
    ASSERT_NEAR(state.params.values[0], 1.0, 1e-9);
    ASSERT_NEAR(state.params.values[1], 10.0, 1e-9);
    ASSERT_NEAR(state.params.values[2], 0.1, 1e-9);
    ift_state_free(&state);
    PASS();
}

/* ---------------------------------------------------------------------------
 * L2: PID Controller Tests
 * ------------------------------------------------------------------------- */

void test_pid_init_parallel(void) {
    TEST("PID init parallel form");
    ift_pid_controller_t pid;
    int rc = ift_pid_init(&pid, IFT_CTRL_PID_PARALLEL, 2.0, 10.0, 0.5, 0.001, 10.0);
    ASSERT_EQ(rc, 0);
    ASSERT_NEAR(pid.Kp, 2.0, 1e-9);
    ASSERT_NEAR(pid.Ki, 10.0, 1e-9);
    ASSERT_NEAR(pid.Kd, 0.5, 1e-9);
    ASSERT_TRUE(pid.Ts > 0.0);
    PASS();
}

void test_pid_compute_step(void) {
    TEST("PID step response basic");
    ift_pid_controller_t pid;
    ift_pid_init(&pid, IFT_CTRL_PID_PARALLEL, 1.0, 0.0, 0.0, 0.001, 10.0);
    ift_pid_state_t state;
    ift_pid_state_init(&state, -10.0, 10.0);
    /* Proportional only: u = Kp * e */
    double u = ift_pid_compute(&pid, &state, 1.0, 0.0);
    ASSERT_NEAR(u, 1.0, 0.01);
    PASS();
}

void test_pid_compute_integral(void) {
    TEST("PID integral accumulation");
    ift_pid_controller_t pid;
    ift_pid_init(&pid, IFT_CTRL_PID_PARALLEL, 0.0, 2.0, 0.0, 0.001, 10.0);
    ift_pid_state_t state;
    ift_pid_state_init(&state, -10.0, 10.0);
    /* Integral only: step error of 1.0 for 100 samples should build up */
    double total = 0.0;
    int i;
    for (i = 0; i < 100; i++) {
        total = ift_pid_compute(&pid, &state, 1.0, 0.0);
    }
    ASSERT_TRUE(total > 0.01);  /* Should have accumulated */
    PASS();
}

void test_pid_anti_windup(void) {
    TEST("PID anti-windup saturation");
    ift_pid_controller_t pid;
    ift_pid_init(&pid, IFT_CTRL_PID_PARALLEL, 1.0, 5.0, 0.0, 0.001, 10.0);
    ift_pid_state_t state;
    ift_pid_state_init(&state, -1.0, 1.0);  /* Tight saturation */
    /* Large error should saturate */
    double u = 0.0;
    int i;
    for (i = 0; i < 20; i++) {
        u = ift_pid_compute(&pid, &state, 10.0, 0.0);
    }
    ASSERT_TRUE(u <= 1.01);  /* Clamped at upper limit */
    ASSERT_TRUE(u >= -1.01);
    PASS();
}

void test_pid_params_to_from_vector(void) {
    TEST("PID params ↔ vector conversion");
    ift_pid_controller_t pid;
    ift_pid_init(&pid, IFT_CTRL_PID_PARALLEL, 1.5, 20.0, 0.3, 0.001, 10.0);

    ift_param_vector_t rho;
    ift_pid_params_to_vector(&pid, &rho);
    ASSERT_NEAR(rho.values[0], 1.5, 1e-9);
    ASSERT_NEAR(rho.values[1], 20.0, 1e-9);
    ASSERT_NEAR(rho.values[2], 0.3, 1e-9);

    ift_pid_controller_t pid2;
    memset(&pid2, 0, sizeof(pid2));
    pid2.type = IFT_CTRL_PID_PARALLEL;
    pid2.Ts = 0.001;
    pid2.N = 10.0;
    ift_pid_vector_to_params(&pid2, &rho);
    ASSERT_NEAR(pid2.Kp, 1.5, 1e-9);
    ASSERT_NEAR(pid2.Ki, 20.0, 1e-9);
    ASSERT_NEAR(pid2.Kd, 0.3, 1e-9);
    PASS();
}

/* ---------------------------------------------------------------------------
 * L4: Gradient Estimation Tests
 * ------------------------------------------------------------------------- */

void test_gradient_basic(void) {
    TEST("Basic gradient estimation");
    uint32_t N = 100;
    double *y_norm = (double *)calloc(N, sizeof(double));
    double *u_norm = (double *)calloc(N, sizeof(double));
    double *y_grad = (double *)calloc(N, sizeof(double));
    double *u_grad = (double *)calloc(N, sizeof(double));

    /* Simple test: y_norm = 1, u_norm = 0, y_grad = 2, u_grad = 0
     * Then gradient = (1/N) * sum(1*2) = 2.0 */
    uint32_t i;
    for (i = 0; i < N; i++) {
        y_norm[i] = 1.0;
        u_norm[i] = 0.0;
        y_grad[i] = 2.0;
        u_grad[i] = 0.0;
    }

    double *g_out[1] = {y_grad};
    double *g_in[1] = {u_grad};

    ift_gradient_t grad;
    int rc = ift_estimate_gradient_basic(y_norm, u_norm, g_out, g_in,
                                          N, 0.0, &grad, 1);
    ASSERT_EQ(rc, 0);
    ASSERT_NEAR(grad.values[0], 2.0, 0.01);
    ASSERT_NEAR(grad.norm, 2.0, 0.01);

    free(y_norm); free(u_norm); free(y_grad); free(u_grad);
    PASS();
}

void test_gradient_with_lambda(void) {
    TEST("Gradient estimation with lambda");
    uint32_t N = 50;
    double *y_norm = (double *)calloc(N, sizeof(double));
    double *u_norm = (double *)calloc(N, sizeof(double));
    double *y_grad = (double *)calloc(N, sizeof(double));
    double *u_grad = (double *)calloc(N, sizeof(double));

    /* y_norm=1, u_norm=1, y_grad=1, u_grad=1, lambda=1
     * grad = (1*1 + 1*1*1) = 2.0 */
    uint32_t i;
    for (i = 0; i < N; i++) {
        y_norm[i] = 1.0;
        u_norm[i] = 1.0;
        y_grad[i] = 1.0;
        u_grad[i] = 1.0;
    }

    double *g_out[1] = {y_grad};
    double *g_in[1] = {u_grad};

    ift_gradient_t grad;
    ift_estimate_gradient_basic(y_norm, u_norm, g_out, g_in,
                                 N, 1.0, &grad, 1);
    ASSERT_NEAR(grad.values[0], 2.0, 0.01);

    free(y_norm); free(u_norm); free(y_grad); free(u_grad);
    PASS();
}

void test_gradient_norm(void) {
    TEST("Gradient norm computation");
    ift_gradient_t g = {{3.0, 4.0, 0.0}, 0.0, 3};
    double n = ift_gradient_norm(&g);
    ASSERT_NEAR(n, 5.0, 0.01);
    PASS();
}

void test_gradient_angle(void) {
    TEST("Gradient angle (orthogonal)");
    ift_gradient_t g1 = {{1.0, 0.0, 0.0}, 0.0, 2};
    ift_gradient_t g2 = {{0.0, 1.0, 0.0}, 0.0, 2};
    double cos_theta = ift_gradient_angle(&g1, &g2);
    ASSERT_NEAR(cos_theta, 0.0, 0.01);  /* Orthogonal → cos=0 */
    PASS();
}

/* ---------------------------------------------------------------------------
 * L5: Convergence Tests
 * ------------------------------------------------------------------------- */

void test_stepsize_constant(void) {
    TEST("Constant step-size");
    double gamma = ift_stepsize_constant(0.5, 42);
    ASSERT_NEAR(gamma, 0.5, 1e-9);
    PASS();
}

void test_stepsize_robbins_monro(void) {
    TEST("Robbins-Monro decreasing step-size");
    double g1 = ift_stepsize_robbins_monro(1, 1.0, 50.0, 0.6);
    double g2 = ift_stepsize_robbins_monro(10, 1.0, 50.0, 0.6);
    ASSERT_TRUE(g2 < g1);  /* Step-size decreases with iteration */
    PASS();
}

void test_stepsize_bb(void) {
    TEST("Barzilai-Borwein step-size");
    ift_param_vector_t rho_k = {{2.0, 3.0, 0.0}, 2};
    ift_param_vector_t rho_k1 = {{1.0, 2.0, 0.0}, 2};
    ift_gradient_t grad_k = {{0.5, 0.5, 0.0}, 0.0, 2};
    ift_gradient_t grad_k1 = {{1.0, 1.0, 0.0}, 0.0, 2};
    double gamma = ift_stepsize_barzilai_borwein(&rho_k, &rho_k1, &grad_k, &grad_k1);
    ASSERT_TRUE(gamma > 0.0);
    PASS();
}

void test_convergence_check_gradient(void) {
    TEST("Convergence — gradient criterion");
    ift_convergence_t conv;
    ift_convergence_init(&conv, 0.01, 1e-8, 1e-10, 200, 20);

    ift_gradient_t grad = {{0.001, 0.001, 0.0}, 0.0, 2};
    ift_param_vector_t p = {{1.0, 2.0, 0.0}, 2};
    ift_param_vector_t p_prev = {{1.0, 2.0, 0.0}, 2};

    int result = ift_check_convergence(&conv, &grad, &p, &p_prev, 1.0, 1.0);
    ASSERT_EQ(result, 1);  /* Should converge (gradient small) */
    ASSERT_EQ(conv.reason, IFT_CONVERGE_GRADIENT);
    PASS();
}

void test_convergence_check_not_converged(void) {
    TEST("Convergence — not converged");
    ift_convergence_t conv;
    ift_convergence_init(&conv, 1e-10, 1e-12, 1e-15, 200, 20);

    ift_gradient_t grad = {{10.0, 5.0, 0.0}, 0.0, 2};
    ift_param_vector_t p = {{5.0, 20.0, 0.0}, 2};
    ift_param_vector_t p_prev = {{1.0, 2.0, 0.0}, 2};

    int result = ift_check_convergence(&conv, &grad, &p, &p_prev, 100.0, 200.0);
    ASSERT_EQ(result, 0);  /* Should NOT converge */
    PASS();
}

/* ---------------------------------------------------------------------------
 * L2: Cost Function Tests
 * ------------------------------------------------------------------------- */

void test_cost_ise_zero(void) {
    TEST("ISE cost — zero signals");
    double y[10] = {0};
    double u[10] = {0};
    double cost = ift_compute_cost_ise(y, u, 10, 0.0, NULL, NULL);
    ASSERT_NEAR(cost, 0.0, 1e-12);
    PASS();
}

void test_cost_ise_constant(void) {
    TEST("ISE cost — constant signals");
    double y[4] = {2.0, 2.0, 2.0, 2.0};
    double u[4] = {1.0, 1.0, 1.0, 1.0};
    /* J = 0.5*(4/4 + lambda*1/4) = 0.5*(4 + lambda) */
    double op, ip;
    double cost = ift_compute_cost_ise(y, u, 4, 0.0, &op, &ip);
    ASSERT_NEAR(cost, 2.0, 0.01);
    ASSERT_NEAR(op, 4.0, 0.01);
    ASSERT_NEAR(ip, 1.0, 0.01);
    PASS();
}

void test_cost_itae_increasing(void) {
    TEST("ITAE cost — increasing penalty");
    double y[5] = {1.0, 1.0, 1.0, 1.0, 1.0};
    double u[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    double cost1 = ift_compute_cost_itae(y, u, 3, 0.0, 0.1, NULL, NULL);
    double cost2 = ift_compute_cost_itae(y, u, 5, 0.0, 0.1, NULL, NULL);
    ASSERT_TRUE(cost2 > cost1);
    PASS();
}

/* ---------------------------------------------------------------------------
 * L5: Parameter Update Tests
 * ------------------------------------------------------------------------- */

void test_param_update_basic(void) {
    TEST("Parameter update — basic");
    ift_param_vector_t params = {{1.0, 2.0, 3.0}, 3};
    double dir[3] = {-0.1, -0.2, -0.3};
    double pmin[3] = {0.0, 0.0, 0.0};
    double pmax[3] = {100.0, 100.0, 100.0};
    ift_update_parameters(&params, dir, 1.0, 3, pmin, pmax);
    ASSERT_NEAR(params.values[0], 0.9, 0.01);
    ASSERT_NEAR(params.values[1], 1.8, 0.01);
    ASSERT_NEAR(params.values[2], 2.7, 0.01);
    PASS();
}

void test_param_update_projection(void) {
    TEST("Parameter update — projection");
    ift_param_vector_t params = {{0.5, 0.5, 0.0}, 2};
    ift_gradient_t grad = {{1.0, 1.0, 0.0}, 0.0, 2};
    double pmin[2] = {0.0, 0.0};
    double pmax[2] = {10.0, 10.0};
    ift_update_parameters_projected_gradient(&params, &grad, 1.0, 2, pmin, pmax);
    /* params -= 1.0*1.0 = -0.5 → projected to 0 */
    ASSERT_NEAR(params.values[0], 0.0, 0.01);
    ASSERT_NEAR(params.values[1], 0.0, 0.01);
    PASS();
}

/* ---------------------------------------------------------------------------
 * L2: Experiment Tests
 * ------------------------------------------------------------------------- */

void test_experiment_allocate(void) {
    TEST("Experiment allocate");
    ift_experiment_t exp;
    ASSERT_EQ(ift_experiment_allocate(&exp, 128), 0);
    ASSERT_TRUE(exp.output != NULL);
    ASSERT_TRUE(exp.input != NULL);
    ASSERT_EQ(exp.n_samples, 128);
    ift_experiment_free(&exp);
    ASSERT_TRUE(exp.output == NULL);
    PASS();
}

void test_reference_prbs(void) {
    TEST("PRBS reference generation");
    double ref[128];
    ift_reference_config_t rc;
    memset(&rc, 0, sizeof(rc));
    rc.type = IFT_REF_PRBS;
    rc.amplitude = 1.0;
    rc.prbs_register_length = 7;
    rc.prbs_clock_div = 1;
    rc.seed = 0xACE1;
    ASSERT_EQ(ift_reference_generate(ref, 128, 0.001, &rc), 0);
    /* Check that the signal is binary (±1) */
    int has_plus = 0, has_minus = 0;
    uint32_t i;
    for (i = 0; i < 128; i++) {
        if (fabs(ref[i] - 1.0) < 0.01) has_plus = 1;
        if (fabs(ref[i] + 1.0) < 0.01) has_minus = 1;
    }
    ASSERT_TRUE(has_plus);
    ASSERT_TRUE(has_minus);
    PASS();
}

void test_reference_multisine(void) {
    TEST("Multi-sine reference generation");
    double ref[256];
    ift_reference_config_t rc;
    memset(&rc, 0, sizeof(rc));
    rc.type = IFT_REF_SINE;
    rc.amplitude = 1.0;
    rc.frequency_hz = 1.0;
    rc.num_harmonics = 3;
    ASSERT_EQ(ift_reference_generate(ref, 256, 0.001, &rc), 0);
    /* Check signal is bounded */
    uint32_t i;
    for (i = 0; i < 256; i++) {
        ASSERT_TRUE(fabs(ref[i]) < 2.0);
    }
    PASS();
}

/* ---------------------------------------------------------------------------
 * L3: Experiment Statistics Test
 * ------------------------------------------------------------------------- */

void test_experiment_statistics(void) {
    TEST("Experiment statistics");
    ift_experiment_t exp;
    ift_experiment_allocate(&exp, 4);
    exp.output[0] = 1.0; exp.output[1] = -1.0;
    exp.output[2] = 1.0;  exp.output[3] = -1.0;
    exp.input[0] = 2.0;  exp.input[1] = -2.0;
    exp.input[2] = 2.0;  exp.input[3] = -2.0;
    ift_compute_experiment_statistics(&exp);
    ASSERT_NEAR(exp.output_mean, 0.0, 0.01);
    ASSERT_NEAR(exp.input_mean, 0.0, 0.01);
    ASSERT_TRUE(exp.output_variance > 0.5);
    ift_experiment_free(&exp);
    PASS();
}

/* ---------------------------------------------------------------------------
 * L5: Hessian Tests
 * ------------------------------------------------------------------------- */

void test_hessian_estimate(void) {
    TEST("Hessian estimation");
    uint32_t N = 10;
    double *g1_out = (double *)calloc(N, sizeof(double));
    double *g2_out = (double *)calloc(N, sizeof(double));
    double *g1_in = (double *)calloc(N, sizeof(double));
    double *g2_in = (double *)calloc(N, sizeof(double));

    uint32_t i;
    for (i = 0; i < N; i++) {
        g1_out[i] = 1.0; g2_out[i] = 2.0;
        g1_in[i] = 0.0;  g2_in[i] = 0.0;
    }

    double *g_out[2] = {g1_out, g2_out};
    double *g_in[2] = {g1_in, g2_in};

    double hessian[4];
    ift_estimate_hessian(g_out, g_in, N, 0.0, 2, hessian);

    /* H[0][0] = (1/N)*sum(1*1) = 1.0 */
    ASSERT_NEAR(hessian[0], 1.0, 0.1);
    /* H[0][1] = (1/N)*sum(1*2) = 2.0 */
    ASSERT_NEAR(hessian[1], 2.0, 0.1);
    /* Symmetry: H[1][0] = H[0][1] */
    ASSERT_NEAR(hessian[2], hessian[1], 0.01);

    free(g1_out); free(g2_out); free(g1_in); free(g2_in);
    PASS();
}

/* ---------------------------------------------------------------------------
 * L8: Frequency Domain Tests
 * ------------------------------------------------------------------------- */

void test_window_hann(void) {
    TEST("Hann window application");
    double data[4] = {1.0, 1.0, 1.0, 1.0};
    ift_window_hann(data, 4);
    /* Hann windows tapers to zero at edges */
    ASSERT_NEAR(data[0], 0.0, 0.01);
    ASSERT_TRUE(data[1] > 0.5);  /* Middle should be larger */
    PASS();
}

/* ---------------------------------------------------------------------------
 * L4: Gradient Variance Test
 * ------------------------------------------------------------------------- */

void test_gradient_variance(void) {
    TEST("Gradient variance estimation");
    uint32_t N = 100;
    double *y_norm = (double *)calloc(N, sizeof(double));
    double *u_norm = (double *)calloc(N, sizeof(double));
    double *y_grad = (double *)calloc(N, sizeof(double));
    double *u_grad = (double *)calloc(N, sizeof(double));

    uint32_t i;
    for (i = 0; i < N; i++) {
        y_norm[i] = 1.0; u_norm[i] = 0.0;
        y_grad[i] = 1.0 + 0.1 * sin(i * 0.1);  /* Small variation */
        u_grad[i] = 0.0;
    }

    double *g_out[1] = {y_grad};
    double *g_in[1] = {u_grad};
    double variance;
    ift_estimate_gradient_variance(y_norm, u_norm, g_out, g_in,
                                    N, 0.0, 1, &variance, 5);
    ASSERT_TRUE(variance >= 0.0);  /* Variance must be non-negative */

    free(y_norm); free(u_norm); free(y_grad); free(u_grad);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Main Test Runner
 * ------------------------------------------------------------------------- */

int main(void) {
    printf("=== IFT (Iterative Feedback Tuning) Test Suite ===\n\n");

    /* L1: Core definitions */
    test_config_init_default();
    test_state_allocate_free();
    test_state_reset();

    /* L2: Core concepts — PID */
    test_pid_init_parallel();
    test_pid_compute_step();
    test_pid_compute_integral();
    test_pid_anti_windup();
    test_pid_params_to_from_vector();

    /* L2: Cost functions */
    test_cost_ise_zero();
    test_cost_ise_constant();
    test_cost_itae_increasing();

    /* L2: Experiments */
    test_experiment_allocate();
    test_reference_prbs();
    test_reference_multisine();
    test_experiment_statistics();

    /* L4: Gradient */
    test_gradient_basic();
    test_gradient_with_lambda();
    test_gradient_norm();
    test_gradient_angle();
    test_gradient_variance();

    /* L5: Hessian */
    test_hessian_estimate();

    /* L5: Convergence */
    test_stepsize_constant();
    test_stepsize_robbins_monro();
    test_stepsize_bb();
    test_convergence_check_gradient();
    test_convergence_check_not_converged();

    /* L5: Parameter updates */
    test_param_update_basic();
    test_param_update_projection();

    /* L8: Frequency */
    test_window_hann();

    printf("\n=== Results: %d run, %d passed, %d failed ===\n",
           tests_run, tests_passed, tests_failed);
    return (tests_failed > 0) ? 1 : 0;
}
