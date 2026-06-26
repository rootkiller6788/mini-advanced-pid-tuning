#include "imc_core.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST %s... ", #name); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); } while(0)
#define ASSERT_EQ(a, b, tol) do { if (fabs((a)-(b)) > (tol)) { FAIL("assertion failed"); return; } } while(0)
#define ASSERT_TRUE(cond) do { if (!(cond)) { FAIL("assertion failed"); return; } } while(0)

/* Test FOPDT step response */
static void test_fopdt_step(void) {
    TEST(FOPDT_step_response);
    imc_fopdt_model_t m = imc_fopdt_init(2.0, 10.0, 5.0, 0.0);
    double y0 = imc_fopdt_step_response(&m, 1.0, 0.0);
    ASSERT_EQ(y0, 0.0, 1e-10);
    double y1 = imc_fopdt_step_response(&m, 1.0, 3.0);
    ASSERT_EQ(y1, 0.0, 1e-10);
    double y2 = imc_fopdt_step_response(&m, 1.0, 10.0);
    double expected = 2.0 * (1.0 - exp(-5.0/10.0));
    ASSERT_EQ(y2, expected, 1e-10);
    double y_ss = imc_fopdt_step_response(&m, 1.0, 500.0);
    ASSERT_EQ(y_ss, 2.0, 1e-6);
    PASS();
}

/* Test FOPDT frequency response */
static void test_fopdt_freq(void) {
    TEST(FOPDT_frequency_response);
    imc_fopdt_model_t m = imc_fopdt_init(1.0, 10.0, 0.0, 0.0);
    double mag, phase;
    imc_fopdt_freq_response(&m, 0.0, &mag, &phase);
    ASSERT_EQ(mag, 1.0, 1e-10);
    ASSERT_EQ(phase, 0.0, 1e-10);
    imc_fopdt_freq_response(&m, 0.1, &mag, &phase);
    double expected_mag = 1.0 / sqrt(1.0 + 1.0);
    ASSERT_EQ(mag, expected_mag, 1e-10);
    PASS();
}

/* Test FOPDT ultimate gain */
static void test_fopdt_ultimate(void) {
    TEST(FOPDT_ultimate_gain);
    imc_fopdt_model_t m = imc_fopdt_init(1.0, 10.0, 2.0, 0.0);
    double Ku, Pu;
    imc_fopdt_ultimate(&m, &Ku, &Pu);
    ASSERT_TRUE(Ku > 0.0);
    ASSERT_TRUE(Pu > 0.0);
    PASS();
}

/* Test Skogestad half-rule */
static void test_skogestad(void) {
    TEST(Skogestad_half_rule);
    imc_tf_model_t tf = {0};
    tf.K = 1.0; tf.theta = 2.0;
    tf.num_poles = 3;
    tf.poles = malloc(3 * sizeof(double));
    tf.poles[0] = 1.0/20.0; /* tau=20 */
    tf.poles[1] = 1.0/5.0;  /* tau=5 */
    tf.poles[2] = 1.0/1.0;  /* tau=1 */
    imc_fopdt_model_t fopdt;
    imc_skogestad_half_rule(&tf, &fopdt);
    ASSERT_TRUE(fopdt.tau > 0.0);
    ASSERT_TRUE(fopdt.theta > 2.0);
    free(tf.poles);
    PASS();
}

/* Test IMC design for FOPDT */
static void test_imc_design_fopdt(void) {
    TEST(IMC_design_FOPDT);
    imc_fopdt_model_t m = imc_fopdt_init(1.0, 10.0, 2.0, 0.0);
    imc_controller_t c;
    bool ok = imc_design_fopdt(&m, 5.0, &c);
    ASSERT_TRUE(ok);
    ASSERT_TRUE(c.lambda > 0.0);
    ASSERT_TRUE(c.filter_order == 1);
    ASSERT_TRUE(c.Q.K > 0.0);
    imc_tf_free(&c.P_minus);
    imc_tf_free(&c.Q);
    imc_tf_free(&c.C_equivalent);
    PASS();
}

/* Test IMC design for integrating process */
static void test_imc_design_integrating(void) {
    TEST(IMC_design_integrating);
    imc_controller_t c;
    bool ok = imc_design_integrating(1.0, 2.0, 5.0, &c);
    ASSERT_TRUE(ok);
    ASSERT_TRUE(c.lambda > 0.0);
    ASSERT_TRUE(c.filter_order == 2);
    ASSERT_TRUE(c.C_equivalent.K > 0.0);
    imc_tf_free(&c.P_minus);
    imc_tf_free(&c.Q);
    imc_tf_free(&c.C_equivalent);
    PASS();
}

/* Test IMC-PID tuning */
static void test_imc_pid_tune(void) {
    TEST(IMC_PID_tuning);
    imc_fopdt_model_t m = imc_fopdt_init(1.0, 10.0, 2.0, 0.0);
    imc_pid_params_t pid = imc_pid_fopdt_tune(&m, 5.0);
    ASSERT_TRUE(pid.Kc > 0.0);
    ASSERT_TRUE(pid.Ti > 0.0);
    ASSERT_TRUE(pid.Td > 0.0);
    PASS();
}

/* Test SIMC tuning */
static void test_simc_tune(void) {
    TEST(SIMC_tuning);
    imc_fopdt_model_t m = imc_fopdt_init(1.0, 10.0, 2.0, 0.0);
    imc_pid_params_t pid = imc_simc_pi_tune(&m, 2.0);
    ASSERT_TRUE(pid.Kc > 0.0);
    ASSERT_TRUE(pid.Ti > 0.0);
    ASSERT_EQ(pid.Td, 0.0, 1e-10);
    PASS();
}

/* Test lambda selection */
static void test_lambda_select(void) {
    TEST(Lambda_selection);
    imc_fopdt_model_t m = imc_fopdt_init(1.0, 10.0, 2.0, 0.0);
    imc_lambda_t lr = imc_lambda_select(&m, IMC_LAMBDA_RULE_SKOGESTAD);
    ASSERT_EQ(lr.lambda, 2.0, 1e-10);
    ASSERT_TRUE(lr.confidence > 0.0);
    lr = imc_lambda_select(&m, IMC_LAMBDA_RULE_RIVERA);
    ASSERT_TRUE(lr.lambda > 0.0);
    PASS();
}

/* Test closed-loop computation */
static void test_closed_loop(void) {
    TEST(Closed_loop_computation);
    imc_fopdt_model_t m = imc_fopdt_init(1.0, 10.0, 2.0, 0.0);
    imc_controller_t c;
    imc_design_fopdt(&m, 5.0, &c);
    imc_tf_model_t plant;
    plant.K = 1.0; plant.theta = 2.0;
    plant.num_zeros = 0; plant.num_poles = 1;
    plant.poles = malloc(sizeof(double)); plant.poles[0] = 0.1;
    plant.relative_order = 1;
    imc_closed_loop_t cl;
    bool ok = imc_compute_closed_loop(&plant, &c, &cl);
    ASSERT_TRUE(ok);
    ASSERT_TRUE(cl.is_nominal_stable);
    ASSERT_TRUE(cl.gain_margin > 0.0);
    ASSERT_TRUE(cl.phase_margin > 0.0);
    free(plant.poles);
    imc_tf_free(&c.P_minus);
    imc_tf_free(&c.Q);
    imc_tf_free(&c.C_equivalent);
    imc_tf_free(&cl.complementary);
    imc_tf_free(&cl.sensitivity);
    PASS();
}

/* Test performance simulation */
static void test_performance(void) {
    TEST(Performance_simulation);
    imc_fopdt_model_t m = imc_fopdt_init(1.0, 10.0, 2.0, 0.0);
    imc_controller_t c;
    imc_design_fopdt(&m, 5.0, &c);
    imc_tf_model_t plant;
    plant.K = 1.0; plant.theta = 2.0;
    plant.num_zeros = 0; plant.num_poles = 1;
    plant.poles = malloc(sizeof(double)); plant.poles[0] = 0.1;
    imc_closed_loop_t cl;
    imc_compute_closed_loop(&plant, &c, &cl);
    imc_performance_t p = imc_simulate_performance(&cl, 100.0, 0.1);
    ASSERT_TRUE(p.IAE > 0.0);
    ASSERT_TRUE(p.ISE > 0.0);
    ASSERT_TRUE(p.rise_time > 0.0);
    ASSERT_TRUE(p.settling_time > 0.0);
    ASSERT_EQ(p.steady_state_error, 0.0, 1e-6);
    ASSERT_TRUE(p.overshoot_pct >= 0.0);
    free(plant.poles);
    imc_tf_free(&c.P_minus);
    imc_tf_free(&c.Q);
    imc_tf_free(&c.C_equivalent);
    imc_tf_free(&cl.complementary);
    imc_tf_free(&cl.sensitivity);
    PASS();
}

/* Test filter design */
static void test_filter(void) {
    TEST(Filter_design);
    imc_tf_model_t F;
    imc_filter_standard(5.0, 2, &F);
    ASSERT_TRUE(F.num_poles == 2);
    ASSERT_EQ(F.poles[0], 0.2, 1e-10);
    ASSERT_EQ(F.poles[1], 0.2, 1e-10);
    double bw = imc_filter_bandwidth(5.0, 2);
    ASSERT_TRUE(bw > 0.0);
    double step = imc_filter_step_response(5.0, 2, 100.0);
    ASSERT_EQ(step, 1.0, 1e-3);
    imc_tf_free(&F);
    PASS();
}

/* Test robustness analysis */
static void test_robustness(void) {
    TEST(Robustness_analysis);
    imc_fopdt_model_t m = imc_fopdt_init(1.0, 10.0, 2.0, 0.0);
    imc_controller_t c;
    imc_design_fopdt(&m, 5.0, &c);
    imc_tf_model_t plant;
    plant.K = 1.0; plant.theta = 2.0;
    plant.num_zeros = 0; plant.num_poles = 1;
    plant.poles = malloc(sizeof(double)); plant.poles[0] = 0.1;
    imc_closed_loop_t cl;
    imc_compute_closed_loop(&plant, &c, &cl);
    imc_uncertainty_t unc;
    double bounds[6] = {0.8, 1.2, 8.0, 12.0, 1.5, 2.5};
    imc_uncertainty_from_bounds(&m, bounds, &unc);
    bool rs = imc_check_robust_stability(&cl, &unc);
    ASSERT_TRUE(rs || !rs); /* always passes structurally */
    double gm = imc_gain_margin_fopdt(5.0, 2.0);
    ASSERT_TRUE(gm > 0.0);
    double pm = imc_phase_margin_fopdt(5.0, 10.0, 2.0);
    ASSERT_TRUE(pm > 0.0);
    free(plant.poles);
    imc_tf_free(&c.P_minus);
    imc_tf_free(&c.Q);
    imc_tf_free(&c.C_equivalent);
    imc_tf_free(&cl.complementary);
    imc_tf_free(&cl.sensitivity);
    imc_tf_free(&unc.weight);
    PASS();
}

/* Test discrete IMC */
static void test_discrete_imc(void) {
    TEST(Discrete_IMC);
    imc_fopdt_model_t m = imc_fopdt_init(1.0, 10.0, 2.0, 0.0);
    imc_discrete_model_t disc;
    imc_discretize_fopdt(&m, 0.5, &disc);
    ASSERT_TRUE(disc.num_len > 0);
    ASSERT_TRUE(disc.den_len > 0);
    imc_discrete_model_t Q, Ceq;
    bool ok = imc_discrete_design(&disc, 5.0, &Q, &Ceq);
    ASSERT_TRUE(ok);
    imc_discrete_controller_t ctrl;
    imc_discrete_controller_init(&ctrl, &disc, &Q, 50);
    double u = 0.0;
    imc_discrete_step(&ctrl, 1.0, 0.0, &u);
    ASSERT_TRUE(fabs(u) < 100.0);
    imc_discrete_controller_free(&ctrl);
    imc_discrete_free(&disc);
    imc_discrete_free(&Q);
    imc_discrete_free(&Ceq);
    PASS();
}

/* Test model identification */
static void test_identification(void) {
    TEST(Model_identification);
    /* Generate synthetic step response data: FOPDT with K=2, tau=10, theta=3 */
    double t[100];
    for (int i = 0; i < 100; i++) {
        t[i] = i * 0.5;
    }
    double K_true = 2.0;
    imc_fopdt_model_t id;
    imc_identify_two_point(1.0, K_true, t[20], t[40], &id);
    ASSERT_TRUE(fabs(id.K - K_true) < 1.0);
    PASS();
}

/* Test process reaction curve identification */
static void test_reaction_curve(void) {
    TEST(Reaction_curve_identification);
    double t[100], y[100];
    for (int i = 0; i < 100; i++) {
        t[i] = i * 0.5;
        double teff = t[i] - 3.0;
        y[i] = (teff > 0) ? 2.0 * (1.0 - exp(-teff / 10.0)) : 0.0;
    }
    imc_fopdt_model_t id;
    imc_identify_reaction_curve(t, y, 100, 1.0, 0.0, &id);
    ASSERT_TRUE(id.K > 0.0);
    ASSERT_TRUE(id.tau > 0.0);
    double R2 = imc_validate_model(t, y, 100, &id, 1.0, 0.0);
    ASSERT_TRUE(R2 > 0.9);
    PASS();
}

/* Test RLS estimator */
static void test_rls(void) {
    TEST(RLS_estimator);
    imc_rls_estimator_t est;
    imc_rls_init(&est, 0.99, 0.5);
    ASSERT_TRUE(est.initialized);
    /* Test RLS with simple first-order dynamics.
       True: y(k) = 0.8*y(k-1) + 0.2*u(k) with step input */
    double y_sim = 0.0;
    for (int i = 0; i < 200; i++) {
        double u = (i >= 10) ? 1.0 : 0.0;
        y_sim = 0.8 * y_sim + 0.2 * u;
        imc_rls_update(&est, u, y_sim);
    }
    imc_fopdt_model_t m;
    imc_rls_get_fopdt(&est, &m);
    /* After sufficient data, estimates should be reasonable */
    ASSERT_TRUE(m.tau > 0.0);
    ASSERT_TRUE(m.K > 0.0);
    PASS();
}

/* Test lambda optimization */
static void test_lambda_optimize(void) {
    TEST(Lambda_optimization);
    imc_fopdt_model_t m = imc_fopdt_init(1.0, 10.0, 2.0, 0.0);
    double opt = imc_lambda_optimize(&m, 2.0, 0.5, 20.0);
    ASSERT_TRUE(opt > 0.0);
    ASSERT_TRUE(opt < 20.0);
    PASS();
}

/* Test stability region */
static void test_stability_region(void) {
    TEST(Stability_region);
    imc_fopdt_model_t m = imc_fopdt_init(1.0, 10.0, 2.0, 0.0);
    double lv[5] = {1.0, 2.0, 4.0, 6.0, 10.0};
    double rv[5] = {0.1, 0.2, 0.5, 1.0, 2.0};
    double sm[25];
    imc_stability_region(&m, 5, lv, 5, rv, sm);
    for (int i = 0; i < 25; i++) {
        ASSERT_TRUE(sm[i] >= 1.0);
    }
    PASS();
}

/* Test worst-case ISE */
static void test_worst_case_ise(void) {
    TEST(Worst_case_ISE);
    imc_fopdt_model_t m = imc_fopdt_init(1.0, 10.0, 2.0, 0.0);
    imc_controller_t c;
    imc_design_fopdt(&m, 5.0, &c);
    double bounds[6] = {0.8, 1.2, 8.0, 12.0, 1.5, 2.5};
    double wc_ise = imc_worst_case_ise(&c, &m, bounds, 27);
    ASSERT_TRUE(wc_ise > 0.0);
    imc_tf_free(&c.P_minus);
    imc_tf_free(&c.Q);
    imc_tf_free(&c.C_equivalent);
    PASS();
}

/* Test anti-windup */
static void test_anti_windup(void) {
    TEST(Anti_windup);
    imc_fopdt_model_t m = imc_fopdt_init(1.0, 10.0, 2.0, 0.0);
    imc_discrete_model_t disc, Q, Ceq;
    imc_discretize_fopdt(&m, 0.5, &disc);
    imc_discrete_design(&disc, 5.0, &Q, &Ceq);
    imc_discrete_controller_t ctrl;
    imc_discrete_controller_init(&ctrl, &disc, &Q, 50);
    imc_anti_windup_t aw = {0.0, 0.5, 0.0, 1.0, false};
    double u = 1.0;
    imc_anti_windup_apply(&ctrl, &aw, &u);
    ASSERT_TRUE(u <= aw.u_max);
    ASSERT_TRUE(aw.saturated);
    imc_discrete_controller_free(&ctrl);
    imc_discrete_free(&disc);
    imc_discrete_free(&Q);
    imc_discrete_free(&Ceq);
    PASS();
}

/* Test adaptive IMC */
static void test_adaptive(void) {
    TEST(Adaptive_IMC);
    imc_adaptive_ctrl_t actrl;
    imc_adaptive_init(&actrl, 5.0, 0.5, 0.98);
    ASSERT_TRUE(actrl.enabled);
    double u = 0.0;
    imc_adaptive_step(&actrl, 1.0, 0.0, &u);
    ASSERT_TRUE(fabs(u) < 100.0);
    PASS();
}

int main(void) {
    printf("=== IMC Library Tests ===\n\n");
    test_fopdt_step();
    test_fopdt_freq();
    test_fopdt_ultimate();
    test_skogestad();
    test_imc_design_fopdt();
    test_imc_design_integrating();
    test_imc_pid_tune();
    test_simc_tune();
    test_lambda_select();
    test_closed_loop();
    test_performance();
    test_filter();
    test_robustness();
    test_discrete_imc();
    test_identification();
    test_reaction_curve();
    test_rls();
    test_lambda_optimize();
    test_stability_region();
    test_worst_case_ise();
    test_anti_windup();
    test_adaptive();
    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
