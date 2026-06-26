/**
 * @file test_simc.c
 * @brief Comprehensive test suite for SIMC tuning module
 *
 * Tests all core API functions with mathematical assertions.
 * Uses standard assert() for validation.
 */

#include "simc_core.h"
#include "simc_tuning.h"
#include "simc_model.h"
#include "simc_robustness.h"
#include "simc_model_reduction.h"
#include "simc_comparison.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <string.h>

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; } while(0)
#define CHECK(cond, msg) do { \
    if (!(cond)) { FAIL(msg); return; } \
} while(0)

/* Tolerance for floating-point comparisons */
#define EPS 1e-9

static int dbl_eq(double a, double b) {
    return fabs(a - b) < EPS;
}

/* =========================================================================
 * L1: FOPDT Model Validation Tests
 * ========================================================================= */

static void test_fopdt_validate(void) {
    TEST("FOPDT validation");
    simc_fopdt_t m = {1.0, 10.0, 1.0};
    CHECK(simc_fopdt_validate(&m) == 0, "valid model rejected");

    simc_fopdt_t m_bad_k = {0.0, 10.0, 1.0};
    CHECK(simc_fopdt_validate(&m_bad_k) != 0, "zero gain accepted");

    simc_fopdt_t m_bad_tau = {1.0, 0.0, 1.0};
    CHECK(simc_fopdt_validate(&m_bad_tau) != 0, "zero tau accepted");

    simc_fopdt_t m_neg_tau = {1.0, -5.0, 1.0};
    CHECK(simc_fopdt_validate(&m_neg_tau) != 0, "negative tau accepted");

    simc_fopdt_t m_neg_theta = {1.0, 10.0, -1.0};
    CHECK(simc_fopdt_validate(&m_neg_theta) != 0, "negative theta accepted");

    CHECK(simc_fopdt_validate(NULL) != 0, "NULL model accepted");

    PASS();
}

/* =========================================================================
 * L2: Lag Dominance and Normalized Dead Time Tests
 * ========================================================================= */

static void test_lag_dominant(void) {
    TEST("Lag dominance check");
    simc_fopdt_t lag_dom = {1.0, 100.0, 1.0};  /* tau/theta = 100 > 8 */
    CHECK(simc_is_lag_dominant(&lag_dom) == 1, "lag-dominant not detected");

    simc_fopdt_t balanced = {1.0, 10.0, 5.0};  /* tau/theta = 2 < 8 */
    CHECK(simc_is_lag_dominant(&balanced) == 0, "balanced misclassified");

    simc_fopdt_t delay_dom = {1.0, 1.0, 5.0};  /* tau/theta = 0.2 < 8 */
    CHECK(simc_is_lag_dominant(&delay_dom) == 0, "delay-dom misclassified");

    PASS();
}

static void test_normalized_dead_time(void) {
    TEST("Normalized dead time");
    simc_fopdt_t m = {1.0, 10.0, 5.0};
    double ndt = simc_normalized_dead_time(&m);
    CHECK(dbl_eq(ndt, 5.0/15.0), "wrong normalized dead time");

    simc_fopdt_t m_no_delay = {1.0, 10.0, 0.0};
    CHECK(dbl_eq(simc_normalized_dead_time(&m_no_delay), 0.0),
          "no-delay should be 0");

    PASS();
}

/* =========================================================================
 * L3: Step Response Tests
 * ========================================================================= */

static void test_fopdt_step_response(void) {
    TEST("FOPDT step response");
    simc_fopdt_t m = {2.0, 5.0, 2.0};

    /* Before dead time */
    double y0 = simc_fopdt_step_response(&m, 1.0, 1.0, 1.0);
    CHECK(dbl_eq(y0, 2.0 * 1.0), "wrong output before dead time");

    /* At steady state (t >> tau) */
    double y_ss = simc_fopdt_step_response(&m, 1000.0, 1.0, 1.0);
    CHECK(fabs(y_ss - 4.0) < 1e-7, "wrong steady-state output");

    /* At t = theta + tau (63.2% response = 1 - 1/e = 0.632) */
    double y_tau = simc_fopdt_step_response(&m, 7.0, 0.0, 1.0);
    double expected = 2.0 * (1.0 - exp(-1.0));
    CHECK(fabs(y_tau - expected) < 1e-6, "wrong 63.2% response");

    PASS();
}

/* =========================================================================
 * L4: PID Form Conversion Tests
 * ========================================================================= */

static void test_pid_conversion(void) {
    TEST("PID ideal-to-series conversion");

    /* PI controller (tauD=0): conversion should be identity */
    simc_pid_params_t pi_ideal = {2.0, 10.0, 0.0, 0.0, 1.0, 0.0, SIMC_PID_IDEAL};
    simc_pid_params_t pi_series;
    CHECK(simc_ideal_to_series(&pi_ideal, &pi_series) == 0,
          "PI conversion failed");
    CHECK(dbl_eq(pi_series.kc, 2.0), "PI Kc changed");
    CHECK(dbl_eq(pi_series.ti, 10.0), "PI tauI changed");
    CHECK(pi_series.form == SIMC_PID_SERIES, "form not series");

    /* PID with valid discriminant (tauI >= 4*tauD) */
    simc_pid_params_t pid_ideal = {3.0, 8.0, 1.0, 0.1, 1.0, 0.0, SIMC_PID_IDEAL};
    simc_pid_params_t pid_series;
    CHECK(simc_ideal_to_series(&pid_ideal, &pid_series) == 0,
          "valid PID conversion failed");

    /* Roundtrip: ideal -> series -> ideal */
    simc_pid_params_t pid_back;
    CHECK(simc_series_to_ideal(&pid_series, &pid_back) == 0,
          "roundtrip series->ideal failed");
    CHECK(dbl_eq(pid_back.kc, pid_ideal.kc), "Kc roundtrip mismatch");
    CHECK(dbl_eq(pid_back.ti, pid_ideal.ti), "tauI roundtrip mismatch");
    CHECK(dbl_eq(pid_back.td, pid_ideal.td), "tauD roundtrip mismatch");

    /* Invalid conversion: tauI < 4*tauD */
    simc_pid_params_t invalid_ideal = {3.0, 2.0, 1.0, 0.1, 1.0, 0.0, SIMC_PID_IDEAL};
    simc_pid_params_t invalid_out;
    CHECK(simc_ideal_to_series(&invalid_ideal, &invalid_out) != 0,
          "invalid conversion should fail (tauI < 4*tauD)");

    PASS();
}

/* =========================================================================
 * L5: SIMC Tuning Tests
 * ========================================================================= */

static void test_simc_tune_pi_fopdt(void) {
    TEST("SIMC PI tuning for FOPDT");

    simc_fopdt_t model = {2.0, 10.0, 1.0};
    simc_tuning_spec_t spec = {1.0, 0.0, 0, 10.0};
    simc_pid_params_t pid;

    CHECK(simc_tune_pi_fopdt(&model, &spec, &pid) == 0,
          "SIMC PI tuning failed");

    /* Kc = tau/(k*(tau_c+theta)) = 10/(2*(1+1)) = 10/4 = 2.5 */
    CHECK(dbl_eq(pid.kc, 2.5), "wrong Kc");

    /* tauI = min(tau, 4*(tau_c+theta)) = min(10, 8) = 8 */
    CHECK(dbl_eq(pid.ti, 8.0), "wrong tauI");

    /* PI: no derivative */
    CHECK(dbl_eq(pid.td, 0.0), "tauD should be 0 for PI");

    /* Test lag-dominant case: tau=100, theta=1, tau_c=1 */
    simc_fopdt_t lag_model = {1.0, 100.0, 1.0};
    CHECK(simc_tune_pi_fopdt(&lag_model, &spec, &pid) == 0,
          "lag-dominant tuning failed");
    /* tauI = min(100, 4*2) = 8 */
    CHECK(dbl_eq(pid.ti, 8.0), "lag-dom: tauI should be 4*(tau_c+theta)=8");

    PASS();
}

static void test_simc_tune_integrating(void) {
    TEST("SIMC PI tuning for integrating process");

    simc_integ_t model = {0.5, 1.0};  /* k_prime=0.5, theta=1.0 */
    simc_tuning_spec_t spec = {1.0, 0.0, 0, 10.0};
    simc_pid_params_t pid;

    CHECK(simc_tune_pi_integrating(&model, &spec, &pid) == 0,
          "integrating tuning failed");

    /* Kc = 1/(k_prime*(tau_c+theta)) = 1/(0.5*2) = 1.0 */
    CHECK(dbl_eq(pid.kc, 1.0), "integrating Kc wrong");

    /* tauI = 4*(tau_c+theta) = 4*2 = 8 */
    CHECK(dbl_eq(pid.ti, 8.0), "integrating tauI wrong");

    PASS();
}

/* =========================================================================
 * L4: Robustness Tests (Mathematical Assertions)
 * ========================================================================= */

static void test_robustness_margins(void) {
    TEST("Robustness margins computation");

    simc_fopdt_t model = {1.0, 10.0, 2.0};
    simc_tuning_spec_t spec = {2.0, 0.0, 0, 10.0};
    simc_pid_params_t pid;

    CHECK(simc_tune_pi_fopdt(&model, &spec, &pid) == 0,
          "tuning for robustness test failed");

    double ms = simc_compute_ms(&pid, &model, 200);
    /* With tau_c = theta, Ms should be in [1.3, 2.0] */
    CHECK(ms >= 1.0 && ms < 3.0, "Ms out of expected range");
    printf("[Ms=%.3f] ", ms);

    double gm, pm;
    CHECK(simc_compute_margins(&pid, &model, &gm, &pm, 200) == 0,
          "margin computation failed");
    /* Gain margin should be positive (stable loop) */
    CHECK(gm > 0.0 || gm == INFINITY, "GM should be positive");
    /* Phase margin should be > 0 (stable loop) */
    CHECK(pm > 0.0, "PM should be positive");
    printf("[GM=%.1fdB, PM=%.1fdeg] ", gm, pm);

    PASS();
}

static void test_ms_constraint(void) {
    TEST("Ms constraint verification");

    simc_fopdt_t model = {1.0, 10.0, 1.0};
    simc_tuning_spec_t spec = {1.0, 0.0, 0, 10.0};
    simc_pid_params_t pid;
    simc_tune_pi_fopdt(&model, &spec, &pid);

    /* With tau_c=theta, Ms is typically ~1.6, should satisfy Ms<=2.0 */
    int ok = simc_verify_ms_constraint(&pid, &model, 2.0, 100);
    CHECK(ok == 1, "Ms constraint 2.0 should be satisfied");

    PASS();
}

/* =========================================================================
 * L5: Half-Rule Model Reduction Tests
 * ========================================================================= */

static void test_half_rule(void) {
    TEST("Half-rule model reduction");

    /* Two lags: tau1=10, tau2=4, theta0=1 */
    double lags[] = {10.0, 4.0};
    simc_fopdt_t fopdt;
    simc_half_rule_lag_series(lags, 2, 1.0, 2.0, &fopdt);

    /* tau_eff = 10 + 4/2 = 12 */
    CHECK(dbl_eq(fopdt.tau, 12.0), "wrong effective tau");
    /* theta_eff = 1 + 4/2 = 3 */
    CHECK(dbl_eq(fopdt.theta, 3.0), "wrong effective theta");
    CHECK(dbl_eq(fopdt.k, 2.0), "gain should be preserved");

    /* Three lags: tau1=20, tau2=8, tau3=2, theta0=0 */
    double lags3[] = {20.0, 8.0, 2.0};
    simc_half_rule_lag_series(lags3, 3, 0.0, 1.0, &fopdt);
    /* tau_eff = 20 + 8/2 = 24 */
    CHECK(dbl_eq(fopdt.tau, 24.0), "3-lag: wrong tau");
    /* theta_eff = 0 + 8/2 + 2 = 6 */
    CHECK(dbl_eq(fopdt.theta, 6.0), "3-lag: wrong theta");

    PASS();
}

static void test_half_rule_inverse(void) {
    TEST("Half-rule with inverse response");

    double lags[] = {15.0, 5.0};
    double inv[] = {3.0};  /* One RHP zero with T_inv=3 */
    simc_fopdt_t fopdt;

    simc_half_rule_with_inverse(lags, 2, inv, 1, 0.5, 1.0, &fopdt);
    /* tau_eff = 15 + 5/2 = 17.5 */
    CHECK(dbl_eq(fopdt.tau, 17.5), "inv: wrong tau");
    /* theta_eff = 0.5 + 5/2 + 3 = 6.0 */
    CHECK(dbl_eq(fopdt.theta, 6.0), "inv: wrong theta");
    CHECK(dbl_eq(fopdt.k, 1.0), "inv: gain preserved");

    PASS();
}

/* =========================================================================
 * L5: Comparison Tests
 * ========================================================================= */

static void test_zn_comparison(void) {
    TEST("Ziegler-Nichols comparison");

    simc_fopdt_t model = {1.0, 10.0, 2.0};
    simc_pid_params_t zn_pi, simc_pi;

    /* ZN open-loop PI */
    CHECK(simc_zn_open_loop_pi(&model, &zn_pi) == 0, "ZN PI failed");
    CHECK(zn_pi.kc > 0.0, "ZN Kc should be positive");
    CHECK(zn_pi.ti > 0.0, "ZN tauI should be positive");
    CHECK(zn_pi.td == 0.0, "ZN PI should have zero tauD");

    /* SIMC PI */
    simc_tuning_spec_t spec = {2.0, 0.0, 0, 10.0};
    CHECK(simc_tune_pi_fopdt(&model, &spec, &simc_pi) == 0,
          "SIMC PI for comparison failed");

    /* SIMC should generally be less aggressive (smaller Kc) or equal */
    /* ZN: Kc = 0.9*tau/(k*theta) = 0.9*10/2 = 4.5 */
    /* SIMC: Kc = tau/(k*(tau_c+theta)) = 10/(1*4) = 2.5 */
    CHECK(zn_pi.kc > simc_pi.kc, "ZN should be more aggressive than SIMC PI");

    PASS();
}

static void test_cohen_coon_comparison(void) {
    TEST("Cohen-Coon comparison");

    simc_fopdt_t model = {1.0, 10.0, 2.0};
    simc_pid_params_t cc_pi;
    CHECK(simc_cohen_coon_pi(&model, &cc_pi) == 0, "Cohen-Coon PI failed");
    CHECK(cc_pi.kc > 0.0, "C-C Kc positive");
    CHECK(cc_pi.ti > 0.0, "C-C tauI positive");

    PASS();
}

/* =========================================================================
 * L4: Frequency Response Tests (Mathematical)
 * ========================================================================= */

static void test_frequency_response(void) {
    TEST("Frequency response computation");

    simc_fopdt_t model = {1.0, 10.0, 0.0}; /* No delay for simplicity */
    double mag, phase;

    /* At omega = 0: magnitude = k = 1, phase = 0 */
    simc_fopdt_freq_response(&model, 0.0, &mag, &phase);
    CHECK(dbl_eq(mag, 1.0), "DC magnitude should be k");
    CHECK(dbl_eq(phase, 0.0), "DC phase should be 0");

    /* At corner frequency omega = 1/tau = 0.1:
     * |G| = 1/sqrt(2) ~ 0.707, phase = -pi/4 */
    simc_fopdt_freq_response(&model, 0.1, &mag, &phase);
    CHECK(fabs(mag - 1.0/sqrt(2.0)) < 1e-6, "corner freq magnitude");
    CHECK(fabs(phase + M_PI/4.0) < 1e-6, "corner freq phase");

    /* With delay: magnitude unchanged, phase shifted */
    simc_fopdt_t model_delayed = {1.0, 10.0, 1.0};
    simc_fopdt_freq_response(&model_delayed, 1.0, &mag, &phase);
    /* |G| = 1/sqrt(101) ~ 0.0995 */
    double expected_mag = 1.0 / sqrt(101.0);
    CHECK(fabs(mag - expected_mag) < 1e-6, "delay: magnitude unchanged by delay");

    PASS();
}

static void test_ultimate_gain(void) {
    TEST("Ultimate gain computation");

    simc_fopdt_t model = {1.0, 5.0, 1.0};
    double ku, pu;
    CHECK(simc_fopdt_ultimate_gain(&model, &ku, &pu) == 0,
          "ultimate gain computation failed");
    CHECK(ku > 0.0, "Ku should be positive");
    CHECK(pu > 0.0, "Pu should be positive");
    printf("[Ku=%.3f, Pu=%.3f] ", ku, pu);

    PASS();
}

/* =========================================================================
 * Main: Run all tests
 * ========================================================================= */

int main(void) {
    printf("\n=== SIMC Method Test Suite ===\n\n");

    printf("--- L1: Definitions ---\n");
    test_fopdt_validate();

    printf("\n--- L2: Core Concepts ---\n");
    test_lag_dominant();
    test_normalized_dead_time();

    printf("\n--- L3: Engineering Structures ---\n");
    test_fopdt_step_response();
    test_frequency_response();

    printf("\n--- L4: Engineering Laws ---\n");
    test_pid_conversion();
    test_robustness_margins();
    test_ms_constraint();
    test_ultimate_gain();

    printf("\n--- L5: Algorithms ---\n");
    test_simc_tune_pi_fopdt();
    test_simc_tune_integrating();
    test_half_rule();
    test_half_rule_inverse();
    test_zn_comparison();
    test_cohen_coon_comparison();

    printf("\n========================================\n");
    printf("Results: %d passed, %d failed\n",
           tests_passed, tests_failed);
    printf("========================================\n");

    return tests_failed > 0 ? 1 : 0;
}
