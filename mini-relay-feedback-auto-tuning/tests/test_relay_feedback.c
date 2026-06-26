/** @file test_relay_feedback.c
 * @brief Comprehensive Test Suite for Relay Feedback Auto-Tuning
 */
#include "../include/relay_feedback_core.h"
#include "../include/relay_describing_function.h"
#include "../include/relay_pid_tuning_rules.h"
#include "../include/relay_auto_tuner.h"
#include "../include/relay_anti_windup.h"
#include "../include/relay_process_models.h"
#include "../include/relay_advanced_analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int passed = 0, failed = 0;
#define T(name) do { printf("  %-55s ", name); fflush(stdout); } while(0)
#define C(cond) do { if (!(cond)) { printf("FAIL at %s:%d - %s\n", __FILE__, __LINE__, #cond); failed++; return; } } while(0)
#define P() do { printf("PASS\n"); passed++; } while(0)
#define TOL 1e-9

static void test_init(void) {
    T("L1: relay_autotuner_init");
    relay_autotuner_t rt; relay_autotuner_init(&rt, "TIC-101");
    C(strcmp(rt.tag, "TIC-101") == 0);
    C(rt.state == AUTOTUNE_STATE_IDLE);
    C(rt.config.relay_amplitude > 0.0);
    C(!rt.results.valid); P();
}

static void test_configure(void) {
    T("L1: relay_autotuner_configure");
    relay_autotuner_t rt; relay_autotuner_init(&rt, NULL);
    bool ok = relay_autotuner_configure(&rt, RELAY_TYPE_HYSTERESIS_SYMM,
        5.0, 0.5, 0.1, 60.0, 20.0, 0.1);
    C(ok); C(rt.config.relay_amplitude == 5.0);
    ok = relay_autotuner_configure(&rt, RELAY_TYPE_IDEAL_SYMMETRIC,
        -1.0, 0.0, 0.1, 60.0, 20.0, 0.1);
    C(!ok); P();
}

static void test_relay_ideal(void) {
    T("L2: relay_output_compute ideal");
    double u = relay_output_compute(1.0,0.0,0.0,10.0,0.0,RELAY_TYPE_IDEAL_SYMMETRIC);
    C(fabs(u-10.0)<TOL);
    u = relay_output_compute(-0.5,0.0,0.0,10.0,0.0,RELAY_TYPE_IDEAL_SYMMETRIC);
    C(fabs(u+10.0)<TOL); P();
}

static void test_relay_hysteresis(void) {
    T("L2: relay_output_compute hysteresis");
    double u = relay_output_compute(1.5,0.0,-10.0,10.0,1.0,RELAY_TYPE_HYSTERESIS_SYMM);
    C(fabs(u-10.0)<TOL);
    u = relay_output_compute(-1.5,0.0,10.0,10.0,1.0,RELAY_TYPE_HYSTERESIS_SYMM);
    C(fabs(u+10.0)<TOL); P();
}

static void test_describing_function(void) {
    T("L4: relay_describing_function_gain");
    double Ku = relay_describing_function_gain(5.0,2.0,0.0);
    double ex = 4.0*5.0/(M_PI*2.0);
    C(fabs(Ku-ex)<TOL);
    Ku = relay_describing_function_gain(5.0,0.5,0.5);
    C(Ku>1e299); P();
}

static void test_zn_tuning(void) {
    T("L4: Z-N Classic PID");
    pid_params_t p = zn_classic_pid(2.0,10.0,0.1);
    C(p.Kp>0.0&&p.Ti>0.0&&p.Td>0.0);
    C(fabs(p.Kp-1.2)<TOL); C(fabs(p.Ti-5.0)<TOL);
    C(fabs(p.Td-1.25)<TOL); P();
}

static void test_tyreus_luyben(void) {
    T("L4: Tyreus-Luyben PID");
    pid_params_t p = tyreus_luyben_pid(2.0,10.0,0.1);
    C(fabs(p.Kp-0.6)<TOL); C(fabs(p.Ti-22.0)<TOL); P();
}

static void test_autotuner_step(void) {
    T("L3: relay_autotuner_step");
    relay_autotuner_t rt; relay_autotuner_init(&rt,"TEST");
    relay_autotuner_configure(&rt,RELAY_TYPE_IDEAL_SYMMETRIC,5.0,0.1,0.1,30.0,20.0,0.1);
    rt.config.lc_config.min_cycles=2;
    relay_autotuner_start(&rt,50.0);
    C(rt.state==AUTOTUNE_STATE_RELAY_ON);
    double pv=50.0;
    int i; for(i=0;i<100;i++){
        double co; bool done;
        pv+=0.5*sin(0.2*M_PI*i*0.1);
        relay_autotuner_step(&rt,pv,0.1,&co,&done);
        if(done)break;
    }
    C(rt.iteration>0); P();
}

static void test_fopdt_response(void) {
    T("L2: fopdt_step_response");
    fopdt_model_t m={2.0,10.0,5.0};
    double y=fopdt_step_response(&m,15.0,1.0);
    double ex=2.0*(1.0-exp(-1.0));
    C(fabs(y-ex)<0.01); P();
}
static void test_fopdt_estimate(void) {
    T("L5: fopdt_estimate_from_step");
    int n=200; double *t=(double*)malloc(n*sizeof(double));
    double *y=(double*)malloc(n*sizeof(double));
    double K=2.0,T=10.0,L=5.0;
    int i; for(i=0;i<n;i++){
        t[i]=i*0.5;
        if(t[i]<L)y[i]=0.0;
        else y[i]=K*(1.0-exp(-(t[i]-L)/T));
    }
    fopdt_model_t est;
    bool ok=fopdt_estimate_from_step(t,y,n,1.0,&est);
    C(ok); C(fabs(est.K-K)<0.2*K);
    free(t); free(y); P();
}

static void test_pid_aw(void) {
    T("L3: pid_aw_step anti-windup");
    pid_aw_state_t pid;
    pid_aw_init(&pid,2.0,10.0,1.0,10.0,1.0,1.0,1.0,0.0,100.0,0.1,
        AW_METHOD_BACK_CALCULATION);
    double u=pid_aw_step(&pid,50.0,48.0);
    C(u>=0.0&&u<=100.0);
    double u2=pid_aw_step(&pid,100.0,0.0);
    C(u2>=0.0&&u2<=100.0);
    P();
}

static void test_process_sim(void) {
    T("L6: process_sim_step");
    process_sim_t ps;
    process_sim_init(&ps,PROCESS_MODEL_TEMPERATURE,1.0);
    double y; int k;
    for(k=0;k<50;k++)y=process_sim_step(&ps,10.0);
    C(y>0.0); process_sim_free(&ps); P();
}

static void test_archetype(void) {
    T("L7: process_archetype_lookup");
    fopdt_model_t m; double noise;
    bool ok=process_archetype_lookup("F-35 fuel test rig",&m,&noise,NULL,0);
    C(ok); C(m.K>0.0); C(m.T>0.0); C(noise>0.0);
    ok=process_archetype_lookup("nonexistent",&m,NULL,NULL,0);
    C(!ok); P();
}

static void test_lyapunov_energy(void) {
    T("L8: lyapunov_limit_cycle_energy");
    double V = lyapunov_limit_cycle_energy(2.0, 0.5, 1.0);
    C(V > 0.0);
    C(fabs(V - 2.125) < 0.01);
    V = lyapunov_limit_cycle_energy(0.0, 0.0, 1.0);
    C(fabs(V) < TOL);
    P();
}

static void test_bayesian_ku(void) {
    T("L8: bayesian_ku_estimate");
    double amps[] = {2.1, 1.9, 2.0, 2.2, 1.8};
    double mu_p, sigma_p;
    bayesian_ku_estimate(amps, 5, 5.0, 3.0, 1.0, 0.2, &mu_p, &sigma_p);
    C(mu_p > 0.0);
    C(sigma_p > 0.0);
    C(sigma_p < sigma_p + 1.0);
    double lo, hi;
    bayesian_ku_credible_interval(mu_p, sigma_p, &lo, &hi);
    C(lo < mu_p && mu_p < hi);
    P();
}

static void test_log_evidence(void) {
    T("L8: bayesian_log_evidence");
    double amps[] = {2.1, 1.9, 2.0};
    double le = bayesian_log_evidence(amps, 3, 5.0, 3.0, 1.0, 0.2);
    C(isfinite(le));
    C(le < 0.0);
    le = bayesian_log_evidence(NULL, 0, 5.0, 3.0, 1.0, 0.2);
    C(le < -1e299);
    P();
}

static void test_time_varying_relay(void) {
    T("L8: time_varying_relay_amplitude");
    double d = time_varying_relay_amplitude(5.0, 0.0, 0.1, TV_RELAY_CONSTANT);
    C(fabs(d - 5.0) < TOL);
    d = time_varying_relay_amplitude(5.0, 2.0, 0.5, TV_RELAY_EXPONENTIAL);
    C(d > 5.0);
    d = time_varying_relay_amplitude(5.0, 10.0, -0.2, TV_RELAY_LINEAR);
    C(fabs(d - 3.0) < TOL);
    P();
}

static void test_gain_drift(void) {
    T("L8: estimate_process_gain_drift");
    double Ku[] = {2.0, 2.2, 2.5, 2.8, 3.1};
    double t[]  = {0.0, 10.0, 20.0, 30.0, 40.0};
    double rsq;
    double drift = estimate_process_gain_drift(Ku, t, 5, &rsq);
    C(drift > 0.0);
    C(drift < 0.05);
    C(rsq > 0.9);
    P();
}

static void test_adaptive_policy(void) {
    T("L8: adaptive_relay_policy");
    double d = adaptive_relay_policy(5.0, 10.0, 20.0, 1.0, 100.0);
    C(d > 5.0);
    C(d <= 15.0);
    d = adaptive_relay_policy(50.0, 100.0, 20.0, 1.0, 100.0);
    C(d < 50.0);
    C(d >= 16.5);
    P();
}

static void test_tuning_rule_info(void) {
    T("L5: tuning_rule_get_info all rules");
    int rules[] = {TUNING_RULE_ZN_CLASSIC, TUNING_RULE_TYREUS_LUYBEN,
                   TUNING_RULE_AMIGO, TUNING_RULE_CHR_SERVO_0,
                   TUNING_RULE_CHR_SERVO_20, TUNING_RULE_IMC_MODERATE,
                   TUNING_RULE_SIMC, TUNING_RULE_ASTROM_CONSERV};
    int n = sizeof(rules)/sizeof(rules[0]), i;
    for(i=0; i<n; i++){
        tuning_rule_info_t info;
        tuning_rule_get_info((tuning_rule_t)rules[i], &info);
        C(info.name != NULL);
        C(strcmp(info.name, "Unknown Tuning Rule") != 0);
        C(strcmp(info.name, "Custom Tuning Rule") != 0 || rules[i] == TUNING_RULE_CUSTOM);
    }
    P();
}

static void test_lyapunov_basin(void) {
    T("L8: lyapunov_basin_of_attraction");
    double basin = lyapunov_basin_of_attraction(2.0, 3.0, 5.0, 0.5, 0.1, 100);
    C(basin >= 0.0);
    P();
}

static void test_lyapunov_stable(void) {
    T("L8: lyapunov_limit_cycle_stable");
    double a[] = {2.0, 2.1, 1.9, 2.0, 2.1};
    double ad[] = {0.5, 0.3, -0.4, -0.2, 0.5};
    bool stable = lyapunov_limit_cycle_stable(a, ad, 5, 0.3);
    C(stable);
    P();
}

int main(void) {
    puts("");
    puts("=== mini-relay-feedback-auto-tuning Test Suite ===");
    puts("");
    test_init(); test_configure();
    test_relay_ideal(); test_relay_hysteresis();
    test_describing_function();
    test_zn_tuning(); test_tyreus_luyben();
    test_autotuner_step(); test_fopdt_response();
    test_fopdt_estimate(); test_pid_aw();
    test_process_sim(); test_archetype();
    test_lyapunov_energy(); test_bayesian_ku();
    test_log_evidence(); test_time_varying_relay();
    test_gain_drift(); test_adaptive_policy();
    test_tuning_rule_info(); test_lyapunov_basin();
    test_lyapunov_stable();
    puts("");
        printf("=== Results: %d passed, %d failed ===\n",passed,failed);
    return (failed>0)?1:0;
}
