#ifndef IMC_CORE_H
#define IMC_CORE_H
#include <stddef.h>
#include <complex.h>
#include <stdbool.h>
#ifdef __cplusplus
extern "C" {
#endif
typedef enum { IMC_MODEL_FOPDT, IMC_MODEL_SOPDT, IMC_MODEL_SOPDT_DAMPED, IMC_MODEL_INTEGRATING, IMC_MODEL_INTEGRATING_FO, IMC_MODEL_UNSTABLE_FO, IMC_MODEL_HIGHER_ORDER, IMC_MODEL_DISCRETE, IMC_MODEL_STATE_SPACE, IMC_MODEL_FIR, IMC_MODEL_NUM_TYPES } imc_model_type_t;
typedef struct { double K, tau, theta, bias; } imc_fopdt_model_t;
typedef struct { double K, tau1, tau2, zeta, theta; int form; } imc_sopdt_model_t;
typedef struct { double K, theta; int num_zeros, num_poles, relative_order; double *zeros, *poles; } imc_tf_model_t;
typedef struct { int n, m, p; double *A, *B, *C, *D; } imc_ss_model_t;
typedef struct { double *num, *den; int num_len, den_len, delay; double Ts; } imc_discrete_model_t;
typedef enum { IMC_FACTOR_ALLPASS, IMC_FACTOR_MODIFIED_ALLPASS, IMC_FACTOR_PARTIAL_INVERSE, IMC_FACTOR_H2_OPTIMAL, IMC_FACTOR_HINF_OPTIMAL, IMC_FACTOR_NUM_TYPES } imc_factor_type_t;
typedef enum { IMC_FILTER_SIMPLE, IMC_FILTER_SECOND_ORDER, IMC_FILTER_NTH_ORDER, IMC_FILTER_LEAD_LAG, IMC_FILTER_H2_OPTIMAL, IMC_FILTER_ROBUST, IMC_FILTER_NUM_TYPES } imc_filter_type_t;
typedef struct { double lambda; int filter_order; imc_filter_type_t filter_type; imc_factor_type_t factor_type; imc_tf_model_t P_plus, P_minus, Q, C_equivalent; double nominal_ISE, nominal_IAE, Ms, Mt; } imc_controller_t;
typedef struct { imc_controller_t controller; imc_tf_model_t process_model, actual_plant, sensitivity, complementary; double gain_margin, phase_margin, delay_margin; bool is_nominal_stable; } imc_closed_loop_t;
typedef struct { double IAE, ISE, ITAE, ITSE, TV, overshoot_pct, rise_time, settling_time, steady_state_error, Ms_peak, Mt_peak, bandwidth, cross_freq; } imc_performance_t;
typedef enum { IMC_UNCERTAINTY_OUTPUT_MULT, IMC_UNCERTAINTY_INPUT_MULT, IMC_UNCERTAINTY_ADDITIVE, IMC_UNCERTAINTY_INVERSE_MULT, IMC_UNCERTAINTY_INVERSE_ADD, IMC_UNCERTAINTY_COPRIME_FACTOR, IMC_UNCERTAINTY_PARAMETRIC, IMC_UNCERTAINTY_STRUCTURED_SSV, IMC_UNCERTAINTY_NUM_TYPES } imc_uncertainty_type_t;
typedef struct { imc_uncertainty_type_t type; imc_tf_model_t weight; double delta_norm_bound, low_freq_gain, high_freq_gain, crossover_freq; } imc_uncertainty_t;
typedef struct { imc_tf_model_t Wp, Wm; double robust_stability_margin, robust_performance_margin; bool robust_stable, robust_performing; double worst_case_ISE, worst_case_IAE; } imc_robustness_t;
typedef enum { IMC_STEP_MODEL_ID, IMC_STEP_FACTORIZATION, IMC_STEP_FILTER_DESIGN, IMC_STEP_CONTROLLER_FORM, IMC_STEP_STABILITY_CHECK, IMC_STEP_ROBUSTNESS_CHECK, IMC_STEP_LAMBDA_TUNING, IMC_STEP_COMPLETE } imc_design_step_t;
typedef struct { imc_design_step_t current_step; imc_fopdt_model_t fopdt_model; imc_sopdt_model_t sopdt_model; imc_tf_model_t general_model; imc_model_type_t model_type; imc_controller_t controller; imc_closed_loop_t closed_loop; imc_performance_t performance; imc_robustness_t robustness; imc_uncertainty_t uncertainty; bool design_valid; } imc_design_state_t;
typedef enum { IMC_LAMBDA_RULE_RIVERA, IMC_LAMBDA_RULE_CHIEN_FRU, IMC_LAMBDA_RULE_SKOGESTAD, IMC_LAMBDA_RULE_HORN, IMC_LAMBDA_RULE_LEE, IMC_LAMBDA_RULE_OPTIMAL, IMC_LAMBDA_RULE_ROBUST, IMC_LAMBDA_RULE_NUM_TYPES } imc_lambda_rule_t;
typedef struct { double lambda; imc_lambda_rule_t rule_used; double confidence, ms_predicted, lambda_min, lambda_max; } imc_lambda_t;
typedef struct { double Kc, Ti, Td, N; } imc_pid_params_t;

imc_fopdt_model_t imc_fopdt_init(double K, double tau, double theta, double bias);
double imc_fopdt_step_response(const imc_fopdt_model_t *m, double du, double t);
void imc_fopdt_freq_response(const imc_fopdt_model_t *m, double w, double *mag, double *ph);
void imc_fopdt_ultimate(const imc_fopdt_model_t *m, double *Ku, double *Pu);
imc_sopdt_model_t imc_sopdt_init(double K, double t1, double t2, double z, double th, int f);
double imc_sopdt_step_response(const imc_sopdt_model_t *m, double du, double t);
void imc_skogestad_half_rule(const imc_tf_model_t *m, imc_fopdt_model_t *f);
void imc_sopdt_to_fopdt(const imc_sopdt_model_t *s, imc_fopdt_model_t *f);
int imc_tf_relative_order(const imc_tf_model_t *m);
bool imc_tf_is_minimum_phase(const imc_tf_model_t *m);
double complex imc_tf_eval(const imc_tf_model_t *tf, double complex s);
void imc_tf_bode(const imc_tf_model_t *tf, double w, double *mag, double *ph);
double imc_tf_hinf_norm(const imc_tf_model_t *tf);
double imc_tf_h2_norm(const imc_tf_model_t *tf);
void imc_tf_free(imc_tf_model_t *tf);
imc_tf_model_t imc_tf_copy(const imc_tf_model_t *src);
bool imc_factorize(const imc_tf_model_t *m, imc_tf_model_t *Pp, imc_tf_model_t *Pm, imc_factor_type_t t);
void imc_blaschke_product(double a, double complex s, double complex *r);
void imc_pade_approx(double th, int ord, double *num, double *den);

imc_pid_params_t imc_pid_fopdt_tune(const imc_fopdt_model_t *m, double lambda);
imc_pid_params_t imc_pid_sopdt_tune(const imc_sopdt_model_t *m, double lambda);
imc_pid_params_t imc_simc_pi_tune(const imc_fopdt_model_t *m, double tc);
imc_pid_params_t imc_simc_pid_tune(const imc_sopdt_model_t *m, double tc);
imc_lambda_t imc_lambda_select(const imc_fopdt_model_t *m, imc_lambda_rule_t r);
bool imc_design_fopdt(const imc_fopdt_model_t *m, double l, imc_controller_t *c);
bool imc_design_sopdt(const imc_sopdt_model_t *m, double l, imc_controller_t *c);
bool imc_design_integrating(double K, double th, double l, imc_controller_t *c);
bool imc_design_integrating_fo(double K, double tau, double th, double l, imc_controller_t *c);
bool imc_design_unstable_fo(double K, double tau, double th, double l, imc_controller_t *c);
bool imc_design_general(const imc_tf_model_t *m, double l, imc_controller_t *c);
bool imc_compute_closed_loop(const imc_tf_model_t *p, const imc_controller_t *c, imc_closed_loop_t *cl);
void imc_compute_margins(const imc_closed_loop_t *cl);
imc_performance_t imc_simulate_performance(const imc_closed_loop_t *cl, double tf, double dt);
double imc_lambda_optimize(const imc_fopdt_model_t *m, double Msmax, double lmin, double lmax);
imc_robustness_t imc_analyze_robustness(const imc_closed_loop_t *cl, const imc_uncertainty_t *unc);
void imc_uncertainty_from_bounds(const imc_fopdt_model_t *nom, const double b[6], imc_uncertainty_t *unc);
bool imc_check_robust_stability(const imc_closed_loop_t *cl, const imc_uncertainty_t *unc);
bool imc_check_robust_performance(const imc_closed_loop_t *cl, const imc_robustness_t *rob);
double imc_mu_lower_bound(const imc_ss_model_t *M, int nb, const int *bs);
double imc_worst_case_ise(const imc_controller_t *c, const imc_fopdt_model_t *nom, const double b[6], int ns);
void imc_stability_region(const imc_fopdt_model_t *m, int nl, const double *lv, int nr, const double *rv, double *sm);
double imc_complementary_sensitivity_bound(double l, int n, double w);
double imc_gain_margin_fopdt(double l, double th);
double imc_phase_margin_fopdt(double l, double tau, double th);

void imc_filter_standard(double l, int n, imc_tf_model_t *F);
void imc_filter_lead_lag(double l, int n, double a, imc_tf_model_t *F);
void imc_filter_h2_optimal(const imc_fopdt_model_t *m, double l, imc_tf_model_t *F);
double imc_filter_robust_lambda(const imc_fopdt_model_t *m, const imc_uncertainty_t *u, double li);
void imc_filter_freq_response(double l, int n, double w, double *mag, double *ph);
double imc_filter_bandwidth(double l, int n);
double imc_filter_step_response(double l, int n, double t);
double imc_filter_impulse_response(double l, int n, double t);

void imc_discretize_fopdt(const imc_fopdt_model_t *m, double Ts, imc_discrete_model_t *d);
void imc_discretize_tustin(const imc_tf_model_t *c, double Ts, imc_discrete_model_t *d);
void imc_discretize_zoh(const imc_tf_model_t *c, double Ts, imc_discrete_model_t *d);
bool imc_discrete_design(const imc_discrete_model_t *m, double l, imc_discrete_model_t *Q, imc_discrete_model_t *Ceq);
typedef struct { imc_discrete_model_t P_model, Q_ctrl; double *u_buf, *ym_buf, *e_buf; int buf_len, idx; } imc_discrete_controller_t;
void imc_discrete_controller_init(imc_discrete_controller_t *c, const imc_discrete_model_t *Pm, const imc_discrete_model_t *Q, int bl);
void imc_discrete_step(imc_discrete_controller_t *c, double r, double y, double *u);
void imc_discrete_controller_free(imc_discrete_controller_t *c);
double complex imc_discrete_eval(const imc_discrete_model_t *m, double complex z);
void imc_discrete_free(imc_discrete_model_t *m);

typedef struct { int n_outputs, n_inputs; imc_tf_model_t **G; } imc_mimo_model_t;
bool imc_mimo_design(const imc_mimo_model_t *G, double l, imc_mimo_model_t *Q);
bool imc_inner_outer_factorization(const imc_ss_model_t *Gs, imc_ss_model_t *Gi, imc_ss_model_t *Go);

typedef struct { double theta[3], P[9], lambda_forget, Ts, y_prev; double u_buf[100]; int u_idx, u_len; bool initialized; } imc_rls_estimator_t;
void imc_rls_init(imc_rls_estimator_t *e, double lf, double Ts);
void imc_rls_update(imc_rls_estimator_t *e, double u, double y);
void imc_rls_get_fopdt(const imc_rls_estimator_t *e, imc_fopdt_model_t *m);

typedef struct { imc_rls_estimator_t est; imc_fopdt_model_t cur_model; imc_controller_t ctrl; imc_discrete_controller_t impl; double lambda_desired, lambda_min, lambda_max; bool enabled; int update_interval, sample_count; } imc_adaptive_ctrl_t;
void imc_adaptive_init(imc_adaptive_ctrl_t *a, double ld, double Ts, double lf);
void imc_adaptive_step(imc_adaptive_ctrl_t *a, double r, double y, double *u);

typedef struct { double u_min, u_max, u_sat, tracking_gain; bool saturated; } imc_anti_windup_t;
void imc_anti_windup_apply(imc_discrete_controller_t *c, imc_anti_windup_t *aw, double *u);

/* Process identification */
void imc_identify_two_point(double du, double y_ss, double t28, double t63, imc_fopdt_model_t *m);
void imc_identify_area(const double *t, const double *y, int n, double du, double y0, imc_fopdt_model_t *m);
void imc_identify_ls(const double *t, const double *y, int n, double du, double y0, imc_fopdt_model_t *m);
void imc_identify_reaction_curve(const double *t, const double *y, int n, double du, double y0, imc_fopdt_model_t *m);
double imc_validate_model(const double *t, const double *y, int n, const imc_fopdt_model_t *m, double du, double y0);

/* PID controller state */
typedef struct { imc_pid_params_t params; double Ts, integral, e_prev, e_prev2, u_prev, u_min, u_max; int use_velocity; } imc_pid_state_t;
void imc_pid_init(imc_pid_state_t *s, imc_pid_params_t params, double Ts);
double imc_pid_step(imc_pid_state_t *s, double setpoint, double measurement);
void imc_pid_reset(imc_pid_state_t *s);
void imc_pid_set_limits(imc_pid_state_t *s, double u_min, double u_max);

/* Gain-scheduled IMC */
typedef struct { int n_points; double *sched_var; imc_controller_t *controllers; double current_sv; int current_idx; } imc_gain_scheduled_t;
void imc_gain_scheduled_init(imc_gain_scheduled_t *gs, int n);
imc_controller_t imc_gain_scheduled_select(imc_gain_scheduled_t *gs, double sv);
void imc_gain_scheduled_free(imc_gain_scheduled_t *gs);

#ifdef __cplusplus
}
#endif
#endif
