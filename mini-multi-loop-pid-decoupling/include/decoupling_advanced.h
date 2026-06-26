#ifndef DECOUPLING_ADVANCED_H
#define DECOUPLING_ADVANCED_H

#include "decoupling_core.h"
#include "relative_gain_array.h"
#include "decoupling_matrix.h"
#include "mimo_pid_controller.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Gain-Scheduled Operating Point (L8) */
typedef struct {
    double   scheduling_value;
    gain_matrix_t    K_point;
    decoupling_matrix_t D_point;
    rga_matrix_t      rga_point;
    bool     is_valid;
} gs_operating_point_t;

typedef struct {
    int      n_points;
    int      n_inputs;
    int      n_outputs;
    gs_operating_point_t points[16];
    double   current_sched_value;
    int      active_point_low;
    int      active_point_high;
    double   interpolation_weight;
    bool     use_linear_interp;
} gain_scheduled_decoupler_t;

/* RLS Gain Estimator (L8) */
typedef struct {
    int      n_outputs;
    int      n_inputs;
    int      n_params;
    double   P[MIMO_MAX_SIZE * MIMO_MAX_SIZE][MIMO_MAX_SIZE * MIMO_MAX_SIZE];
    double   theta[MIMO_MAX_SIZE * MIMO_MAX_SIZE];
    double   lambda_forgetting;
    double   initial_cov;
    bool     is_initialized;
} rls_gain_estimator_t;

typedef struct {
    rls_gain_estimator_t   estimator;
    gain_matrix_t          K_estimated;
    decoupling_matrix_t    D_adaptive;
    double                 update_period;
    double                 gain_change_threshold;
    double                 last_update_time;
    int                    update_count;
    bool                   enable_adaptation;
} adaptive_decoupling_t;

/* MIMO Disturbance Model & Feedforward (L7) */
typedef struct {
    int      n_disturbances;
    int      n_outputs;
    fopdt_model_t Gd[MIMO_MAX_OUTPUTS][MIMO_MAX_INPUTS];
    gain_matrix_t   Kd;
} mimo_disturbance_model_t;

typedef struct {
    bool     enabled;
    int      n_disturbances;
    int      n_inputs;
    double   F[MIMO_MAX_SIZE][MIMO_MAX_INPUTS];
    double   ff_gain_limit;
    bool     use_dynamic_ff;
    double   ff_lead_t[MIMO_MAX_SIZE][MIMO_MAX_INPUTS];
    double   ff_lag_t[MIMO_MAX_SIZE][MIMO_MAX_INPUTS];
} mimo_feedforward_t;

/* Constraint Strategies (L8) */
typedef enum {
    CS_CLAMP_INDIVIDUAL  = 0,
    CS_SCALE_DIRECTION   = 1,
    CS_PRIORITY_ORDERED  = 2,
    CS_QP_REDISTRIBUTE   = 3
} constraint_strategy_t;

typedef struct {
    constraint_strategy_t strategy;
    double   u_min[MIMO_MAX_SIZE];
    double   u_max[MIMO_MAX_SIZE];
    int      priority[MIMO_MAX_SIZE];
    double   direction_weight;
    bool     any_saturated;
    int      saturated_count;
} mimo_constraint_handler_t;

/* Robust Decoupling (L8) */
typedef struct {
    double   uncertainty_bound;
    double   regularization_rho;
    gain_matrix_t K_nominal;
    gain_matrix_t K_worst_case;
    decoupling_matrix_t D_robust;
    double   nominal_performance;
    double   worst_case_performance;
    double   robustness_margin;
    bool     is_designed;
} robust_decoupling_t;

/* Online Performance Monitor (L7) */
typedef struct {
    int      n_loops;
    double   evaluation_window;
    double   alarm_threshold_ii;
    double   current_interaction_index;
    double   interaction_index_trend;
    double   loop_performance[MIMO_MAX_SIZE];
    double   effective_rga_diagonal[MIMO_MAX_SIZE];
    double   decoupling_condition_number;
    double   overall_health_score;
    bool     alarm_interaction_high;
    bool     alarm_performance_low;
    bool     alarm_decoupling_unstable;
    bool     alarm_needs_reidentification;
    double   accumulated_time;
    int      sample_count;
    double   prev_interaction_index;
    double   ii_history[64];
    int      ii_history_idx;
    int      ii_history_count;
} decoupling_performance_monitor_t;

/* Coordinated MIMO Anti-Windup (L7) */
typedef struct {
    bool     active[MIMO_MAX_SIZE];
    double   saturated_value[MIMO_MAX_SIZE];
    double   desired_value[MIMO_MAX_SIZE];
    double   back_calc_gain[MIMO_MAX_SIZE];
    bool     global_windup;
    int      windup_count;
} mimo_antiwindup_coord_t;

/* ---- Gain-Scheduled Decoupling API ---- */
void gs_decoupler_init(gain_scheduled_decoupler_t *gs, int n_in, int n_out);
bool gs_decoupler_add_point(gain_scheduled_decoupler_t *gs,
                            double sched_val, const gain_matrix_t *K);
bool gs_decoupler_interpolate(gain_scheduled_decoupler_t *gs,
                              double sched_val, decoupling_matrix_t *D_out);

/* ---- Adaptive Decoupling API ---- */
void rls_gain_estimator_init(rls_gain_estimator_t *est,
                             int n_out, int n_in,
                             double lambda, double init_cov);
bool rls_gain_update(rls_gain_estimator_t *est,
                     const double *u, const double *y);
void rls_get_gain_estimate(const rls_gain_estimator_t *est,
                           gain_matrix_t *K_out);
void adaptive_decoupling_init(adaptive_decoupling_t *ad,
                              int n_in, int n_out,
                              double lambda, double update_per,
                              double threshold);
bool adaptive_decoupling_step(adaptive_decoupling_t *ad,
                              const double *u, const double *y,
                              double t, decoupling_matrix_t *D_out);

/* ---- Feedforward MIMO API ---- */
void mimo_disturbance_init(mimo_disturbance_model_t *dm,
                           int n_out, int n_dist);
void mimo_disturbance_set(mimo_disturbance_model_t *dm,
                          int output_idx, int dist_idx,
                          double gain, double tau, double theta);
bool mimo_feedforward_design(mimo_feedforward_t *ff,
                             const gain_matrix_t *K,
                             const mimo_disturbance_model_t *dm);
void mimo_feedforward_apply(mimo_feedforward_t *ff,
                            const double *d_measured,
                            const double *u_fb,
                            double *u_total);
bool mimo_feedforward_dynamic_design(mimo_feedforward_t *ff,
                                     const mimo_tf_model_t *G,
                                     const mimo_disturbance_model_t *dm);

/* ---- Constraint Handling API ---- */
void mimo_constraint_handler_init(mimo_constraint_handler_t *ch,
                                  int n_in,
                                  constraint_strategy_t strategy,
                                  const double *u_min,
                                  const double *u_max);
int mimo_constraint_apply(mimo_constraint_handler_t *ch,
                          const double *u_raw,
                          const decoupling_matrix_t *D,
                          double *u_out);
void mimo_constraint_set_priorities(mimo_constraint_handler_t *ch,
                                    const int *priorities);

/* ---- Robust Decoupling API ---- */
bool robust_decoupling_design(robust_decoupling_t *rb,
                              const gain_matrix_t *K,
                              double rho, double delta);
void robust_decoupling_evaluate(robust_decoupling_t *rb,
                                const gain_matrix_t *K_wc);

/* ---- Performance Monitor API ---- */
void decoupling_monitor_init(decoupling_performance_monitor_t *mon,
                             int n_loops, double eval_window,
                             double alarm_thresh);
double decoupling_monitor_update(decoupling_performance_monitor_t *mon,
                                 const gain_matrix_t *K,
                                 const decoupling_matrix_t *D,
                                 const double *errors, double Ts);
void decoupling_monitor_print_report(
    const decoupling_performance_monitor_t *mon);

/* ---- Coordinated Anti-Windup API ---- */
void mimo_antiwindup_init(mimo_antiwindup_coord_t *aw, int n_loops);
void mimo_antiwindup_coordinate(mimo_antiwindup_coord_t *aw,
                                mimo_pid_runtime_t *runtime,
                                const double *u_raw,
                                const double *u_sat,
                                double Ts);

#ifdef __cplusplus
}
#endif

#endif /* DECOUPLING_ADVANCED_H */
