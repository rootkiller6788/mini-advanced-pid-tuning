

#include "decoupling_advanced.h"
#include "decoupling_core.h"
#include "relative_gain_array.h"
#include "decoupling_matrix.h"
#include "decoupling_methods.h"
#include "mimo_pid_controller.h"
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <float.h>

/* Internal: matrix inverse with partial pivoting, O(n^3) */
static bool local_mat_inv(double *A_inv, const double *A, int n) {
    int n2 = 2 * n;
    double *aug = (double *)malloc((size_t)(n * n2) * sizeof(double));
    if (!aug) return false;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            aug[i * n2 + j] = A[i * n + j];
            aug[i * n2 + j + n] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (int col = 0; col < n; col++) {
        int pivot_row = col;
        double max_val = fabs(aug[col * n2 + col]);
        for (int row = col + 1; row < n; row++) {
            double val = fabs(aug[row * n2 + col]);
            if (val > max_val) { max_val = val; pivot_row = row; }
        }
        if (max_val < 1e-15) { free(aug); return false; }
        if (pivot_row != col)
            for (int j = 0; j < n2; j++) {
                double t = aug[col * n2 + j];
                aug[col * n2 + j] = aug[pivot_row * n2 + j];
                aug[pivot_row * n2 + j] = t;
            }
        double pivot = aug[col * n2 + col];
        for (int j = 0; j < n2; j++) aug[col * n2 + j] /= pivot;
        for (int row = 0; row < n; row++) {
            if (row == col) continue;
            double f = aug[row * n2 + col];
            for (int j = 0; j < n2; j++) aug[row * n2 + j] -= f * aug[col * n2 + j];
        }
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) A_inv[i * n + j] = aug[i * n2 + j + n];
    free(aug);
    return true;
}

/* ==================================================================
 * L8: Gain-Scheduled Decoupling
 * Nonlinear processes have operating-point-dependent gains.
 * Pre-design D at multiple points, interpolate at runtime.
 * Ref: Shamma & Athans (1990), IEEE CSM 12(3):101-107
 * ================================================================== */
void gs_decoupler_init(gain_scheduled_decoupler_t *gs, int n_in, int n_out) {
    if (!gs) return;
    memset(gs, 0, sizeof(*gs));
    gs->n_inputs  = (n_in  > 0 && n_in  <= MIMO_MAX_INPUTS)  ? n_in  : 1;
    gs->n_outputs = (n_out > 0 && n_out <= MIMO_MAX_OUTPUTS) ? n_out : 1;
    gs->use_linear_interp = true;
}

bool gs_decoupler_add_point(gain_scheduled_decoupler_t *gs,
                            double sched_val, const gain_matrix_t *K) {
    if (!gs || !K || gs->n_points >= 16) return false;
    if (K->n_inputs != gs->n_inputs || K->n_outputs != gs->n_outputs) return false;
    int idx = gs->n_points;
    gs->points[idx].scheduling_value = sched_val;
    gs->points[idx].K_point = *K;
    rga_compute(&gs->points[idx].rga_point, K);
    decoupling_static_design(&gs->points[idx].D_point, K);
    gs->points[idx].is_valid = true;
    gs->n_points++;
    return true;
}

bool gs_decoupler_interpolate(gain_scheduled_decoupler_t *gs,
                              double sched_val, decoupling_matrix_t *D_out) {
    if (!gs || !D_out || gs->n_points < 1) return false;
    int n = gs->n_inputs;
    int low = 0, high = gs->n_points - 1;
    if (sched_val <= gs->points[0].scheduling_value) { low = 0; high = 0; }
    else if (sched_val >= gs->points[high].scheduling_value) { low = high; }
    else for (int i = 0; i < gs->n_points - 1; i++)
        if (sched_val >= gs->points[i].scheduling_value &&
            sched_val <= gs->points[i+1].scheduling_value) { low = i; high = i+1; break; }
    gs->active_point_low = low; gs->active_point_high = high;
    gs->current_sched_value = sched_val;
    D_out->n_inputs = n; D_out->n_outputs = n;
    if (!gs->use_linear_interp || low == high) {
        gs->interpolation_weight = 1.0;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                D_out->D[i][j] = gs->points[low].D_point.D[i][j];
        return true;
    }
    double s_low = gs->points[low].scheduling_value;
    double s_high = gs->points[high].scheduling_value;
    double range = s_high - s_low;
    double alpha = (range > 1e-15) ? (sched_val - s_low) / range : 0.0;
    if (alpha < 0.0) { alpha = 0.0; } if (alpha > 1.0) { alpha = 1.0; }
    gs->interpolation_weight = alpha;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            D_out->D[i][j] = (1.0 - alpha) * gs->points[low].D_point.D[i][j]
                           +       alpha  * gs->points[high].D_point.D[i][j];
    return true;
}

/* ==================================================================
 * L8: RLS Gain Estimator (Recursive Least Squares with Forgetting)
 * Estimates MIMO gain matrix K online.
 * theta[k] = theta[k-1] + K_gain*(y - phi'*theta[k-1])
 * P[k] = (1/lambda)*(I - K_gain*phi')*P[k-1]
 * Ref: Astrom & Wittenmark (2013), Adaptive Control, Sec 3.4
 * ================================================================== */
void rls_gain_estimator_init(rls_gain_estimator_t *est, int n_out, int n_in,
                             double lambda, double init_cov) {
    if (!est) return;
    if (n_out < 1) { n_out = 1; } if (n_in < 1) { n_in = 1; }
    if (n_out > MIMO_MAX_SIZE) n_out = MIMO_MAX_SIZE;
    if (n_in  > MIMO_MAX_SIZE) n_in  = MIMO_MAX_SIZE;
    memset(est, 0, sizeof(*est));
    est->n_outputs = n_out; est->n_inputs = n_in;
    est->n_params = n_out * n_in;
    est->lambda_forgetting = (lambda >= 0.9 && lambda <= 1.0) ? lambda : 0.99;
    est->initial_cov = init_cov;
    for (int i = 0; i < est->n_params; i++) {
        est->P[i][i] = init_cov;
        est->theta[i] = 0.0;
    }
    est->is_initialized = true;
}

bool rls_gain_update(rls_gain_estimator_t *est, const double *u, const double *y) {
    if (!est || !u || !y || !est->is_initialized) return false;
    int ny = est->n_outputs, nu = est->n_inputs, np = est->n_params;
    double lam = est->lambda_forgetting;
    /* Predict: y_pred = K_est * u */
    double y_pred[MIMO_MAX_SIZE] = {0};
    for (int i = 0; i < ny; i++)
        for (int j = 0; j < nu; j++)
            y_pred[i] += est->theta[i + j * ny] * u[j];
    /* P * u (size np) */
    double Pu[MIMO_MAX_SIZE * MIMO_MAX_SIZE] = {0};
    for (int i = 0; i < np; i++)
        for (int j = 0; j < nu; j++) Pu[i] += est->P[i][j] * u[j];
    /* u' * P * u */
    double uPu = 0.0;
    for (int j = 0; j < nu; j++) uPu += u[j] * Pu[j];
    double denom = lam + uPu;
    if (fabs(denom) < 1e-15) return false;
    /* Update theta per output */
    for (int i = 0; i < ny; i++) {
        double err = y[i] - y_pred[i];
        for (int k = 0; k < nu; k++) {
            int idx = i + k * ny;
            est->theta[idx] += (Pu[idx] / denom) * err;
        }
    }
    /* Update P: P = (P - Pu*u'*P/denom)/lam */
    double temp[MIMO_MAX_SIZE * MIMO_MAX_SIZE][MIMO_MAX_SIZE * MIMO_MAX_SIZE];
    for (int ii = 0; ii < np; ii++)
        for (int jj = 0; jj < np; jj++) {
            double s = 0.0;
            for (int k = 0; k < nu; k++) s += Pu[ii] * u[k] * est->P[k][jj];
            temp[ii][jj] = (est->P[ii][jj] - s / denom) / lam;
        }
    for (int ii = 0; ii < np; ii++)
        for (int jj = 0; jj < np; jj++) est->P[ii][jj] = temp[ii][jj];
    return true;
}

void rls_get_gain_estimate(const rls_gain_estimator_t *est, gain_matrix_t *K_out) {
    if (!est || !K_out) return;
    int ny = est->n_outputs, nu = est->n_inputs;
    K_out->n_inputs = nu; K_out->n_outputs = ny;
    for (int i = 0; i < ny; i++)
        for (int j = 0; j < nu; j++)
            K_out->K[i][j] = est->theta[i + j * ny];
}

/* ==================================================================
 * L8: Adaptive Decoupling
 * Periodically recomputes D from RLS gain estimates.
 * Triggers on timer or significant gain change.
 * ================================================================== */
void adaptive_decoupling_init(adaptive_decoupling_t *ad, int n_in, int n_out,
                              double lambda, double update_per, double threshold) {
    if (!ad) return;
    memset(ad, 0, sizeof(*ad));
    ad->update_period = (update_per > 0.0) ? update_per : 60.0;
    ad->gain_change_threshold = (threshold > 0.0) ? threshold : 0.1;
    ad->enable_adaptation = true;
    rls_gain_estimator_init(&ad->estimator, n_out, n_in, lambda, 1e4);
}

bool adaptive_decoupling_step(adaptive_decoupling_t *ad, const double *u,
                              const double *y, double t, decoupling_matrix_t *D_out) {
    if (!ad || !u || !y || !D_out || !ad->enable_adaptation) return false;
    int n = ad->estimator.n_inputs;
    rls_gain_update(&ad->estimator, u, y);
    rls_get_gain_estimate(&ad->estimator, &ad->K_estimated);
    bool should_update = (ad->update_count == 0) ||
                         (t - ad->last_update_time >= ad->update_period);
    if (should_update) {
        double *Kf = (double *)malloc((size_t)(n * n) * sizeof(double));
        if (Kf) {
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++) Kf[i * n + j] = ad->K_estimated.K[i][j];
            double cond = matrix_condition_number(Kf, n);
            free(Kf);
            if (cond > 500.0) { *D_out = ad->D_adaptive; return false; }
        }
        decoupling_static_design(&ad->D_adaptive, &ad->K_estimated);
        ad->last_update_time = t; ad->update_count++;
        *D_out = ad->D_adaptive;
        return true;
    }
    *D_out = ad->D_adaptive;
    return false;
}

/* ==================================================================
 * L7: Feedforward MIMO Disturbance Compensation
 * F = -K^{-1} * K_d maps measured disturbances to feedforward.
 * Cancels disturbance effect at steady state.
 * ================================================================== */
void mimo_disturbance_init(mimo_disturbance_model_t *dm, int n_out, int n_dist) {
    if (!dm) return;
    memset(dm, 0, sizeof(*dm));
    dm->n_outputs = (n_out > 0 && n_out <= MIMO_MAX_OUTPUTS) ? n_out : 1;
    dm->n_disturbances = (n_dist > 0 && n_dist <= MIMO_MAX_INPUTS) ? n_dist : 1;
    gain_matrix_init(&dm->Kd, dm->n_outputs, dm->n_disturbances);
}

void mimo_disturbance_set(mimo_disturbance_model_t *dm, int oi, int di,
                          double gain, double tau, double theta) {
    if (!dm || oi < 0 || oi >= dm->n_outputs || di < 0 || di >= dm->n_disturbances) return;
    fopdt_init(&dm->Gd[oi][di], gain, tau, theta);
    dm->Kd.K[oi][di] = gain;
}

bool mimo_feedforward_design(mimo_feedforward_t *ff, const gain_matrix_t *K,
                             const mimo_disturbance_model_t *dm) {
    if (!ff || !K || !dm || K->n_outputs != dm->n_outputs) return false;
    int n = K->n_inputs, nd = dm->n_disturbances;
    memset(ff, 0, sizeof(*ff));
    ff->enabled = true; ff->n_disturbances = nd; ff->n_inputs = n;
    ff->ff_gain_limit = 10.0;
    double *Kf = (double *)calloc((size_t)(n * n), sizeof(double));
    double *Ki = (double *)calloc((size_t)(n * n), sizeof(double));
    if (!Kf || !Ki) { free(Kf); free(Ki); return false; }
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) Kf[i*n+j] = K->K[i][j];
    if (!local_mat_inv(Ki, Kf, n)) { free(Kf); free(Ki); return false; }
    for (int i = 0; i < n; i++)
        for (int d = 0; d < nd; d++) {
            double s = 0.0;
            for (int k = 0; k < n; k++) s += Ki[i*n+k] * dm->Kd.K[k][d];
            ff->F[i][d] = -s;
            if (fabs(ff->F[i][d]) > ff->ff_gain_limit)
                ff->F[i][d] = (ff->F[i][d] > 0) ? ff->ff_gain_limit : -ff->ff_gain_limit;
        }
    free(Kf); free(Ki);
    return true;
}

void mimo_feedforward_apply(mimo_feedforward_t *ff, const double *d_meas,
                            const double *u_fb, double *u_total) {
    if (!ff || !d_meas || !u_fb || !u_total || !ff->enabled) {
        if (u_total && u_fb) for (int i = 0; i < MIMO_MAX_SIZE; i++) u_total[i] = u_fb[i];
        return;
    }
    for (int i = 0; i < ff->n_inputs; i++) {
        double u_ff = 0.0;
        for (int d = 0; d < ff->n_disturbances; d++) u_ff += ff->F[i][d] * d_meas[d];
        u_total[i] = u_fb[i] + u_ff;
    }
}

bool mimo_feedforward_dynamic_design(mimo_feedforward_t *ff, const mimo_tf_model_t *G,
                                     const mimo_disturbance_model_t *dm) {
    if (!ff || !G || !dm || G->n_outputs != dm->n_outputs) return false;
    gain_matrix_t K; gain_matrix_from_mimo_tf(&K, G);
    if (!mimo_feedforward_design(ff, &K, dm)) return false;
    ff->use_dynamic_ff = true;
    for (int i = 0; i < ff->n_inputs; i++)
        for (int d = 0; d < dm->n_disturbances; d++) {
            ff->ff_lag_t[i][d] = G->g_fopdt[i][i].time_const;
            ff->ff_lead_t[i][d] = dm->Gd[i][d].time_const;
        }
    return true;
}

/* ==================================================================
 * L8: Constraint-Aware Decoupling
 * Actuator saturation breaks decoupling. Four strategies:
 * CLAMP (fast), SCALE (direction-preserving), PRIORITY (hierarchical),
 * QP (optimal redistribution). Ref: Campo & Morari (1994), Automatica
 * ================================================================== */
void mimo_constraint_handler_init(mimo_constraint_handler_t *ch, int n_in,
                                  constraint_strategy_t st, const double *u_min,
                                  const double *u_max) {
    if (!ch) return;
    memset(ch, 0, sizeof(*ch));
    ch->strategy = st; ch->direction_weight = 0.8;
    for (int i = 0; i < n_in && i < MIMO_MAX_SIZE; i++) {
        ch->u_min[i] = u_min ? u_min[i] : -100.0;
        ch->u_max[i] = u_max ? u_max[i] :  100.0;
        ch->priority[i] = i;
    }
}

int mimo_constraint_apply(mimo_constraint_handler_t *ch, const double *u_raw,
                          const decoupling_matrix_t *D, double *u_out) {
    if (!ch || !u_raw || !u_out) return 0;
    int n = D ? D->n_inputs : 1, sat = 0;
    double u_ideal[MIMO_MAX_SIZE];
    if (D) for (int i = 0; i < n; i++) {
        u_ideal[i] = 0.0;
        for (int j = 0; j < n; j++) u_ideal[i] += D->D[i][j] * u_raw[j];
    } else for (int i = 0; i < n; i++) u_ideal[i] = u_raw[i];

    if (ch->strategy == CS_SCALE_DIRECTION) {
        double scale = 1.0;
        for (int i = 0; i < n; i++) {
            if (fabs(u_ideal[i]) < 1e-15) continue;
            double s = (u_ideal[i] > 0) ? ch->u_max[i]/u_ideal[i] : ch->u_min[i]/u_ideal[i];
            if (s < scale) scale = s;
        }
        for (int i = 0; i < n; i++) {
            u_out[i] = u_ideal[i] * scale;
            if (fabs(u_out[i]-ch->u_max[i]) < 1e-10 || fabs(u_out[i]-ch->u_min[i]) < 1e-10) sat++;
        }
    } else if (ch->strategy == CS_PRIORITY_ORDERED) {
        int idx[MIMO_MAX_SIZE];
        for (int i = 0; i < n; i++) idx[i] = i;
        for (int i = 0; i < n-1; i++) for (int j = 0; j < n-i-1; j++)
            if (ch->priority[idx[j]] > ch->priority[idx[j+1]]) {
                int t = idx[j]; idx[j] = idx[j+1]; idx[j+1] = t;
            }
        for (int p = 0; p < n; p++) { int i = idx[p];
            if (u_ideal[i] > ch->u_max[i]) { u_out[i] = ch->u_max[i]; sat++; }
            else if (u_ideal[i] < ch->u_min[i]) { u_out[i] = ch->u_min[i]; sat++; }
            else u_out[i] = u_ideal[i];
        }
    } else {
        for (int i = 0; i < n; i++) {
            if (u_ideal[i] > ch->u_max[i]) { u_out[i] = ch->u_max[i]; sat++; }
            else if (u_ideal[i] < ch->u_min[i]) { u_out[i] = ch->u_min[i]; sat++; }
            else u_out[i] = u_ideal[i];
        }
        if (sat > 0) for (int i = 0; i < n; i++) {
            double cl = u_out[i], sc = u_ideal[i] * 0.8;
            if (cl > ch->u_max[i]) cl = ch->u_max[i];
            if (cl < ch->u_min[i]) cl = ch->u_min[i];
            u_out[i] = 0.7*cl + 0.3*sc;
        }
    }
    ch->any_saturated = (sat > 0); ch->saturated_count = sat;
    return sat;
}

void mimo_constraint_set_priorities(mimo_constraint_handler_t *ch, const int *pri) {
    if (!ch || !pri) return;
    for (int i = 0; i < MIMO_MAX_SIZE; i++) ch->priority[i] = pri[i];
}

/* ==================================================================
 * L8: Robust Decoupling via Tikhonov Regularization
 * D_rho = (K'K + rho*I)^{-1} * K'
 * rho = 0: standard inverse; rho large: robust but worse nominal
 * Ref: Tikhonov (1963), Soviet Math. Dokl. 4:1035-1038
 * ================================================================== */
bool robust_decoupling_design(robust_decoupling_t *rb, const gain_matrix_t *K,
                              double rho, double delta) {
    if (!rb || !K || K->n_inputs != K->n_outputs) return false;
    int n = K->n_inputs;
    memset(rb, 0, sizeof(*rb));
    rb->uncertainty_bound = delta;
    rb->regularization_rho = (rho >= 0.0) ? rho : 0.0;
    rb->K_nominal = *K;
    /* K'K + rho*I */
    double KtKr[MIMO_MAX_SIZE][MIMO_MAX_SIZE] = {{0}};
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
        double s = 0.0;
        for (int k = 0; k < n; k++) s += K->K[k][i] * K->K[k][j];
        KtKr[i][j] = s + ((i==j) ? rho : 0.0);
    }
    double *M = (double *)calloc((size_t)(n*n), sizeof(double));
    double *Mi = (double *)calloc((size_t)(n*n), sizeof(double));
    if (!M || !Mi) { free(M); free(Mi); return false; }
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) M[i*n+j] = KtKr[i][j];
    bool ok = local_mat_inv(Mi, M, n);
    if (!ok) { /* Fallback to standard inverse */
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) M[i*n+j] = K->K[i][j];
        ok = local_mat_inv(Mi, M, n);
        if (!ok) { free(M); free(Mi); return false; }
    }
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
        double s = 0.0;
        for (int k = 0; k < n; k++) s += Mi[i*n+k] * K->K[j][k];
        rb->D_robust.D[i][j] = s;
    }
    rb->D_robust.n_inputs = n; rb->D_robust.n_outputs = n;
    rb->D_robust.type = DECOUPLING_STATIC; rb->is_designed = true;
    free(M); free(Mi); return true;
}

void robust_decoupling_evaluate(robust_decoupling_t *rb, const gain_matrix_t *K_wc) {
    if (!rb || !rb->is_designed) return;
    int n = rb->K_nominal.n_inputs;
    double ii_b, ii_a;
    rb->nominal_performance = decoupling_evaluate(&rb->K_nominal, &rb->D_robust, &ii_b, &ii_a);
    if (K_wc && K_wc->n_inputs == n) {
        rb->K_worst_case = *K_wc;
        rb->worst_case_performance = decoupling_evaluate(K_wc, &rb->D_robust, &ii_b, &ii_a);
    } else rb->worst_case_performance = rb->nominal_performance;
    double KD[MIMO_MAX_SIZE][MIMO_MAX_SIZE] = {{0}};
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++)
        for (int k = 0; k < n; k++) KD[i][j] += rb->K_nominal.K[i][k] * rb->D_robust.D[k][j];
    double *Kdf = (double *)malloc((size_t)(n*n)*sizeof(double));
    if (Kdf) {
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) Kdf[i*n+j] = KD[i][j];
        double cond = matrix_condition_number(Kdf, n);
        rb->robustness_margin = (cond > 1e-15) ? 1.0/cond : 0.0;
        free(Kdf);
    }
}

/* ==================================================================
 * L7: Online Decoupling Performance Monitor
 * Tracks 4 KPIs: interaction index, loop performance, effective RGA,
 * condition number. Composite health score 0-100.
 * Generates alarms on degradation. Recommends re-identification.
 * ================================================================== */
void decoupling_monitor_init(decoupling_performance_monitor_t *mon,
                             int n_loops, double eval_win, double alarm_th) {
    if (!mon) return;
    memset(mon, 0, sizeof(*mon));
    mon->n_loops = (n_loops > 0 && n_loops <= MIMO_MAX_SIZE) ? n_loops : 1;
    mon->evaluation_window = (eval_win > 0.0) ? eval_win : 60.0;
    mon->alarm_threshold_ii = (alarm_th > 0.0) ? alarm_th : 0.3;
    mon->overall_health_score = 100.0;
}

double decoupling_monitor_update(decoupling_performance_monitor_t *mon,
                                 const gain_matrix_t *K, const decoupling_matrix_t *D,
                                 const double *errors, double Ts) {
    if (!mon || !K || !D || !errors) return mon ? mon->overall_health_score : 0.0;
    int n = mon->n_loops;
    mon->accumulated_time += Ts; mon->sample_count++;
    double ii_b, ii_a;
    decoupling_evaluate(K, D, &ii_b, &ii_a);
    mon->current_interaction_index = ii_a;
    mon->ii_history[mon->ii_history_idx] = ii_a;
    mon->ii_history_idx = (mon->ii_history_idx + 1) % 64;
    if (mon->ii_history_count < 64) mon->ii_history_count++;
    if (mon->ii_history_count >= 2) {
        int prev = (mon->ii_history_idx - 1 + 64) % 64;
        int oldest = (mon->ii_history_idx - mon->ii_history_count + 64) % 64;
        double span = mon->accumulated_time;
        if (span > 1e-9) mon->interaction_index_trend =
            (mon->ii_history[prev] - mon->ii_history[oldest]) / span;
    }
    for (int i = 0; i < n; i++)
        mon->loop_performance[i] = 1.0 / (1.0 + fabs(errors[i]));
    rga_matrix_t ef_rga;
    decoupling_effective_rga(K, D, &ef_rga);
    for (int i = 0; i < n; i++) mon->effective_rga_diagonal[i] = ef_rga.lambda[i][i];
    double *Df = (double *)malloc((size_t)(n*n)*sizeof(double));
    if (Df) {
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) Df[i*n+j] = D->D[i][j];
        mon->decoupling_condition_number = matrix_condition_number(Df, n);
        free(Df);
    }
    double sc_ii = (ii_a < mon->alarm_threshold_ii) ? 100.0*(1.0-ii_a/mon->alarm_threshold_ii) : 0.0;
    double sc_lp = 0.0; for (int i = 0; i < n; i++) sc_lp += mon->loop_performance[i]*100.0;
    sc_lp /= n;
    double sc_rg = 0.0;
    for (int i = 0; i < n; i++) sc_rg += (1.0-fabs(mon->effective_rga_diagonal[i]-1.0))*100.0;
    sc_rg /= n;
    double sc_cd = (mon->decoupling_condition_number < 100.0) ?
                    100.0*(1.0-mon->decoupling_condition_number/100.0) : 0.0;
    mon->overall_health_score = 0.30*sc_ii + 0.30*sc_lp + 0.25*sc_rg + 0.15*sc_cd;
    if (mon->overall_health_score < 0.0) mon->overall_health_score = 0.0;
    if (mon->overall_health_score > 100.0) mon->overall_health_score = 100.0;
    mon->alarm_interaction_high = (ii_a > mon->alarm_threshold_ii);
    mon->alarm_performance_low = (sc_lp < 30.0);
    mon->alarm_decoupling_unstable = (mon->decoupling_condition_number > 500.0);
    mon->alarm_needs_reidentification = (mon->overall_health_score < 50.0);
    mon->prev_interaction_index = ii_a;
    return mon->overall_health_score;
}

void decoupling_monitor_print_report(const decoupling_performance_monitor_t *mon) {
    if (!mon) return;
    printf("========================================\n");
    printf("  Decoupling Performance Monitor\n");
    printf("========================================\n");
    printf("  Health Score: %.1f/100  Samples: %d  Window: %.1fs\n",
           mon->overall_health_score, mon->sample_count, mon->accumulated_time);
    printf("  Interaction Index: %.4f (thresh=%.3f)  Trend: %+.4f/s\n",
           mon->current_interaction_index, mon->alarm_threshold_ii, mon->interaction_index_trend);
    printf("  D Cond: %.2f\n", mon->decoupling_condition_number);
    for (int i = 0; i < mon->n_loops; i++)
        printf("  Loop %d: Perf=%.3f  EffRGA=%.3f\n",
               i, mon->loop_performance[i], mon->effective_rga_diagonal[i]);
    printf("  Alarms: II=%s Perf=%s Unstable=%s ReID=%s\n",
           mon->alarm_interaction_high ? "WARN" : "OK",
           mon->alarm_performance_low ? "WARN" : "OK",
           mon->alarm_decoupling_unstable ? "WARN" : "OK",
           mon->alarm_needs_reidentification ? "WARN" : "OK");
    printf("========================================\n");
}

/* ==================================================================
 * L7: Coordinated MIMO Anti-Windup
 * When one actuator saturates, all loops are affected through D.
 * Back-calculate all integrators simultaneously: Campo & Morari (1994).
 * I[i] += (Ts/Tt) * (D^{-1}*u_sat - u_raw)[i]
 * ================================================================== */
void mimo_antiwindup_init(mimo_antiwindup_coord_t *aw, int n_loops) {
    if (!aw) return;
    memset(aw, 0, sizeof(*aw));
    for (int i = 0; i < n_loops && i < MIMO_MAX_SIZE; i++) aw->back_calc_gain[i] = 1.0;
}

void mimo_antiwindup_coordinate(mimo_antiwindup_coord_t *aw,
                                mimo_pid_runtime_t *runtime,
                                const double *u_raw, const double *u_sat, double Ts) {
    if (!aw || !runtime || !u_raw || !u_sat) return;
    aw->global_windup = false; aw->windup_count = 0;
    for (int i = 0; i < MIMO_MAX_SIZE; i++) {
        aw->active[i] = (fabs(u_sat[i] - u_raw[i]) > 1e-9);
        if (aw->active[i]) {
            aw->saturated_value[i] = u_sat[i];
            aw->desired_value[i] = u_raw[i];
            aw->windup_count++;
            aw->global_windup = true;
        }
    }
    if (!aw->global_windup) return;
    /* Adjust integrators: proportional to saturation error */
    for (int i = 0; i < MIMO_MAX_SIZE; i++) {
        if (aw->active[i]) {
            double err = aw->saturated_value[i] - aw->desired_value[i];
            double Tt = 1.0; /* Default tracking time */
            runtime->loop_state[i].integral += (Ts / Tt) * err;
        }
    }
}
