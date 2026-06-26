/**
 * mini-vrmft-data-driven-pid -- Recursive VRFT & Adaptive Extensions
 *
 * Implements:
 *   - Recursive Least Squares (RLS) with exponential forgetting
 *   - Recursive VRFT tracker (sample-by-sample PID update)
 *   - Iterative VRFT (batch-to-batch refinement)
 *   - CUSUM change detection
 *
 * Reference: Ljung & Soderstrom (1983), Astrom & Wittenmark (2013)
 */

#include "vrmft_recursive.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* =========================================================================
 * L5: Recursive Least Squares (RLS) Implementation
 *
 * Standard RLS with exponential forgetting factor lambda:
 *
 *   theta(t) = theta(t-1) + K(t) * (y(t) - phi(t)^T * theta(t-1))
 *   K(t)     = P(t-1) * phi(t) / (lambda + phi(t)^T * P(t-1) * phi(t))
 *   P(t)     = (I - K(t) * phi(t)^T) * P(t-1) / lambda
 *
 * Complexity: O(p^2) per update.
 * Reference: Ljung (1999), Section 11.2.
 * ========================================================================= */

int vrmft_rls_init(int p, double lambda, double delta, VRMFTRLSState *state) {
    if (!state || p < 1 || p > 10 || lambda <= 0.0 || lambda > 1.0) return -1;

    state->p = p;
    state->lambda = lambda;
    state->initialized = 0;

    state->theta = (double *)calloc((size_t)p, sizeof(double));
    state->P     = (double *)calloc((size_t)(p * p), sizeof(double));
    state->K     = (double *)calloc((size_t)p, sizeof(double));
    state->work  = (double *)calloc((size_t)(p * p), sizeof(double));

    if (!state->theta || !state->P || !state->K || !state->work) {
        vrmft_rls_free(state);
        return -1;
    }

    /* P(0) = delta * I */
    for (int i = 0; i < p; i++) {
        state->P[i * p + i] = delta;
    }
    state->initialized = 1;
    return 0;
}

int vrmft_rls_update(VRMFTRLSState *state, const double *phi, double y) {
    if (!state || !phi || !state->initialized) return -1;

    int p = state->p;
    double lambda = state->lambda;

    /* Step 1: Compute prediction error */
    double y_hat = 0.0;
    for (int i = 0; i < p; i++) y_hat += phi[i] * state->theta[i];
    double e = y - y_hat;

    /* Step 2: Compute P * phi (stored in K temporarily) */
    for (int i = 0; i < p; i++) {
        state->K[i] = 0.0;
        for (int j = 0; j < p; j++) {
            state->K[i] += state->P[i * p + j] * phi[j];
        }
    }

    /* Step 3: Compute denominator S = lambda + phi^T * P * phi */
    double S = lambda;
    for (int i = 0; i < p; i++) S += phi[i] * state->K[i];

    if (fabs(S) < 1e-15) return -1; /* avoid division by zero */

    /* Step 4: Kalman gain K = P * phi / S */
    for (int i = 0; i < p; i++) state->K[i] /= S;

    /* Step 5: Update theta */
    for (int i = 0; i < p; i++) state->theta[i] += state->K[i] * e;

    /* Step 6: Update covariance P = (I - K*phi^T) * P / lambda */
    /* Compute temp = K * phi^T (p x p matrix) */
    for (int i = 0; i < p; i++) {
        for (int j = 0; j < p; j++) {
            state->work[i * p + j] = state->K[i] * phi[j];
        }
    }

    /* P_new = (I - K*phi^T) * P / lambda */
    for (int i = 0; i < p; i++) {
        for (int j = 0; j < p; j++) {
            double sum = 0.0;
            for (int k = 0; k < p; k++) {
                double ik = (i == k) ? 1.0 : 0.0;
                sum += (ik - state->work[i * p + k]) * state->P[k * p + j];
            }
            state->work[i * p + j] = sum / lambda;
        }
    }

    /* Copy work back to P */
    for (int i = 0; i < p * p; i++) state->P[i] = state->work[i];

    return 0;
}

void vrmft_rls_free(VRMFTRLSState *state) {
    if (!state) return;
    free(state->theta); state->theta = NULL;
    free(state->P);     state->P = NULL;
    free(state->K);     state->K = NULL;
    free(state->work);  state->work = NULL;
    state->initialized = 0;
}

/* =========================================================================
 * L5: Recursive VRFT Tracker
 *
 * Processes data sample-by-sample, updating PID gains online.
 * Each new {u(t), y(t)} pair updates the RLS estimate.
 * ========================================================================= */

int vrmft_recursive_init(const VRMFTRecursiveConfig *cfg,
                         VRMFTRecursiveTracker *tracker) {
    if (!cfg || !tracker) return -1;

    memset(tracker, 0, sizeof(VRMFTRecursiveTracker));
    tracker->cfg = *cfg;

    int p = (cfg->batch_config.controller_type == 0) ? 2 : 3;
    int ret = vrmft_rls_init(p, cfg->lambda, cfg->delta, &tracker->rls);
    if (ret != 0) return ret;

    tracker->current_pid.Kp = 0.0;
    tracker->current_pid.Ki = 0.0;
    tracker->current_pid.Kd = 0.0;
    tracker->current_pid.Ts = (cfg->batch_config.Ts > 0.0)
                              ? cfg->batch_config.Ts : 0.01;

    return 0;
}

int vrmft_recursive_update(VRMFTRecursiveTracker *tracker,
                           double u, double y) {
    if (!tracker || !tracker->rls.initialized) return -1;

    int p = tracker->rls.p;
    VRMFTConfig *cfg = &tracker->cfg.batch_config;
    double Ts = tracker->current_pid.Ts;
    if (Ts <= 0.0) return -1;

    /* Warmup: skip initial samples to let filters settle */
    tracker->t++;
    if (tracker->t < (size_t)tracker->cfg.warmup) return 0;

    /* Build regression vector phi(t) from current sample.
     * Simplified: use direct virtual error computation.
     *
     * For online VRFT, we need to maintain the pre-filter state.
     * We approximate eL_bar(t) using the reference model.
     */
    double a = exp(-Ts / cfg->tau_d);
    double oma = 1.0 - a;
    if (oma < 1e-12) return -1;

    /* Compute eL_bar for current sample via the recurrence */
    static double y_prev = 0.0;
    static double d1_prev = 0.0, el_prev = 0.0;

    if (tracker->t == (size_t)tracker->cfg.warmup + 1) {
        /* Initialize static states */
        y_prev = y;
        d1_prev = 0.0; el_prev = 0.0;
    }

    /* Apply T_d^{-1}: y_tilde(t) = (y(t) - a*y(t-1)) / (1-a) */
    double y_tilde = (tracker->t <= (size_t)tracker->cfg.warmup + 1)
                     ? y / oma
                     : (y - a * y_prev) / oma;

    double d = y_tilde - y;
    double alpha = cfg->use_prefilter ? cfg->filter_alpha : 0.0;
    double gain = 1.0 - alpha;

    /* Double EWMA for eL_bar */
    double d1 = gain * d + alpha * d1_prev;
    double el_bar = gain * d1 + alpha * el_prev;

    /* Build regressor phi = [el_bar, integral_el, derivative_el] */
    double phi[3];
    phi[0] = el_bar;
    tracker->integral_el += Ts * el_bar;
    phi[1] = tracker->integral_el;
    phi[2] = (p >= 3) ? ((el_bar - tracker->eL_bar_prev) / Ts) : 0.0;

    /* RLS update with target = u(t) */
    vrmft_rls_update(&tracker->rls, phi, u);

    /* Extract PID */
    tracker->current_pid.Kp = tracker->rls.theta[0];
    tracker->current_pid.Ki = tracker->rls.theta[1];
    if (p >= 3) tracker->current_pid.Kd = tracker->rls.theta[2];

    /* Update states */
    y_prev = y;
    d1_prev = d1; el_prev = el_bar;
    tracker->eL_bar_prev = el_bar;

    return 0;
}

void vrmft_recursive_get_pid(const VRMFTRecursiveTracker *tracker,
                             VRMFTPIDParams *pid) {
    if (!tracker || !pid) return;
    *pid = tracker->current_pid;
}

int vrmft_recursive_batch(const VRMFTDataset *data,
                          const VRMFTRecursiveConfig *cfg,
                          double *theta_history,
                          VRMFTPIDParams *final_pid) {
    if (!data || !cfg || !final_pid) return -1;
    size_t N = data->N;

    VRMFTRecursiveTracker tracker;
    int ret = vrmft_recursive_init(cfg, &tracker);
    if (ret != 0) return ret;

    for (size_t i = 0; i < N; i++) {
        vrmft_recursive_update(&tracker, data->u[i], data->y[i]);

        if (theta_history) {
            int p = tracker.rls.p;
            for (int j = 0; j < p; j++) {
                theta_history[i * p + j] = tracker.rls.theta[j];
            }
        }
    }

    *final_pid = tracker.current_pid;
    vrmft_recursive_free(&tracker);
    return 0;
}

/* =========================================================================
 * L5: Iterative VRFT — Batch-to-Batch Refinement
 *
 * Repeated VRFT with closed-loop data from the current controller.
 * Each iteration: collect data -> VRFT -> update controller -> repeat.
 * This addresses the closed-loop bias issue through iteration.
 * ========================================================================= */

int vrmft_iterative_tune(double K, double tau, double L,
                         const VRMFTConfig *config,
                         int max_iter, double tol,
                         VRMFTIterativeResult *result) {
    if (!config || !result || max_iter < 1) return -1;

    memset(result, 0, sizeof(VRMFTIterativeResult));
    result->J_history = (double *)calloc((size_t)max_iter, sizeof(double));
    if (!result->J_history) return -1;

    size_t N = 1000;
    double Ts = (config->Ts > 0.0) ? config->Ts : 0.05;
    double prbs_amp = 1.0;

    /* Initial PID: small proportional gain */
    VRMFTPIDParams pid_curr;
    pid_curr.Kp = 0.5; pid_curr.Ki = 0.1; pid_curr.Kd = 0.0; pid_curr.Ts = Ts;

    double J_prev = 1e12;

    for (int iter = 0; iter < max_iter; iter++) {
        /* Generate closed-loop dataset with current controller */
        VRMFTDataset data = vrmft_dataset_alloc(N);
        if (data.N != N) break;

        /* PRBS excitation added to the PID output */
        double *prbs = (double *)malloc(N * sizeof(double));
        if (!prbs) { vrmft_dataset_free(&data); break; }
        vrmft_prbs(N, prbs_amp, 0, prbs);

        /* Simulate closed loop: PID + FOPDT plant */
        double a = exp(-Ts / tau), b = K * (1.0 - a);
        int ds = (int)ceil(L / Ts); if (ds < 0) ds = 0;
        size_t bs = (size_t)ds + 1;
        double *db = (double *)calloc(bs, sizeof(double));
        if (!db) { free(prbs); vrmft_dataset_free(&data); break; }

        VRMFTPIDState st; vrmft_pid_state_init(&st);
        double yc = 0.0, uc = 0.0;
        for (size_t i = 0; i < N; i++) {
            double du = vrmft_pid_velocity_update(&pid_curr, &st, 0.0, yc);
            uc += du + prbs[i];  /* add PRBS excitation */
            data.u[i] = uc;
            data.y[i] = yc;
            data.t[i] = (double)i * Ts;
            db[i % bs] = uc;
            size_t di = (i >= (size_t)ds) ? ((i - ds) % bs) : 0;
            double ud = (i >= (size_t)ds) ? db[di] : 0.0;
            yc = a * yc + b * ud;
        }
        data.Ts = Ts;
        free(prbs); free(db);

        /* Run VRFT on the collected data */
        VRMFTResult vr;
        int ret = vrmft_tune(&data, config, &vr);
        if (ret == 0 && vr.converged) {
            pid_curr = vr.pid;
            result->J_history[iter] = vr.J_opt;
            result->iterations = iter + 1;

            /* Check convergence */
            if (fabs(vr.J_opt - J_prev) / (J_prev + 1e-12) < tol) {
                result->converged = 1;
                vrmft_dataset_free(&data);
                break;
            }
            J_prev = vr.J_opt;
        }

        vrmft_dataset_free(&data);
    }

    result->pid = pid_curr;
    return 0;
}

void vrmft_iterative_free(VRMFTIterativeResult *result) {
    if (!result) return;
    free(result->J_history);
    result->J_history = NULL;
    result->iterations = 0;
}

/* =========================================================================
 * L8: CUSUM Change Detection
 *
 * Monitors prediction error for sustained shifts:
 *   g+(t) = max(0, g+(t-1) + e(t) - beta)
 *   g-(t) = max(0, g-(t-1) - e(t) - beta)
 *
 * Detects when |g| > h. Used for adaptive VRFT to trigger
 * re-identification when the process changes.
 * Reference: Basseville & Nikiforov (1993).
 * ========================================================================= */
int vrmft_detect_change(double error, double beta, double h,
                        double *g_plus, double *g_minus) {
    if (!g_plus || !g_minus) return 0;

    *g_plus  = (*g_plus  + error - beta);
    *g_minus = (*g_minus - error - beta);

    if (*g_plus < 0.0)  *g_plus  = 0.0;
    if (*g_minus < 0.0) *g_minus = 0.0;

    return (*g_plus > h || *g_minus > h) ? 1 : 0;
}

void vrmft_recursive_free(VRMFTRecursiveTracker *tracker) {
    if (!tracker) return;
    vrmft_rls_free(&tracker->rls);
}