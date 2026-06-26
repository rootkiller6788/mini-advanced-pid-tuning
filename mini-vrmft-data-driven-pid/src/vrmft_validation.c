/**
 * mini-vrmft-data-driven-pid -- VRFT Validation & Cross-Validation
 *
 * Implements:
 *   - K-fold cross-validation for VRFT
 *   - Monte Carlo uncertainty quantification
 *   - Step-response evaluation (rise time, settling time, overshoot)
 *   - VAF (Variance Accounted For), NRMSE
 *   - Outlier detection (MAD-based)
 *   - Regularization suggestion
 *
 * Reference: Hastie, Tibshirani, Friedman (2009), Formentin et al. (2014)
 */

#include "vrmft_validation.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* =========================================================================
 * L5: K-Fold Cross-Validation for VRFT
 *
 * Partition dataset into K contiguous blocks. For each fold:
 *   - Train on K-1 blocks, validate on held-out block
 *   - Compute validation cost J_valid
 *
 * This estimates the expected generalization error and detects
 * overfitting to the specific experimental conditions.
 * ========================================================================= */
int vrmft_cross_validate(const VRMFTDataset *data,
                         const VRMFTConfig  *config,
                         const VRMFTCVConfig *cv_cfg,
                         VRMFTCVResult *result) {
    if (!data || !config || !cv_cfg || !result) return -1;
    int K = cv_cfg->k_folds;
    if (K < 2 || K > (int)data->N / 2) return -1;

    memset(result, 0, sizeof(VRMFTCVResult));
    result->k_folds = K;
    result->folds = (VRMFTCVFold *)calloc((size_t)K, sizeof(VRMFTCVFold));
    if (!result->folds) return -1;

    size_t N = data->N;
    size_t fold_size = N / (size_t)K;

    for (int k = 0; k < K; k++) {
        size_t v_start = (size_t)k * fold_size;
        size_t v_end = (k == K - 1) ? N : v_start + fold_size;
        size_t v_N = v_end - v_start;

        /* Build training dataset (all except fold k) */
        size_t t_N = N - v_N;
        VRMFTDataset train_data = vrmft_dataset_alloc(t_N);
        if (train_data.N != t_N) continue;

        size_t idx = 0;
        for (size_t i = 0; i < N; i++) {
            if (i >= v_start && i < v_end) continue; /* skip validation fold */
            train_data.u[idx] = data->u[i];
            train_data.y[idx] = data->y[i];
            train_data.t[idx] = data->t[i];
            idx++;
        }
        train_data.Ts = data->Ts;

        /* Train on fold */
        VRMFTResult vrft_result;
        int ret = vrmft_tune(&train_data, config, &vrft_result);
        if (ret == 0) {
            result->folds[k].pid = vrft_result.pid;

            /* Compute cost on training set */
            result->folds[k].J_train = vrft_result.J_opt;

            /* Compute cost on validation set */
            VRMFTDataset valid_data;
            valid_data.u = data->u + v_start;
            valid_data.y = data->y + v_start;
            valid_data.t = data->t + v_start;
            valid_data.N = v_N;
            valid_data.Ts = data->Ts;

            int n_params = (config->controller_type == 0) ? 2 : 3;
            double theta[3] = {vrft_result.pid.Kp, vrft_result.pid.Ki,
                               (n_params >= 3) ? vrft_result.pid.Kd : 0.0};
            result->folds[k].J_valid = vrmft_compute_cost(&valid_data, config,
                                                          theta, n_params);

            /* ISE/IAE on validation step response (using all-ones setpoint) */
            double *sp = (double *)malloc(v_N * sizeof(double));
            double *y_sim = (double *)malloc(v_N * sizeof(double));
            if (sp && y_sim) {
                for (size_t i = 0; i < v_N; i++) sp[i] = 1.0;
                vrmft_simulate_closed_loop(&vrft_result.pid, sp, 0.0,
                                           v_N, y_sim, NULL);
                result->folds[k].ise = vrmft_ise(sp, y_sim, v_N, data->Ts);
                result->folds[k].iae = vrmft_iae(sp, y_sim, v_N, data->Ts);
            }
            free(sp); free(y_sim);
        }

        vrmft_dataset_free(&train_data);
    }

    /* Aggregate statistics */
    double J_sum = 0.0, J_sq = 0.0, ise_sum = 0.0, ise_sq = 0.0;
    double Kp_sum = 0.0, Ki_sum = 0.0, Kd_sum = 0.0;
    double Kp_sq = 0.0, Ki_sq = 0.0, Kd_sq = 0.0;
    int valid_folds = 0;

    for (int k = 0; k < K; k++) {
        if (result->folds[k].J_train == 0.0 && result->folds[k].J_valid == 0.0)
            continue;
        valid_folds++;
        double jv = result->folds[k].J_valid;
        J_sum += jv; J_sq += jv * jv;
        ise_sum += result->folds[k].ise; ise_sq += result->folds[k].ise * result->folds[k].ise;
        Kp_sum += result->folds[k].pid.Kp; Kp_sq += result->folds[k].pid.Kp * result->folds[k].pid.Kp;
        Ki_sum += result->folds[k].pid.Ki; Ki_sq += result->folds[k].pid.Ki * result->folds[k].pid.Ki;
        Kd_sum += result->folds[k].pid.Kd; Kd_sq += result->folds[k].pid.Kd * result->folds[k].pid.Kd;
    }

    if (valid_folds > 0) {
        double nf = (double)valid_folds;
        result->J_mean = J_sum / nf;
        result->J_std  = sqrt((J_sq - J_sum*J_sum/nf) / (nf - 1.0));
        result->ise_mean = ise_sum / nf;
        result->ise_std  = sqrt((ise_sq - ise_sum*ise_sum/nf) / (nf - 1.0));
        result->pid_mean.Kp = Kp_sum / nf;
        result->pid_std.Kp  = sqrt((Kp_sq - Kp_sum*Kp_sum/nf) / (nf - 1.0));
        result->pid_mean.Ki = Ki_sum / nf;
        result->pid_std.Ki  = sqrt((Ki_sq - Ki_sum*Ki_sum/nf) / (nf - 1.0));
        result->pid_mean.Kd = Kd_sum / nf;
        result->pid_std.Kd  = sqrt((Kd_sq - Kd_sum*Kd_sum/nf) / (nf - 1.0));
    }

    return 0;
}

/* =========================================================================
 * L5: Monte Carlo Simulation for Estimate Variability
 *
 * Generates n_trials synthetic datasets, runs VRFT on each, and
 * computes the distribution of parameter estimates. Quantifies
 * the variability of VRFT for a given plant/noise/experiment.
 * ========================================================================= */
int vrmft_monte_carlo(const VRMFTMonteCarloConfig *mc_cfg,
                      const VRMFTConfig *config,
                      VRMFTMonteCarloResult *result) {
    if (!mc_cfg || !config || !result) return -1;
    int n = mc_cfg->n_trials;
    if (n < 2) return -1;

    memset(result, 0, sizeof(VRMFTMonteCarloResult));
    result->n_trials = n;
    result->Kp_samples = (double *)calloc((size_t)n, sizeof(double));
    result->Ki_samples = (double *)calloc((size_t)n, sizeof(double));
    result->Kd_samples = (double *)calloc((size_t)n, sizeof(double));
    result->J_samples  = (double *)calloc((size_t)n, sizeof(double));
    if (!result->Kp_samples || !result->Ki_samples ||
        !result->Kd_samples || !result->J_samples) {
        vrmft_mc_result_free(result);
        return -1;
    }

    for (int trial = 0; trial < n; trial++) {
        VRMFTDataset data;
        int ret = vrmft_dataset_synthetic_fopdt(
            mc_cfg->K, mc_cfg->tau, mc_cfg->L,
            mc_cfg->N, mc_cfg->Ts, mc_cfg->prbs_amp,
            mc_cfg->noise_std, &data);
        if (ret != 0) continue;

        VRMFTResult vr;
        ret = vrmft_tune(&data, config, &vr);
        if (ret == 0 && vr.converged) {
            result->Kp_samples[trial] = vr.pid.Kp;
            result->Ki_samples[trial] = vr.pid.Ki;
            result->Kd_samples[trial] = vr.pid.Kd;
            result->J_samples[trial]  = vr.J_opt;
        }
        vrmft_dataset_free(&data);
    }

    /* Summary statistics */
    result->Kp_mean = vrmft_mean(result->Kp_samples, (size_t)n);
    result->Kp_std  = vrmft_stddev(result->Kp_samples, (size_t)n);
    result->Ki_mean = vrmft_mean(result->Ki_samples, (size_t)n);
    result->Ki_std  = vrmft_stddev(result->Ki_samples, (size_t)n);
    result->Kd_mean = vrmft_mean(result->Kd_samples, (size_t)n);
    result->Kd_std  = vrmft_stddev(result->Kd_samples, (size_t)n);
    result->J_mean  = vrmft_mean(result->J_samples, (size_t)n);
    result->J_std   = vrmft_stddev(result->J_samples, (size_t)n);

    return 0;
}

/* =========================================================================
 * L5: Step-Response Evaluation
 *
 * Computes standard step-response metrics for a PID+FOPDT system:
 *   - Rise time (10% -> 90%)
 *   - Settling time (within 2%)
 *   - Overshoot (%)
 *   - Steady-state error
 * ========================================================================= */
int vrmft_evaluate_step_response(const VRMFTPIDParams *pid,
                                 double K, double tau, double L,
                                 double Ts, size_t N,
                                 double *rise_time, double *settle_time,
                                 double *overshoot, double *ss_error) {
    if (!pid || !rise_time || !settle_time || !overshoot || !ss_error)
        return -1;
    if (N < 10 || Ts <= 0.0) return -1;

    /* Build step setpoint */
    double *sp = (double *)malloc(N * sizeof(double));
    double *y  = (double *)malloc(N * sizeof(double));
    double *u  = (double *)malloc(N * sizeof(double));
    if (!sp || !y || !u) { free(sp); free(y); free(u); return -1; }
    for (size_t i = 0; i < N; i++) sp[i] = 1.0;

    /* Simulate FOPDT with PID in closed loop */
    double a = exp(-Ts / tau), b = K * (1.0 - a);
    int ds = (int)ceil(L / Ts); if (ds < 0) ds = 0;
    size_t bs = (size_t)ds + 1;
    double *db = (double *)calloc(bs, sizeof(double));
    if (!db) { free(sp); free(y); free(u); return -1; }

    VRMFTPIDState st; vrmft_pid_state_init(&st);
    double yc = 0.0, uc = 0.0;

    for (size_t i = 0; i < N; i++) {
        double du = vrmft_pid_velocity_update(pid, &st, sp[i], yc);
        uc += du; u[i] = uc; y[i] = yc;
        db[i % bs] = uc;
        size_t di = (i >= (size_t)ds) ? ((i - ds) % bs) : 0;
        double ud = (i >= (size_t)ds) ? db[di] : 0.0;
        yc = a * yc + b * ud;
    }

    /* Find steady-state value (average of last 20%) */
    size_t ss_start = N - N / 5;
    if (ss_start >= N) ss_start = N / 2;
    double y_ss = 0.0;
    for (size_t i = ss_start; i < N; i++) y_ss += y[i];
    y_ss /= (double)(N - ss_start);
    *ss_error = fabs(1.0 - y_ss);

    /* Rise time: 10% -> 90% */
    double y_10 = 0.1 * y_ss, y_90 = 0.9 * y_ss;
    double t_10 = -1.0, t_90 = -1.0;
    for (size_t i = 1; i < N; i++) {
        if (t_10 < 0.0 && y[i-1] <= y_10 && y[i] >= y_10) t_10 = (double)i * Ts;
        if (t_90 < 0.0 && y[i-1] <= y_90 && y[i] >= y_90) t_90 = (double)i * Ts;
    }
    *rise_time = (t_10 >= 0.0 && t_90 >= 0.0) ? (t_90 - t_10) : -1.0;

    /* Settling time: within 2% of final value */
    *settle_time = -1.0;
    double band = 0.02 * y_ss;
    for (size_t i = N - 1; i > 0; i--) {
        if (fabs(y[i] - y_ss) > band) {
            *settle_time = (double)(i + 1) * Ts;
            if (*settle_time > (double)N * Ts) *settle_time = (double)N * Ts;
            break;
        }
    }

    /* Overshoot: max deviation above steady state */
    double y_max = y[0];
    for (size_t i = 1; i < N; i++) if (y[i] > y_max) y_max = y[i];
    *overshoot = (y_ss > 0.001) ? ((y_max - y_ss) / y_ss * 100.0) : 0.0;
    if (*overshoot < 0.0) *overshoot = 0.0;

    free(sp); free(y); free(u); free(db);
    return 0;
}

/* =========================================================================
 * L2: Variance Accounted For (VAF)
 * VAF = max(0, 1 - Var(y - y_hat) / Var(y)) * 100%
 * ========================================================================= */
double vrmft_vaf(const double *y, const double *y_hat, size_t N) {
    if (!y || !y_hat || N < 2) return 0.0;
    double *e = (double *)malloc(N * sizeof(double));
    if (!e) return 0.0;
    for (size_t i = 0; i < N; i++) e[i] = y[i] - y_hat[i];
    double ve = vrmft_variance(e, N);
    double vy = vrmft_variance(y, N);
    free(e);
    if (vy < 1e-30) return 100.0;
    double vaf = 100.0 * (1.0 - ve / vy);
    return (vaf > 0.0) ? vaf : 0.0;
}

/* NRMSE = RMSE / (max(y) - min(y)) */
double vrmft_nrmse(const double *y, const double *y_hat, size_t N) {
    if (!y || !y_hat || N < 2) return 0.0;
    double ymax = y[0], ymin = y[0];
    for (size_t i = 1; i < N; i++) {
        if (y[i] > ymax) ymax = y[i];
        if (y[i] < ymin) ymin = y[i];
    }
    double rng = ymax - ymin;
    if (rng < 1e-12) return 0.0;
    return vrmft_rmse(y, y_hat, N) / rng;
}

/* L4: Regularization suggestion based on condition number */
double vrmft_suggest_regularization(double cond_number, double lambda) {
    if (cond_number < 100.0) return lambda;       /* excellent */
    if (cond_number < 1000.0) return lambda * 10.0; /* moderate */
    return lambda * 100.0; /* severe — need strong regularization */
}

/* L2: Outlier detection via Median Absolute Deviation (MAD) */
int vrmft_detect_outliers(const double *x, size_t N,
                          double threshold, int *flags) {
    if (!x || N < 3) return 0;

    /* Compute median */
    double *sorted = (double *)malloc(N * sizeof(double));
    if (!sorted) return 0;
    for (size_t i = 0; i < N; i++) sorted[i] = x[i];

    /* Simple bubble sort for small N (MAD is typically on residuals) */
    for (size_t i = 0; i < N - 1; i++)
        for (size_t j = 0; j < N - i - 1; j++)
            if (sorted[j] > sorted[j+1]) {
                double t = sorted[j]; sorted[j] = sorted[j+1]; sorted[j+1] = t;
            }

    double median = (N % 2 == 1) ? sorted[N/2]
                                 : (sorted[N/2 - 1] + sorted[N/2]) / 2.0;

    /* Compute absolute deviations and their median (MAD) */
    double *abs_dev = (double *)malloc(N * sizeof(double));
    if (!abs_dev) { free(sorted); return 0; }
    for (size_t i = 0; i < N; i++) abs_dev[i] = fabs(x[i] - median);

    /* Sort abs_dev to find median */
    for (size_t i = 0; i < N - 1; i++)
        for (size_t j = 0; j < N - i - 1; j++)
            if (abs_dev[j] > abs_dev[j+1]) {
                double t = abs_dev[j]; abs_dev[j] = abs_dev[j+1]; abs_dev[j+1] = t;
            }

    double mad = (N % 2 == 1) ? abs_dev[N/2]
                              : (abs_dev[N/2 - 1] + abs_dev[N/2]) / 2.0;
    if (mad < 1e-12) mad = 1e-12;

    free(sorted);
    int count = 0;
    for (size_t i = 0; i < N; i++) {
        int is_outlier = (fabs(x[i] - median) / mad > threshold) ? 1 : 0;
        if (flags) flags[i] = is_outlier;
        count += is_outlier;
    }

    free(abs_dev);
    return count;
}

void vrmft_cv_result_free(VRMFTCVResult *result) {
    if (!result) return;
    free(result->folds);
    result->folds = NULL;
    result->k_folds = 0;
}

void vrmft_mc_result_free(VRMFTMonteCarloResult *result) {
    if (!result) return;
    free(result->Kp_samples); free(result->Ki_samples);
    free(result->Kd_samples); free(result->J_samples);
    result->Kp_samples = result->Ki_samples = NULL;
    result->Kd_samples = result->J_samples = NULL;
    result->n_trials = 0;
}