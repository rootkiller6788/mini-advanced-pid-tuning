/**
 * @file lambda_identification.c
 * @brief FOPDT Process Identification from Step Response Data
 *
 * Implements multiple methods for identifying First-Order-Plus-Dead-Time
 * model parameters from open-loop step response data.
 *
 * Methods implemented:
 * - 63.2% (tangent/slope) method - Ziegler-Nichols classic
 * - Area method (Astrom & Hagglund)
 * - Two-point method (Sundaresan & Krishnaswamy)
 * - Least-squares optimization (separable LS)
 * - Method of moments (Harriott)
 *
 * Knowledge Levels: L2 Core Concepts, L5 Algorithms, L6 Canonical Problems
 */

#include "lambda_identification.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*===========================================================================
 * L2: Preprocessing and Utilities
 *===========================================================================*/

int lambda_preprocess_step(step_response_t *sr,
                            int filter_window,
                            double snr_threshold)
{
    /* L2 Concept: Preprocess step response data.
     *
     * Steps:
     * 1. Check data quality
     * 2. Remove initial offset
     * 3. Estimate SNR
     * 4. Apply optional moving average filter
     * 5. Detect step start time
     */
    if (!sr || sr->n_samples < 10) return -1;

    /* Step 1: Remove initial offset (mean of first 10% of data) */
    int n_init = sr->n_samples / 10;
    if (n_init < 3) n_init = 3;
    double y_init_mean = 0.0;
    for (int i = 0; i < n_init; i++) {
        y_init_mean += sr->output[i];
    }
    y_init_mean /= (double)n_init;

    /* Shift so initial value is zero */
    for (int i = 0; i < sr->n_samples; i++) {
        sr->output[i] -= y_init_mean;
    }

    /* Step 2: Estimate SNR */
    double snr = lambda_estimate_snr(sr);
    if (snr < snr_threshold && snr > 0.0) return -1;

    /* Step 3: Optional moving average filter */
    if (filter_window > 1) {
        lambda_moving_average_filter(sr, filter_window);
    }

    return 0;
}

double lambda_estimate_snr(const step_response_t *sr)
{
    /* L2 Utility: SNR = (signal variance) / (noise variance).
     *
     * Noise variance estimated from pre-step fluctuations
     * (first 10% of data).
     * Signal variance estimated from post-step deviation
     * (last 50% of data, assuming steady-state reached).
     */
    if (!sr || sr->n_samples < 20) return -1.0;

    int n_pre = sr->n_samples / 10;
    if (n_pre < 5) n_pre = 5;

    /* Pre-step noise variance */
    double pre_mean = 0.0;
    for (int i = 0; i < n_pre; i++) pre_mean += sr->output[i];
    pre_mean /= (double)n_pre;

    double noise_var = 0.0;
    for (int i = 0; i < n_pre; i++) {
        double d = sr->output[i] - pre_mean;
        noise_var += d * d;
    }
    noise_var /= (double)n_pre;

    /* Post-step signal variance */
    int n_post_start = sr->n_samples / 2;
    int n_post = sr->n_samples - n_post_start;
    double post_mean = 0.0;
    for (int i = n_post_start; i < sr->n_samples; i++) {
        post_mean += sr->output[i];
    }
    post_mean /= (double)n_post;

    double signal_var = 0.0;
    for (int i = n_post_start; i < sr->n_samples; i++) {
        double d = sr->output[i] - post_mean;
        signal_var += d * d;
    }
    signal_var /= (double)n_post;

    if (noise_var < 1e-12) return 100.0;  /* Essentially noise-free */
    return signal_var / noise_var;
}

int lambda_moving_average_filter(step_response_t *sr, int window_size)
{
    /* L2 Concept: Symmetric moving average filter.
     *
     * y_filtered[i] = (1/w) * sum_{j=i-w/2}^{i+w/2} y[j]
     *
     * Uses symmetric window (non-causal) for offline use.
     * Edge handling: truncated window at boundaries.
     */
    if (!sr || window_size < 2) return -1;

    /* Copy original data */
    double *orig = (double *)malloc((size_t)sr->n_samples * sizeof(double));
    if (!orig) return -1;
    memcpy(orig, sr->output, (size_t)sr->n_samples * sizeof(double));

    int half = window_size / 2;

    for (int i = 0; i < sr->n_samples; i++) {
        int start = i - half;
        int end   = i + half;
        if (start < 0) start = 0;
        if (end >= sr->n_samples) end = sr->n_samples - 1;

        double sum = 0.0;
        int count = 0;
        for (int j = start; j <= end; j++) {
            sum += orig[j];
            count++;
        }
        sr->output[i] = (count > 0) ? sum / (double)count : orig[i];
    }

    free(orig);
    return 0;
}

int lambda_compute_derivative(const step_response_t *sr, double *dy_dt)
{
    /* L2 Utility: Central difference derivative.
     * dy/dt[i] = (y[i+1] - y[i-1]) / (2*dt) for interior points
     * dy/dt[0] = (y[1] - y[0]) / dt
     * dy/dt[n-1] = (y[n-1] - y[n-2]) / dt
     *
     * Central differences have O(dt^2) accuracy vs O(dt) for
     * forward/backward differences.
     */
    if (!sr || !dy_dt || sr->n_samples < 3) return -1;

    double dt = sr->dt;
    if (dt <= 0.0) return -1;

    int n = sr->n_samples;

    /* Forward difference at start */
    dy_dt[0] = (sr->output[1] - sr->output[0]) / dt;

    /* Central difference for interior */
    for (int i = 1; i < n - 1; i++) {
        dy_dt[i] = (sr->output[i + 1] - sr->output[i - 1]) / (2.0 * dt);
    }

    /* Backward difference at end */
    dy_dt[n - 1] = (sr->output[n - 1] - sr->output[n - 2]) / dt;

    return 0;
}

int lambda_find_inflection(const step_response_t *sr,
                            double *slope_max, double *t_inflect)
{
    /* L2 Utility: Find inflection point = max derivative.
     *
     * For a pure FOPDT, the inflection point is at t = L
     * (immediately after dead time). For higher-order
     * processes approximated as FOPDT, the inflection
     * occurs later.
     */
    if (!sr || !slope_max || !t_inflect || sr->n_samples < 5) return -1;

    double *dy = (double *)malloc((size_t)sr->n_samples * sizeof(double));
    if (!dy) return -1;

    if (lambda_compute_derivative(sr, dy) != 0) {
        free(dy);
        return -1;
    }

    int max_idx = 0;
    for (int i = 1; i < sr->n_samples; i++) {
        if (dy[i] > dy[max_idx]) max_idx = i;
    }

    *slope_max = dy[max_idx];
    *t_inflect = sr->time[max_idx];
    free(dy);
    return 0;
}

double lambda_find_response_time(const step_response_t *sr,
                                  double target_fraction)
{
    /* L2 Utility: Find time when normalized response = target_fraction.
     *
     * Uses linear interpolation between bracketing data points.
     * y_0 = initial value, y_ss = final steady-state value.
     * y_norm(t) = (y(t) - y_0) / (y_ss - y_0).
     */
    if (!sr || sr->n_samples < 2) return -1.0;
    if (target_fraction < 0.0 || target_fraction > 1.0) return -1.0;

    double y0 = sr->output[0];
    double y_ss = sr->output[sr->n_samples - 1];
    double y_span = y_ss - y0;
    if (fabs(y_span) < 1e-12) return -1.0;

    double y_target = y0 + target_fraction * y_span;

    for (int i = 0; i < sr->n_samples - 1; i++) {
        double y_lo = sr->output[i];
        double y_hi = sr->output[i + 1];

        if ((y_target >= y_lo && y_target <= y_hi) ||
            (y_target <= y_lo && y_target >= y_hi)) {
            /* Interpolate */
            if (fabs(y_hi - y_lo) < 1e-12) {
                return sr->time[i];
            }
            double frac = (y_target - y_lo) / (y_hi - y_lo);
            return sr->time[i] + frac * (sr->time[i + 1] - sr->time[i]);
        }
    }
    return -1.0;
}

double lambda_estimate_steady_state(const step_response_t *sr,
                                     int use_exponential_fit)
{
    /* L2 Utility: Estimate steady-state value.
     *
     * Method 1 (mean): Average of last 20% of data.
     * Method 2 (exponential): 3-point extrapolation assuming
     *   y(t) = y_ss - (y_ss - y_0) * exp(-t/T)
     *   Solving for y_ss from three equally-spaced points.
     */
    if (!sr || sr->n_samples < 10) return 0.0;

    if (!use_exponential_fit) {
        /* Mean of last 20% */
        int n_last = sr->n_samples / 5;
        if (n_last < 3) n_last = 3;
        int start = sr->n_samples - n_last;
        double sum = 0.0;
        for (int i = start; i < sr->n_samples; i++) {
            sum += sr->output[i];
        }
        return sum / (double)n_last;
    } else {
        /* Exponential extrapolation:
         * For three equally-spaced points y1, y2, y3:
         * y_ss = y3 + (y3 - y2)^2 / (2*y2 - y1 - y3)
         * provided 2*y2 != y1 + y3.
         */
        int n = sr->n_samples;
        double y1 = sr->output[n - 3];
        double y2 = sr->output[n - 2];
        double y3 = sr->output[n - 1];

        double denom = 2.0 * y2 - y1 - y3;
        if (fabs(denom) < 1e-12) {
            return y3;  /* Already at steady state */
        }
        return y3 + (y3 - y2) * (y3 - y2) / denom;
    }
}

int lambda_validate_model(const step_response_t *sr,
                           const fopdt_model_t *model,
                           double *R2, double *RMSE, double *max_err)
{
    /* L2 Concept: Model validation.
     *
     * Computes goodness-of-fit metrics between measured step
     * response and FOPDT model prediction.
     *
     * R-squared: R2 = 1 - SSE / SST
     *   where SSE = sum (y_i - y_pred_i)^2
     *   and   SST = sum (y_i - y_mean)^2
     *
     * RMSE = sqrt(SSE / n)
     *
     * max_err = max_i |y_i - y_pred_i|
     */
    if (!sr || !model || !R2 || !RMSE || !max_err) return -1;

    int n = sr->n_samples;
    if (n < 2) return -1;

    double y_mean = 0.0;
    for (int i = 0; i < n; i++) y_mean += sr->output[i];
    y_mean /= (double)n;

    double SSE = 0.0, SST = 0.0;
    *max_err = 0.0;

    for (int i = 0; i < n; i++) {
        double du = sr->input[i] - model->u0;
        double y_pred = lambda_fopdt_step_response(model, sr->time[i], du);
        double err = sr->output[i] - y_pred;
        SSE += err * err;
        SST += (sr->output[i] - y_mean) * (sr->output[i] - y_mean);
        if (fabs(err) > *max_err) *max_err = fabs(err);
    }

    *RMSE = sqrt(SSE / (double)n);
    *R2 = (SST > 1e-12) ? 1.0 - SSE / SST : 0.0;
    return 0;
}

/*===========================================================================
 * L5: Identification Method 1 - 63.2% (Tangent/Slope) Method
 *===========================================================================*/

int lambda_identify_63p2(const step_response_t *sr,
                          identification_result_t *result)
{
    /* L5 Algorithm: 63.2% method (Ziegler-Nichols step response).
     *
     * Classic method for FOPDT identification from step response.
     *
     * Procedure:
     * 1. Compute K = (y_ss - y0) / du
     * 2. Find inflection point (maximum slope)
     * 3. Draw tangent at inflection point
     * 4. L = intersection of tangent with initial value line
     * 5. T = time difference between L and tangent reaching y_ss
     *
     * Known issues:
     * - Sensitive to noise (slope estimation is a differentiator)
     * - Inflection point may be ambiguous for higher-order processes
     * - Only accurate for near-ideal FOPDT responses
     */
    if (!sr || !result || sr->n_samples < 10) return -1;

    memset(result, 0, sizeof(identification_result_t));
    result->method = ID_METHOD_63_2_PCT;

    double y0 = sr->output[0];
    double y_ss = lambda_estimate_steady_state(sr, 0);
    double du = sr->step_magnitude;

    if (fabs(du) < 1e-12 || fabs(y_ss - y0) < 1e-12) {
        result->quality = "Insufficient excitation";
        return -1;
    }

    /* Step 1: Gain */
    double K = (y_ss - y0) / du;

    /* Step 2: Find inflection point */
    double slope_max, t_inflect;
    if (lambda_find_inflection(sr, &slope_max, &t_inflect) != 0) {
        result->quality = "Cannot find inflection point";
        return -1;
    }

    if (slope_max <= 0.0) {
        result->quality = "No positive slope found";
        return -1;
    }

    /* Step 3-5: Tangent construction
     * At inflection point t_inflect, y_inflect:
     * Tangent line: y = slope_max * (t - t_inflect) + y_inflect
     *
     * Find y at inflection:
     */
    double y_inflect = 0.0;
    for (int i = 0; i < sr->n_samples; i++) {
        if (sr->time[i] >= t_inflect) {
            /* Interpolate */
            if (i > 0) {
                double frac = (t_inflect - sr->time[i-1]) /
                              (sr->time[i] - sr->time[i-1]);
                y_inflect = sr->output[i-1] +
                            frac * (sr->output[i] - sr->output[i-1]);
            } else {
                y_inflect = sr->output[i];
            }
            break;
        }
    }

    /* L = time where tangent intersects y0 */
    double L = t_inflect - (y_inflect - y0) / slope_max;
    if (L < 0.0) L = 0.0;

    /* T = time from L to where tangent reaches y_ss */
    double T = (y_ss - y0) / slope_max;  /* Total rise time along tangent */
    T = T - L;  /* Subtract dead time portion */
    if (T <= 0.0) T = sr->dt;  /* Minimum positive */

    /* Populate result */
    result->model.K = K;
    result->model.T = T;
    result->model.L = L;
    result->model.y0 = y0;
    result->model.u0 = sr->input[0];

    /* Validate */
    double R2, RMSE, max_err;
    lambda_validate_model(sr, &result->model, &R2, &RMSE, &max_err);
    result->fit_R2 = R2;
    result->fit_RMSE = RMSE;
    result->fit_max_error = max_err;

    if (R2 > 0.95) result->quality = "Excellent fit";
    else if (R2 > 0.85) result->quality = "Good fit";
    else if (R2 > 0.70) result->quality = "Fair fit";
    else result->quality = "Poor fit - consider other methods";

    return 0;
}

/*===========================================================================
 * L5: Identification Method 2 - Area Method
 *===========================================================================*/

int lambda_identify_area(const step_response_t *sr,
                          identification_result_t *result)
{
    /* L5 Algorithm: Area method (Astrom & Hagglund 1995, Sec 2.7).
     *
     * Uses the integral of the step response to compute T and L.
     *
     * For a normalized step response y_norm(t) approaching 1:
     *   A0 = integral_0^inf (1 - y_norm(t)) dt = T + L
     *
     * The average residence time Tar = T + L.
     * The dead time is extracted from the initial delay.
     *
     * Refined version: compute area over the actual response,
     * not just the asymptotic formula.
     *
     * Algorithm:
     * 1. Normalize: y_norm[i] = (y[i] - y0) / (y_ss - y0)
     * 2. A0 = sum_i (1 - y_norm[i]) * dt
     * 3. Compute slope at 63.2% to estimate L
     * 4. T = A0 - L
     *
     * This method is more robust to noise than the tangent method
     * because integration inherently smooths the data.
     */
    if (!sr || !result || sr->n_samples < 10) return -1;

    memset(result, 0, sizeof(identification_result_t));
    result->method = ID_METHOD_AREA;

    double y0 = sr->output[0];
    double y_ss = lambda_estimate_steady_state(sr, 0);
    double du = sr->step_magnitude;

    if (fabs(du) < 1e-12 || fabs(y_ss - y0) < 1e-12) {
        result->quality = "Insufficient excitation";
        return -1;
    }

    double K = (y_ss - y0) / du;
    double dt = sr->dt;

    /* Compute area A0 = integral of (1 - y_norm) dt
     * using trapezoidal integration. */
    double A0 = 0.0;
    for (int i = 0; i < sr->n_samples - 1; i++) {
        double y_norm_i = (sr->output[i] - y0) / (y_ss - y0);
        double y_norm_ip1 = (sr->output[i + 1] - y0) / (y_ss - y0);
        double f_i = 1.0 - y_norm_i;
        double f_ip1 = 1.0 - y_norm_ip1;
        A0 += 0.5 * (f_i + f_ip1) * dt;
    }

    /* A0 = T + L. Need another relationship to separate T and L.
     * Use the fact that at t = L, the response just starts.
     * From the area method: L = t_63 - T * ln(1 - 0.632)
     * Actually, use the normalized response time.
     *
     * Alternative: Use the slope at the early part of the response:
     * For FOPDT, dy/dt at t = L+ (just after dead time) = K*du/T.
     *
     * Find the maximum slope = K*du/T.
     * Then T = K*du / slope_max.
     * And L = A0 - T.
     */
    double *dy_dt = (double *)malloc((size_t)sr->n_samples * sizeof(double));
    if (!dy_dt) return -1;
    lambda_compute_derivative(sr, dy_dt);

    double slope_max = dy_dt[0];
    for (int i = 1; i < sr->n_samples; i++) {
        if (dy_dt[i] > slope_max) slope_max = dy_dt[i];
    }
    free(dy_dt);

    if (slope_max <= 0.0) {
        result->quality = "Cannot determine slope";
        return -1;
    }

    double T = (K * fabs(du)) / slope_max;
    double L = A0 - T;
    if (L < 0.0) L = 0.0;

    result->model.K = K;
    result->model.T = T;
    result->model.L = L;
    result->model.y0 = y0;
    result->model.u0 = sr->input[0];

    /* Validate */
    double R2, RMSE, max_err;
    lambda_validate_model(sr, &result->model, &R2, &RMSE, &max_err);
    result->fit_R2 = R2;
    result->fit_RMSE = RMSE;
    result->fit_max_error = max_err;

    if (R2 > 0.95) result->quality = "Excellent fit";
    else if (R2 > 0.85) result->quality = "Good fit";
    else if (R2 > 0.70) result->quality = "Fair fit";
    else result->quality = "Poor fit";

    return 0;
}

/*===========================================================================
 * L5: Identification Method 3 - Two-Point Method
 *===========================================================================*/

int lambda_identify_two_point(const step_response_t *sr,
                               identification_result_t *result)
{
    /* L5 Algorithm: Two-point method (Sundaresan & Krishnaswamy, 1978).
     *
     * For a FOPDT: y_norm(t) = 1 - exp(-(t-L)/T)  for t >= L
     *
     * At t = L + T/3: y_norm = 1 - exp(-1/3) ~ 0.283
     * At t = L + T:   y_norm = 1 - exp(-1)   ~ 0.632
     *
     * So:
     *   t28 = L + T/3
     *   t63 = L + T
     *
     * Solving:
     *   T = 1.5 * (t63 - t28)
     *   L = t63 - T
     *
     * This method is widely used in industrial auto-tuners because
     * it only requires finding two points on the response curve,
     * making it computationally efficient and robust.
     */
    if (!sr || !result || sr->n_samples < 10) return -1;

    memset(result, 0, sizeof(identification_result_t));
    result->method = ID_METHOD_TWO_POINT;

    double y0 = sr->output[0];
    double y_ss = lambda_estimate_steady_state(sr, 0);
    double du = sr->step_magnitude;

    if (fabs(du) < 1e-12 || fabs(y_ss - y0) < 1e-12) {
        result->quality = "Insufficient excitation";
        return -1;
    }

    double K = (y_ss - y0) / du;

    /* Find t28 and t63 */
    double t28 = lambda_find_response_time(sr, 0.283);
    double t63 = lambda_find_response_time(sr, 0.632);

    if (t28 < 0.0 || t63 < 0.0 || t63 <= t28) {
        result->quality = "Cannot identify characteristic times";
        return -1;
    }

    double T = 1.5 * (t63 - t28);
    double L = t63 - T;
    if (L < 0.0) L = 0.0;

    result->model.K = K;
    result->model.T = T;
    result->model.L = L;
    result->model.y0 = y0;
    result->model.u0 = sr->input[0];

    /* Validate */
    double R2, RMSE, max_err;
    lambda_validate_model(sr, &result->model, &R2, &RMSE, &max_err);
    result->fit_R2 = R2;
    result->fit_RMSE = RMSE;
    result->fit_max_error = max_err;

    if (R2 > 0.95) result->quality = "Excellent fit";
    else if (R2 > 0.85) result->quality = "Good fit";
    else if (R2 > 0.70) result->quality = "Fair fit";
    else result->quality = "Poor fit";

    return 0;
}

/*===========================================================================
 * L5: Identification Method 4 - Least Squares
 *===========================================================================*/

int lambda_identify_least_squares(const step_response_t *sr,
                                   identification_result_t *result,
                                   int L_grid_size)
{
    /* L5 Algorithm: Separable Least Squares.
     *
     * Optimization: min_{K,T,L} SSE
     * where SSE = sum_i (y_i - y_pred(t_i; K,T,L))^2
     *
     * Since K enters linearly and T can be solved via log-linearization,
     * we do a grid search on L (the nonlinear parameter) and solve
     * for K and T analytically at each L value.
     *
     * For each candidate L_j:
     * 1. Define tau_i = max(0, t_i - L_j)
     * 2. Linearize in log space:
     *    y_pred = y0 + K*du*(1 - exp(-tau/T))
     *    => (y_ss - y_pred) = (y_ss - y0) * exp(-tau/T)
     *    => log(y_ss - y_pred) = log(y_ss - y0) - tau/T
     * 3. Linear regression on (tau_i, log(y_ss - y_i)) gives -1/T
     * 4. K = (y_ss - y0) / du
     * 5. Compute SSE for this L
     *
     * Select L that minimizes SSE.
     */
    if (!sr || !result || sr->n_samples < 10) return -1;
    if (L_grid_size < 5) L_grid_size = 50;

    memset(result, 0, sizeof(identification_result_t));
    result->method = ID_METHOD_LEAST_SQUARES;
    result->iterations = L_grid_size;

    double y0 = sr->output[0];
    double y_ss = lambda_estimate_steady_state(sr, 0);
    double du = sr->step_magnitude;

    if (fabs(du) < 1e-12 || fabs(y_ss - y0) < 1e-12) {
        result->quality = "Insufficient excitation";
        return -1;
    }

    double K = (y_ss - y0) / du;

    /* Grid search on L */
    double T_total = sr->time[sr->n_samples - 1];
    double L_best = 0.0, T_best = 0.0, SSE_best = 1e100;

    for (int j = 0; j < L_grid_size; j++) {
        double L_candidate = T_total * (double)j / (double)(L_grid_size - 1);

        /* Log-linear regression for T */
        double sum_x = 0.0, sum_y = 0.0, sum_xy = 0.0, sum_x2 = 0.0;
        int count = 0;

        for (int i = 0; i < sr->n_samples; i++) {
            double tau = sr->time[i] - L_candidate;
            if (tau < sr->dt * 0.5) continue;  /* Skip points within dead time */

            double residual = y_ss - sr->output[i];
            if (residual <= 0.0) continue;  /* Skip points above steady state */

            double log_res = log(residual);
            /* y = log(y_ss - y0) - tau/T => log_res ~ A - tau/T */
            /* Linear regression: log_res = a + b*tau, where b = -1/T */
            sum_x += tau;
            sum_y += log_res;
            sum_xy += tau * log_res;
            sum_x2 += tau * tau;
            count++;
        }

        if (count < 3) continue;

        double b = (count * sum_xy - sum_x * sum_y) /
                   (count * sum_x2 - sum_x * sum_x);
        double T_candidate = -1.0 / b;

        if (T_candidate <= 0.0 || T_candidate > 10.0 * T_total) continue;

        /* Compute SSE */
        double SSE = 0.0;
        for (int i = 0; i < sr->n_samples; i++) {
            double du_i = sr->input[i] - sr->input[0];
            fopdt_model_t tmp = { K, T_candidate, L_candidate, 0, y0, sr->input[0] };
            double y_pred = lambda_fopdt_step_response(&tmp, sr->time[i], du_i);
            double err = sr->output[i] - y_pred;
            SSE += err * err;
        }

        if (SSE < SSE_best) {
            SSE_best = SSE;
            L_best = L_candidate;
            T_best = T_candidate;
        }
    }

    if (T_best <= 0.0) {
        result->quality = "LS fit failed";
        return -1;
    }

    result->model.K = K;
    result->model.T = T_best;
    result->model.L = L_best;
    result->model.y0 = y0;
    result->model.u0 = sr->input[0];

    /* Validate */
    double R2, RMSE, max_err;
    lambda_validate_model(sr, &result->model, &R2, &RMSE, &max_err);
    result->fit_R2 = R2;
    result->fit_RMSE = RMSE;
    result->fit_max_error = max_err;

    if (R2 > 0.98) result->quality = "Excellent fit (least squares)";
    else if (R2 > 0.90) result->quality = "Good fit";
    else if (R2 > 0.75) result->quality = "Fair fit";
    else result->quality = "Poor fit - check data quality";

    return 0;
}

/*===========================================================================
 * L5: Identification Method 5 - Method of Moments
 *===========================================================================*/

int lambda_identify_moment(const step_response_t *sr,
                            identification_result_t *result)
{
    /* L5 Algorithm: Method of moments (Harriott method).
     *
     * The n-th moment of the impulse response h(t):
     *   m_n = integral_0^inf t^n * h(t) dt
     *
     * From the step response y(t), the impulse response is:
     *   h(t) = (1/(K*du)) * dy/dt
     *
     * First moment (mean residence time): m1 / m0 = T + L
     * Second central moment: m2c / m0 = T^2
     * Therefore: T = sqrt(m2c/m0), L = m1/m0 - T
     *
     * This method uses more information from the response curve
     * than the area method and can be more accurate.
     */
    if (!sr || !result || sr->n_samples < 20) return -1;

    memset(result, 0, sizeof(identification_result_t));
    result->method = ID_METHOD_MOMENT;

    double y0 = sr->output[0];
    double y_ss = lambda_estimate_steady_state(sr, 0);
    double du = sr->step_magnitude;

    if (fabs(du) < 1e-12 || fabs(y_ss - y0) < 1e-12) {
        result->quality = "Insufficient excitation";
        return -1;
    }

    double K = (y_ss - y0) / du;
    double dt = sr->dt;

    /* Compute dy/dt */
    double *dy = (double *)malloc((size_t)sr->n_samples * sizeof(double));
    if (!dy) return -1;
    lambda_compute_derivative(sr, dy);

    /* Normalize to get impulse response: h[i] = dy[i] / (K*du) */
    /* Zero-th moment (should equal 1 for proper normalization) */
    double m0 = 0.0, m1 = 0.0, m2 = 0.0;
    for (int i = 0; i < sr->n_samples; i++) {
        double t = sr->time[i];
        double h = dy[i] / (K * du);
        m0 += h * dt;
        m1 += t * h * dt;
        m2 += t * t * h * dt;
    }

    free(dy);

    if (fabs(m0) < 1e-12) {
        result->quality = "Zero impulse response area";
        return -1;
    }

    double tau_ar = m1 / m0;  /* Average residence time = T + L */
    double m2c = m2 / m0 - tau_ar * tau_ar;  /* Second central moment = T^2 */

    if (m2c < 0.0) m2c = 0.0;
    double T = sqrt(m2c);
    double L = tau_ar - T;
    if (L < 0.0) L = 0.0;

    /* Sanity check */
    if (T <= 0.0 || T > sr->time[sr->n_samples - 1] * 2.0) {
        /* Fall back to area method estimate */
        T = tau_ar * 0.8;
        L = tau_ar * 0.2;
    }

    result->model.K = K;
    result->model.T = T;
    result->model.L = L;
    result->model.y0 = y0;
    result->model.u0 = sr->input[0];

    /* Validate */
    double R2, RMSE, max_err;
    lambda_validate_model(sr, &result->model, &R2, &RMSE, &max_err);
    result->fit_R2 = R2;
    result->fit_RMSE = RMSE;
    result->fit_max_error = max_err;

    if (R2 > 0.95) result->quality = "Excellent fit (moments)";
    else if (R2 > 0.85) result->quality = "Good fit";
    else if (R2 > 0.70) result->quality = "Fair fit";
    else result->quality = "Poor fit";

    return 0;
}

/*===========================================================================
 * Reporting
 *===========================================================================*/

void lambda_print_identification_report(const identification_result_t *result)
{
    if (!result) {
        printf("Error: NULL identification result.\n");
        return;
    }

    printf("\n");
    printf("============================================================\n");
    printf("         PROCESS IDENTIFICATION REPORT\n");
    printf("============================================================\n\n");
    printf("Method: ");
    switch (result->method) {
        case ID_METHOD_63_2_PCT:    printf("63.2%% (Tangent/Slope)\n"); break;
        case ID_METHOD_AREA:        printf("Area Method\n"); break;
        case ID_METHOD_TWO_POINT:   printf("Two-Point Method\n"); break;
        case ID_METHOD_LEAST_SQUARES: printf("Least Squares\n"); break;
        case ID_METHOD_MOMENT:      printf("Method of Moments\n"); break;
        default: printf("Unknown\n");
    }
    printf("\nFOPDT Model Parameters:\n");
    printf("  Gain K:          %8.4f\n", result->model.K);
    printf("  Time constant T: %8.2f s\n", result->model.T);
    printf("  Dead time L:     %8.2f s\n", result->model.L);
    printf("  L/T ratio:       %8.3f\n",
           result->model.L / result->model.T);

    printf("\nFit Quality:\n");
    printf("  R-squared:       %8.4f\n", result->fit_R2);
    printf("  RMSE:            %8.4f\n", result->fit_RMSE);
    printf("  Max Error:       %8.4f\n", result->fit_max_error);
    printf("  Assessment:      %s\n", result->quality);
    printf("============================================================\n");
}
