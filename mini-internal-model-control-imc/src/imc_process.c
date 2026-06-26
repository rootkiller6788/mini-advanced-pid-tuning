#include "imc_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * Process Model Identification for IMC
 *
 * This file implements methods for identifying process models
 * from step test data, which is the most common industrial
 * identification method used prior to IMC design.
 *
 * Methods:
 *   1. Two-point method (tangent method)
 *   2. Area method (for FOPDT)
 *   3. Least-squares fit (for FOPDT)
 *   4. Skogestad half-rule (model reduction)
 *
 * Reference: Seborg, Edgar, Mellichamp (2016), Ch.7
 *            Astrom & Hagglund (1995), Ch.2
 * ================================================================*/

/* Two-Point Method for FOPDT Identification
 *
 * From a step response, estimate K, tau, theta using times
 * at which the response reaches 28.3% and 63.2% of steady state.
 *
 * For FOPDT: y(t) = K*du*(1 - exp(-(t-theta)/tau))
 *
 * At t = theta + tau: y = 0.632 * K*du  (63.2% point)
 * At t = theta + tau/3: y = 0.283 * K*du  (28.3% point)
 *
 * Let t28 = time at 28.3%, t63 = time at 63.2%:
 *   tau = 1.5 * (t63 - t28)
 *   theta = t63 - tau
 *
 * More precisely (for pure FOPDT):
 *   t28 = theta + tau/3
 *   t63 = theta + tau
 *   tau = 1.5*(t63 - t28)  [since tau - tau/3 = 2*tau/3, and 2/3 * 1.5 = 1]
 *   theta = t63 - tau
 *
 * @param du       Step input amplitude
 * @param y_ss     Steady-state output value
 * @param t28      Time to reach 28.3% of steady state [s]
 * @param t63      Time to reach 63.2% of steady state [s]
 * @param model    Output: identified FOPDT model
 *
 * Complexity: O(1) */
void imc_identify_two_point(double du, double y_ss,
                             double t28, double t63,
                             imc_fopdt_model_t *model)
{
    if (!model || fabs(du) < 1e-15) return;
    memset(model, 0, sizeof(imc_fopdt_model_t));

    model->K = y_ss / du;
    model->tau = 1.5 * (t63 - t28);
    model->theta = t63 - model->tau;

    /* Sanity checks */
    if (model->tau < 0.0) model->tau = 1e-6;
    if (model->theta < 0.0) model->theta = 0.0;
}

/* Area Method for FOPDT Identification
 *
 * Compute the area between the step response and steady state:
 *   A0 = integral_0^inf (K*du - y(t)) dt
 *
 * For FOPDT: A0 = K*du * (theta + tau)
 *
 * Using the normalized response, the area method gives:
 *   tau = (e^1 / K*du) * A1 where A1 is a modified area
 *
 * Most practical: use the "integral method" where:
 *   1. Measure static gain K from steady state
 *   2. Compute A0 = integral (y_ss - y(t)) dt
 *   3. tau + theta = A0 / K*du
 *   4. Use another method (e.g., two-point) to split tau and theta
 *
 * Reference: Astrom & Hagglund (1995), "PID Controllers", Ch.2.5
 *
 * @param t_data    Time array [s]
 * @param y_data    Output array
 * @param n         Number of data points
 * @param du        Step input amplitude
 * @param y0        Initial output (before step)
 * @param model     Output: identified FOPDT model
 *
 * Complexity: O(n) */
void imc_identify_area(const double *t_data, const double *y_data, int n,
                        double du, double y0, imc_fopdt_model_t *model)
{
    if (!model || !t_data || !y_data || n < 2 || fabs(du) < 1e-15) return;
    memset(model, 0, sizeof(imc_fopdt_model_t));

    /* 1. Estimate static gain from final value */
    double y_ss = y_data[n - 1];
    model->K = (y_ss - y0) / du;

    /* 2. Compute area A0 = integral (y_ss - y(t)) dt */
    double A0 = 0.0;
    for (int i = 0; i < n - 1; i++) {
        double dt = t_data[i + 1] - t_data[i];
        double y_mid = (y_data[i] + y_data[i + 1]) / 2.0;
        A0 += (y_ss - y_mid) * dt;
    }

    /* For FOPDT: A0 = K*du * (tau + theta)
       tau + theta = A0 / (K*du) */
    double tau_plus_theta = A0 / ((y_ss - y0));

    /* 3. Use two-point method on the same data to split tau and theta */
    double t28 = 0.0, t63 = 0.0;
    double y_28 = y0 + 0.283 * (y_ss - y0);
    double y_63 = y0 + 0.632 * (y_ss - y0);

    for (int i = 0; i < n; i++) {
        if (t28 == 0.0 && y_data[i] >= y_28) t28 = t_data[i];
        if (t63 == 0.0 && y_data[i] >= y_63) t63 = t_data[i];
        if (t28 > 0.0 && t63 > 0.0) break;
    }

    if (t63 > t28 && t28 > 0.0) {
        model->tau = 1.5 * (t63 - t28);
        model->theta = t63 - model->tau;
    } else {
        /* Fallback: use tau_plus_theta with heuristic split */
        model->tau = tau_plus_theta * 0.7;
        model->theta = tau_plus_theta * 0.3;
    }

    /* Ensure consistency with area method */
    if (model->tau + model->theta > 0.0) {
        double scale = tau_plus_theta / (model->tau + model->theta);
        model->tau *= scale;
        model->theta *= scale;
    }
}

/* Least-Squares Fit for FOPDT
 *
 * Fit FOPDT model parameters by minimizing sum of squared errors
 * between step response data and model prediction.
 *
 * For fixed theta (dead time search), the problem reduces to:
 *   y(t) = K*du*(1 - exp(-(t-theta)/tau))
 *   log(1 - y(t)/(K*du)) = -(t-theta)/tau
 *   => Linear regression: log(1 - y_norm) vs t
 *
 * Grid search over theta, linear regression for K and tau at each step.
 *
 * @param t_data    Time array [s]
 * @param y_data    Output array
 * @param n         Number of data points
 * @param du        Step input amplitude
 * @param y0        Initial output
 * @param model     Output: identified FOPDT model (least-squares optimal)
 *
 * Complexity: O(n * n_theta) where n_theta = number of dead time candidates */
void imc_identify_ls(const double *t_data, const double *y_data, int n,
                      double du, double y0, imc_fopdt_model_t *model)
{
    if (!model || !t_data || !y_data || n < 3 || fabs(du) < 1e-15) return;
    memset(model, 0, sizeof(imc_fopdt_model_t));

    double y_ss = y_data[n - 1];
    model->K = (y_ss - y0) / du;

    /* Search over theta candidates */
    double T_max = t_data[n - 1];
    double best_theta = 0.0, best_tau = T_max / 4.0, best_error = 1e15;

    /* Grid search with 100 candidate dead time values */
    int n_theta = 100;
    for (int k = 0; k < n_theta; k++) {
        double theta_cand = T_max * k / n_theta;

        /* For each theta, fit tau via log-linear regression:
           log(1 - y_norm(t)) = -(t-theta)/tau for t > theta
           => -1/tau = slope of log(1-y_norm) vs t */

        double sum_t = 0.0, sum_y = 0.0, sum_tt = 0.0, sum_ty = 0.0;
        int count = 0;

        for (int i = 0; i < n; i++) {
            double t_eff = t_data[i] - theta_cand;
            if (t_eff <= 0.0) continue;

            double y_norm = (y_data[i] - y0) / (y_ss - y0);
            if (y_norm >= 0.999 || y_norm <= 0.001) continue;

            double log_val = log(1.0 - y_norm);
            sum_t += t_eff;
            sum_y += log_val;
            sum_tt += t_eff * t_eff;
            sum_ty += t_eff * log_val;
            count++;
        }

        if (count < 3) continue;

        /* Slope = (n*sum_ty - sum_t*sum_y) / (n*sum_tt - sum_t*sum_t) */
        double denom = count * sum_tt - sum_t * sum_t;
        if (fabs(denom) < 1e-15) continue;

        double slope = (count * sum_ty - sum_t * sum_y) / denom;
        /* slope = -1/tau => tau = -1/slope */
        if (slope >= 0.0) continue;

        double tau_cand = -1.0 / slope;
        if (tau_cand <= 0.0 || tau_cand > T_max * 10.0) continue;

        /* Compute fitting error */
        double error = 0.0;
        for (int i = 0; i < n; i++) {
            double y_pred = y0;
            double t_eff = t_data[i] - theta_cand;
            if (t_eff > 0.0) {
                y_pred += model->K * du * (1.0 - exp(-t_eff / tau_cand));
            }
            double e = y_data[i] - y_pred;
            error += e * e;
        }

        if (error < best_error) {
            best_error = error;
            best_theta = theta_cand;
            best_tau = tau_cand;
        }
    }

    model->theta = best_theta;
    model->tau = best_tau;
}

/* Process Reaction Curve Method (Ziegler-Nichols step test)
 *
 * Classic method: apply a step input, draw tangent at inflection point,
 * and extract parameters (a, L) or (K, tau, theta).
 *
 * The tangent line at the inflection point:
 *   Slope R = K/tau (maximum slope of step response)
 *   Intercept with time axis = theta (apparent dead time)
 *   tau = K*du / R
 *
 * This method underpins the Ziegler-Nichols open-loop tuning rules
 * and is still widely used in industry for quick model identification.
 *
 * Complexity: O(n) */
void imc_identify_reaction_curve(const double *t_data, const double *y_data,
                                  int n, double du, double y0,
                                  imc_fopdt_model_t *model)
{
    if (!model || !t_data || !y_data || n < 3 || fabs(du) < 1e-15) return;
    memset(model, 0, sizeof(imc_fopdt_model_t));

    double y_ss = y_data[n - 1];
    model->K = (y_ss - y0) / du;

    /* Find maximum slope (inflection point) */
    double max_slope = 0.0;
    int max_idx = 0;

    for (int i = 0; i < n - 1; i++) {
        double dt = t_data[i + 1] - t_data[i];
        if (dt < 1e-15) continue;
        double slope = (y_data[i + 1] - y_data[i]) / dt;
        if (slope > max_slope) {
            max_slope = slope;
            max_idx = i;
        }
    }

    if (max_slope < 1e-15) {
        model->tau = t_data[n - 1] / 4.0;
        model->theta = 0.0;
        return;
    }

    /* Tangent line: y = y_inflection + max_slope * (t - t_inflection)
       Intercept with y = y0: t_intercept = t_inflection - (y_inflection - y0) / max_slope
       theta = max(0, t_intercept)
       tau = (y_ss - y0) / max_slope */
    double t_inf = t_data[max_idx];
    double y_inf = y_data[max_idx];
    double t_intercept = t_inf - (y_inf - y0) / max_slope;

    model->theta = (t_intercept > 0.0) ? t_intercept : 0.0;
    model->tau = (y_ss - y0) / max_slope;
}

/* Model Validation: Compute R-squared (coefficient of determination)
 *
 * R^2 = 1 - SS_res / SS_tot
 * where SS_res = sum (y_i - y_pred_i)^2
 *       SS_tot = sum (y_i - y_mean)^2
 *
 * R^2 close to 1 indicates good model fit.
 *
 * Complexity: O(n) */
double imc_validate_model(const double *t_data, const double *y_data, int n,
                           const imc_fopdt_model_t *model,
                           double du, double y0)
{
    if (!t_data || !y_data || !model || n < 2) return 0.0;

    double y_mean = 0.0;
    for (int i = 0; i < n; i++) y_mean += y_data[i];
    y_mean /= n;

    double SS_res = 0.0, SS_tot = 0.0;
    for (int i = 0; i < n; i++) {
        double t_eff = t_data[i] - model->theta;
        double y_pred = y0;
        if (t_eff > 0.0) {
            y_pred += model->K * du * (1.0 - exp(-t_eff / model->tau));
        }

        double res = y_data[i] - y_pred;
        double tot = y_data[i] - y_mean;

        SS_res += res * res;
        SS_tot += tot * tot;
    }

    if (SS_tot < 1e-15) return 1.0;
    double R2 = 1.0 - SS_res / SS_tot;
    return (R2 > 0.0) ? R2 : 0.0;
}
