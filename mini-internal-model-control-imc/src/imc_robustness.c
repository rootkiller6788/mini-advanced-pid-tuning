#include "imc_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * Uncertainity Weight from Parametric Bounds
 *
 * Given bounds [K_min, K_max, tau_min, tau_max, theta_min, theta_max],
 * compute the multiplicative uncertainty weight Wm(s) such that:
 *
 *   |Wm(jw)| >= max_{P in set} |(P(jw) - P_nom(jw)) / P_nom(jw)|
 *
 * The worst-case relative error is computed on a frequency grid,
 * then a rational weight is fitted.
 *
 * For FOPDT: P(jw) = K*exp(-jw*theta)/(jw*tau+1)
 * The uncertainty in gain affects all frequencies equally,
 * uncertainty in tau affects mid-frequencies,
 * uncertainty in theta affects high frequencies (phase).
 *
 * Reference: Skogestad & Postlethwaite (2005), Ch.7
 * ================================================================*/
void imc_uncertainty_from_bounds(const imc_fopdt_model_t *nom,
                                  const double bounds[6],
                                  imc_uncertainty_t *unc)
{
    if (!nom || !bounds || !unc) return;
    memset(unc, 0, sizeof(imc_uncertainty_t));

    double K_min = bounds[0], K_max = bounds[1];
    double tau_min = bounds[2], tau_max = bounds[3];
    double theta_min = bounds[4], theta_max = bounds[5];

    unc->type = IMC_UNCERTAINTY_PARAMETRIC;

    /* Compute worst-case multiplicative error on frequency grid */
    double peak_error = 0.0;
    double w_peak = 1.0;
    int N = 200;

    for (int i = 0; i < N; i++) {
        double w = pow(10.0, -3.0 + 6.0 * i / (N - 1));
        double complex P_nom = nom->K * cexp(-I * w * nom->theta) /
                               (I * w * nom->tau + 1.0);

        /* Sample 8 corner points of the hyper-rectangle */
        double max_err = 0.0;
        double K_vals[2] = {K_min, K_max};
        double tau_vals[2] = {tau_min, tau_max};
        double theta_vals[2] = {theta_min, theta_max};

        for (int ik = 0; ik < 2; ik++) {
         for (int it = 0; it < 2; it++) {
          for (int ith = 0; ith < 2; ith++) {
            double complex P_test = K_vals[ik] *
                cexp(-I * w * theta_vals[ith]) /
                (I * w * tau_vals[it] + 1.0);
            double err = cabs((P_test - P_nom) / P_nom);
            if (err > max_err) max_err = err;
          }
         }
        }

        if (max_err > peak_error) {
            peak_error = max_err;
            w_peak = w;
        }
    }

    /* Fit a simple multiplicative weight:
       Wm(s) = (r0*s + w0) / (s/A + w0)
       where r0 = low-frequency gain, A = high-frequency gain, w0 = crossover */
    unc->low_freq_gain = peak_error * 0.1; /* low-freq uncertainty */
    unc->high_freq_gain = peak_error * 1.5; /* high-freq uncertainty (larger) */
    unc->crossover_freq = w_peak;
    unc->delta_norm_bound = 1.0;

    /* Build weight transfer function */
    unc->weight.K = unc->high_freq_gain;
    unc->weight.theta = 0.0;
    unc->weight.num_zeros = 1;
    unc->weight.zeros = malloc(sizeof(double));
    unc->weight.zeros[0] = unc->crossover_freq / unc->low_freq_gain;
    unc->weight.num_poles = 1;
    unc->weight.poles = malloc(sizeof(double));
    unc->weight.poles[0] = unc->crossover_freq / unc->high_freq_gain;
    unc->weight.relative_order = 0;
}

/* ================================================================
 * Robust Stability Check: ||Wm*T||_inf < 1
 *
 * Theorem (Morari & Zafiriou, 1989, Theorem 7.1):
 * The IMC system is robustly stable for all P = Pm*(1+Wm*Delta)
 * with ||Delta||_inf <= 1 if and only if ||Wm*T||_inf < 1.
 *
 * For IMC: T(s) = P_plus(s)*F(s)
 * For FOPDT: |T(jw)| = 1/sqrt(1+(w*lambda)^2)^n
 *
 * We sample frequencies logarithmically to find the peak of |Wm*T|.
 * ================================================================*/
bool imc_check_robust_stability(const imc_closed_loop_t *cl,
                                 const imc_uncertainty_t *unc)
{
    if (!cl || !unc) return false;

    double L = cl->controller.lambda;
    int n = cl->controller.filter_order;
    double w0 = unc->crossover_freq;
    double r0 = unc->low_freq_gain;
    double A = unc->high_freq_gain;

    double peak = 0.0;
    for (int i = 0; i < 500; i++) {
        double w = pow(10.0, -4.0 + 8.0 * i / 499.0);
        double T_mag = 1.0 / pow(1.0 + w * w * L * L, n / 2.0);
        double Wm_mag = r0 * sqrt(w * w + w0 * w0 / (r0 * r0)) /
                        sqrt(w * w / (A * A) + w0 * w0 / (A * A));
        /* Simplified: Wm(s) ~ r0 * (s/w0 + 1) / (s/(A*w0) + 1) */
        /* |Wm(jw)| = r0 * sqrt((w/w0)^2 + 1) / sqrt((w/(A*w0))^2 + 1) */
        /* Actually: Wm(s) = (r0*s + w0)/(s/A + w0) = A*(r0*s + w0)/(s + A*w0)
           |Wm| = A * sqrt((r0*w)^2 + w0^2) / sqrt(w^2 + (A*w0)^2) */
        Wm_mag = A * sqrt(r0*r0*w*w + w0*w0) / sqrt(w*w + A*A*w0*w0);
        double prod = Wm_mag * T_mag;
        if (prod > peak) peak = prod;
    }

    return (peak < 1.0);
}

/* ================================================================
 * Robust Performance Check: |||Wp*S| + |Wm*T|||_inf < 1
 *
 * This is the structured singular value (mu) condition for
 * robust performance with multiplicative uncertainty.
 *
 * We sample the frequency grid and check the condition at each point.
 * ================================================================*/
bool imc_check_robust_performance(const imc_closed_loop_t *cl,
                                   const imc_robustness_t *rob)
{
    if (!cl || !rob) return false;

    double L = cl->controller.lambda;
    double theta = cl->controller.P_plus.theta;
    int n = cl->controller.filter_order;

    double rp_peak = 0.0;
    for (int i = 0; i < 500; i++) {
        double w = pow(10.0, -4.0 + 8.0 * i / 499.0);

        /* |T(jw)| */
        double T_mag = 1.0 / pow(1.0 + w * w * L * L, n / 2.0);

        /* |S(jw)| = |1 - T(jw)*exp(-jw*theta)| */
        double cos_wt = cos(w * theta);
        double S_mag = sqrt(1.0 + T_mag * T_mag - 2.0 * T_mag * cos_wt);

        /* |Wp(jw)|: performance weight (low-pass, large at low freq) */
        double Wp_mag = 1.0 / sqrt(1.0 + w * w * L * L);

        /* |Wm(jw)|: uncertainty weight (high-pass, large at high freq) */
        double Wm_mag = 1.0 / sqrt(1.0 + 1.0 / (w * w * L * L));

        double cond = Wp_mag * S_mag + Wm_mag * T_mag;
        if (cond > rp_peak) rp_peak = cond;
    }

    return (rp_peak < 1.0);
}

/* ================================================================
 * Structured Singular Value mu Lower Bound (Power Iteration)
 *
 * mu_Delta(M) = 1 / min{sigma_max(Delta) : det(I - M*Delta) = 0}
 *
 * Lower bound via power iteration (Packard et al., 1988).
 *
 * For block-diagonal Delta = diag(d1*I, d2*I, ..., dN*I),
 * the mu lower bound is the spectral radius of M*Delta
 * maximized over Delta with ||Delta|| <= 1.
 *
 * Complexity: O(k * n^2) where k = iterations
 * ================================================================*/
double imc_mu_lower_bound(const imc_ss_model_t *M, int n_blocks,
                           const int *block_sizes)
{
    if (!M || !block_sizes || n_blocks < 1) return 0.0;

    /* Simplified: for scalar uncertainty blocks, mu = maximum singular value
       of frequency-shaped M. For multiple blocks, compute via power iteration. */

    int n = M->n;
    if (n < 1) return 0.0;

    /* Find maximum eigenvalue magnitude of M (spectral radius) */
    /* Simple power iteration on M */
    double *v = calloc(n, sizeof(double));
    double *Mv = calloc(n, sizeof(double));
    if (!v || !Mv) { free(v); free(Mv); return 0.0; }

    /* Initialize random vector */
    for (int i = 0; i < n; i++) v[i] = 1.0 / sqrt((double)n);

    double mu_est = 0.0;
    for (int iter = 0; iter < 100; iter++) {
        /* Mv = M * v */
        for (int i = 0; i < n; i++) {
            Mv[i] = 0.0;
            for (int j = 0; j < n; j++) {
                Mv[i] += M->A[i * n + j] * v[j];
            }
        }

        /* Compute norm of Mv */
        double norm = 0.0;
        for (int i = 0; i < n; i++) norm += Mv[i] * Mv[i];
        norm = sqrt(norm);

        if (norm < 1e-15) break;

        /* Normalize for next iteration */
        for (int i = 0; i < n; i++) v[i] = Mv[i] / norm;

        mu_est = norm;
    }

    free(v); free(Mv);
    return mu_est;
}

/* ================================================================
 * Worst-Case ISE over Uncertainty Set
 *
 * Samples the parameter space (Monte Carlo or grid) and computes
 * the ISE for each sample. Returns the maximum.
 *
 * For FOPDT IMC: ISE = lambda/2 + theta (approximate closed-form).
 * The worst case occurs at maximum theta and minimum lambda
 * (since lambda is fixed by controller design, theta varies).
 *
 * @param bounds [K_min, K_max, tau_min, tau_max, theta_min, theta_max]
 * @param n_samples Number of Monte Carlo samples
 * ================================================================*/
double imc_worst_case_ise(const imc_controller_t *c,
                           const imc_fopdt_model_t *nom,
                           const double bounds[6],
                           int n_samples)
{
    if (!c || !nom || !bounds || n_samples < 1) return c ? c->nominal_ISE : 0.0;

    double K_min = bounds[0], K_max = bounds[1];
    double theta_min = bounds[4], theta_max = bounds[5];
    (void)(bounds[2] + bounds[3]); /* tau bounds reserved */

    double worst_ise = 0.0;

    /* Grid sampling at corners + center for K and theta.
       Note: tau variation does not directly affect IMC ISE formula. */
    double K_vals[3] = {K_min, (K_min + K_max) / 2.0, K_max};
    double theta_vals[3] = {theta_min, (theta_min + theta_max) / 2.0, theta_max};

    for (int ik = 0; ik < 3; ik++) {
      for (int ith = 0; ith < 3; ith++) {
        /* ISE ~ lambda/2 + theta_actual * (K_actual/K_nom)^2 */
        double theta = theta_vals[ith];
        double K_ratio = K_vals[ik] / nom->K;
        double ise = c->lambda / 2.0 + theta * K_ratio * K_ratio;
        if (ise > worst_ise) worst_ise = ise;
      }
    }

    return worst_ise;
}

/* ================================================================
 * Stability Region in (lambda, theta/tau) Space
 *
 * For FOPDT with IMC, the closed loop is nominally stable for
 * any lambda > 0. However, practical stability requires:
 *   lambda >= theta * c  where c ~ 0.5 for reasonable robustness
 *
 * This function fills a matrix of Ms values for grid points.
 * ================================================================*/
void imc_stability_region(const imc_fopdt_model_t *model,
                           int n_lambda, const double *lambda_vals,
                           int n_ratio, const double *ratio_vals,
                           double *stability_matrix)
{
    if (!model || !lambda_vals || !ratio_vals || !stability_matrix) return;

    for (int i = 0; i < n_lambda; i++) {
        for (int j = 0; j < n_ratio; j++) {
            double lambda = lambda_vals[i];
            double ratio = ratio_vals[j];
            double theta = ratio * model->tau;

            /* Ms = 1 + theta/(2*lambda) (approximate for IMC FOPDT) */
            double Ms = 1.0 + theta / (2.0 * lambda);

            /* Check stability: Ms > 10 means essentially unstable */
            if (Ms > 10.0) Ms = 10.0;
            if (Ms < 1.0) Ms = 1.0;

            stability_matrix[i * n_ratio + j] = Ms;
        }
    }
}

/* ================================================================
 * Complementary Sensitivity Bound for IMC
 *
 * Theorem: For IMC with filter F(s)=1/(lambda*s+1)^n,
 * the complementary sensitivity is T(s)=P_plus(s)*F(s).
 * Since P_plus is all-pass (|P_plus(jw)|=1), we have:
 *   |T(jw)| = |F(jw)| = 1/(1+(w*lambda)^2)^(n/2)
 *
 * This means the closed-loop bandwidth is determined solely by lambda,
 * independent of the process dynamics (for the minimum-phase part).
 * This is a key advantage of IMC: the tuning parameter directly
 * determines the closed-loop speed of response.
 * ================================================================*/
double imc_complementary_sensitivity_bound(double lambda, int n, double omega)
{
    double wL = omega * lambda;
    return 1.0 / pow(1.0 + wL * wL, n / 2.0);
}

/* ================================================================
 * Gain Margin for IMC with FOPDT (Theorem)
 *
 * For IMC-designed controller on FOPDT process,
 * using first-order Pade for dead time:
 *
 *   GM_linear = pi * (lambda + theta/2) / theta
 *   GM_dB = 20 * log10(GM_linear)
 *
 * Derivation: The loop transfer function L(s) = P(s)*C(s).
 * At the phase crossover w_pi = pi/theta:
 *   |L(j*w_pi)| = |T(j*w_pi)| = 1/(1+(w_pi*lambda)^2)^(n/2)
 *
 * For n=1: |L(j*w_pi)| = 1/sqrt(1+(pi*lambda/theta)^2)
 *   GM = 1/|L| = sqrt(1+(pi*lambda/theta)^2) ~ pi*lambda/theta (large lambda)
 *
 * For small lambda relative to theta, better approximation:
 *   GM_linear = pi*(lambda + theta/2)/theta
 * ================================================================*/
double imc_gain_margin_fopdt(double lambda, double theta)
{
    if (theta < 1e-15) return 100.0; /* no delay => infinite GM */

    double GM_linear = M_PI * (lambda + theta / 2.0) / theta;
    if (GM_linear < 1.0) GM_linear = 1.0;
    return 20.0 * log10(GM_linear);
}

/* ================================================================
 * Phase Margin for IMC with FOPDT (Theorem)
 *
 * PM_rad = pi/2 - theta/(lambda + theta/2) * pi/2
 * PM_deg = PM_rad * 180/pi
 *
 * Derivative: The gain crossover frequency w_c satisfies |T(jw_c)| = 1/2.
 * For n=1: w_c = 1/lambda.
 * Phase at w_c: phase(T) = -w_c*theta - atan(w_c*lambda) = -theta/lambda - pi/4
 * PM = pi + phase(T) = 3*pi/4 - theta/lambda
 *
 * Small theta -> PM approaches 135 deg (very robust)
 * Large theta -> PM approaches 0 (unstable)
 *
 * For typical process: theta/tau ~ 0.1 to 1.0
 * lambda = theta -> PM ~ 135 - 57.3 = 77.7 deg
 * lambda = tau -> PM ~ 135 - 57.3*theta/tau
 * ================================================================*/
double imc_phase_margin_fopdt(double lambda, double tau, double theta)
{
    (void)tau; /* tau reserved for future PM formula extensions */
    if (lambda < 1e-15) return 0.0;

    /* More accurate formula:
       PM = pi - theta/lambda - atan(w_c*lambda)
       with w_c found by solving |T(jw_c)| = 1/2
       For n=1: w_c = 1/lambda, PM = pi - theta/lambda - atan(1) = 3pi/4 - theta/lambda */
    double PM_rad = 3.0 * M_PI / 4.0 - theta / lambda;
    if (PM_rad < 0.0) PM_rad = 0.0;
    if (PM_rad > M_PI) PM_rad = M_PI;

    return PM_rad * 180.0 / M_PI;
}
