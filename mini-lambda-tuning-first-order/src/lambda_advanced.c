/**
 * @file lambda_advanced.c
 * @brief Advanced Lambda Tuning Topics
 *
 * Covers advanced lambda tuning extensions: adaptive lambda
 * scheduling, lambda for integrating processes, lambda for
 * unstable processes, IMC filter design optimization, and
 * sensitivity-constrained lambda optimization.
 *
 * Knowledge Levels: L8 Advanced Topics, L5 Algorithms
 */

#include "lambda_tuning.h"
#include "lambda_analysis.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/*===========================================================================
 * L8: Adaptive Lambda Scheduling
 *===========================================================================*/

/**
 * Gain-scheduled lambda based on operating point
 *
 * L8 Advanced: Process dynamics often change with production rate.
 * As throughput decreases, time constants and dead times increase,
 * requiring a larger lambda for stability. As throughput increases,
 * a smaller lambda can be used for faster response.
 *
 * Simple scheduling rule:
 *   lambda(op) = lambda_base * (Q_base / Q_current)^alpha
 *
 * where Q is the throughput (production rate) and alpha = 0.5 to 1.0
 * is the scheduling exponent.
 *
 * More sophisticated: schedule based on measured L and T.
 *
 * @param base_model    FOPDT model at base operating point
 * @param lambda_base   Lambda at base operating point
 * @param op_point      Current operating point (fraction, 0-2)
 * @param alpha         Scheduling exponent (0.5 conservative, 1.0 aggressive)
 * @return Scheduled lambda [seconds]
 */
double lambda_schedule_by_throughput(const fopdt_model_t *base_model,
                                      double lambda_base,
                                      double op_point, double alpha)
{
    if (!base_model || op_point <= 0.0) return lambda_base;

    /* lambda scales inversely with throughput^alpha */
    double lambda_scheduled = lambda_base * pow(1.0 / op_point, alpha);

    /* Clamp to reasonable range */
    double lambda_min = base_model->L * 1.0;   /* Never more aggressive than lambda=L */
    double lambda_max = base_model->L * 10.0;  /* Never more robust than lambda=10L */

    if (lambda_scheduled < lambda_min) lambda_scheduled = lambda_min;
    if (lambda_scheduled > lambda_max) lambda_scheduled = lambda_max;

    return lambda_scheduled;
}

/**
 * Full gain-scheduled lambda PID
 *
 * L8: Computes scheduled PID parameters based on operating point.
 */
int lambda_adaptive_schedule(const fopdt_model_t *base_model,
                              double lambda_base,
                              double op_point,
                              double *Kc, double *Ti, double *Td)
{
    if (!base_model || !Kc || !Ti || !Td) return -1;

    /* Schedule lambda */
    double lambda = lambda_schedule_by_throughput(base_model,
                                                   lambda_base, op_point, 0.7);

    /* Also schedule model parameters:
     * Gain K usually inverse with throughput: K(op) = K_base / op_point
     * Time constant T usually inverse: T(op) = T_base / op_point
     * Dead time L usually inverse: L(op) = L_base / op_point
     */
    fopdt_model_t scheduled = *base_model;
    if (op_point > 0.0) {
        scheduled.K = base_model->K / op_point;
        scheduled.T = base_model->T / op_point;
        scheduled.L = base_model->L / op_point;
    }

    return lambda_tuning_pi(&scheduled, lambda, Kc, Ti);
}

/*===========================================================================
 * L8: Lambda for Integrating Processes
 *===========================================================================*/

/**
 * Lambda tuning for integrating processes (e.g., level with pump)
 *
 * L8 Advanced: Integrating processes have transfer function:
 *   G(s) = K_i * exp(-L*s) / s
 *
 * where K_i is the integrating gain (not the same as FOPDT K).
 *
 * Lambda tuning for integrating process + PI:
 *   Kc = 1 / (K_i * (lambda + L)^2 / (2*lambda + L))
 *   Ti = 2*lambda + L
 *
 * Approximate formula (Skogestad, 2003):
 *   Kc = 1 / (K_i * (lambda + L))
 *   Ti = 4 * (lambda + L)
 *
 * Derivation: Similar to FOPDT case but with integrator pole.
 * The IMC filter order must be >= 2 for zero steady-state error
 * with ramp disturbances.
 *
 * @param Ki         Integrating gain [PV units / (OP units * s)]
 * @param L          Dead time [seconds]
 * @param lambda     Desired closed-loop time constant [s]
 * @param Kc, Ti     Output PI parameters
 * @return 0 on success, -1 on error
 */
int lambda_tuning_integrating(double Ki, double L, double lambda,
                               double *Kc, double *Ti)
{
    /* L8: Lambda tuning for integrating processes.
     *
     * Process: G(s) = Ki * exp(-L*s) / s
     *
     * IMC-based design with 2nd-order filter F = 1/(lambda*s+1)^2:
     *   Q = s/Ki * 1/(lambda*s+1)^2
     *   C = Q / (1 - G*Q)
     *     = s*(lambda*s+1)^2 / (Ki*((lambda*s+1)^2 - exp(-L*s)))
     *
     * With exp(-L*s) ~ 1 - L*s + (L*s)^2/2:
     *   C = s*(lambda*s+1)^2 / (Ki*(2*lambda*s + lambda^2*s^2 + L*s - L^2*s^2/2))
     *     ~ (1 + 2*lambda*s + lambda^2*s^2) / (Ki*(2*lambda + L)*s)
     *       [after simplification for small L]
     *     = 1/(Ki*(2*lambda+L)) * (1/s + 2*lambda + lambda^2*s)
     *
     * PI form: C = Kc*(1 + 1/(Ti*s))
     *   Kc = 2*lambda / (Ki*(2*lambda + L))
     *   Ti = 2*lambda
     *
     * Alternative (Skogestad SIMC for integrating):
     *   Kc = 1 / (Ki * (lambda + L))
     *   Ti = 4 * (lambda + L)
     */
    if (Ki <= 0.0 || L < 0.0 || lambda <= 0.0 || !Kc || !Ti) return -1;

    /* Use SIMC integrating tuning */
    *Kc = 1.0 / (Ki * (lambda + L));
    *Ti = 4.0 * (lambda + L);

    return 0;
}

/*===========================================================================
 * L8: Sensitivity-Constrained Lambda
 *===========================================================================*/

/**
 * Find maximum lambda that achieves a minimum performance
 *
 * L8 Advanced: Sometimes the design goal is to find the largest
 * lambda that still provides acceptable performance (IAE <= max_IAE).
 * This gives the most robust controller that meets specs.
 *
 * Since IAE increases with lambda (slower response = larger error
 * integral), this reduces to finding lambda where IAE = max_IAE.
 *
 * @param model       FOPDT model
 * @param max_IAE     Maximum acceptable IAE
 * @param setpoint    Setpoint value for IAE evaluation
 * @param opt_lambda  Output: lambda that achieves max_IAE
 * @param Kc, Ti      Output: corresponding PI parameters
 * @return 0 on success, -1 on error
 */
int lambda_most_robust_for_performance(const fopdt_model_t *model,
                                        double max_IAE, double setpoint,
                                        double *opt_lambda,
                                        double *Kc, double *Ti)
{
    if (!model || max_IAE <= 0.0 || !opt_lambda || !Kc || !Ti) return -1;

    /* IAE ~ 4 * lambda * |setpoint - y0| for setpoint change.
     * So lambda_max = max_IAE / (4 * |SP - y0|)
     */
    double sp_change = fabs(setpoint - model->y0);
    if (sp_change < 1e-12) sp_change = 1.0;

    *opt_lambda = max_IAE / (4.0 * sp_change);

    /* Clamp to reasonable range */
    if (model->L > 0.0 && *opt_lambda < model->L) *opt_lambda = model->L;
    if (*opt_lambda > model->L * 10.0) *opt_lambda = model->L * 10.0;

    return lambda_tuning_pi(model, *opt_lambda, Kc, Ti);
}

/*===========================================================================
 * L8: IMC Filter Design Optimization
 *===========================================================================*/

/**
 * Design optimal IMC filter order for given robustness target
 *
 * L8 Advanced: Higher IMC filter order gives better disturbance
 * rejection but also higher controller order. For PID approximation,
 * filter_n = 2 gives PID structure; filter_n = 1 gives PI.
 *
 * This function determines the minimum filter order needed to
 * achieve a target Ms for a given process.
 *
 * @param model       FOPDT model
 * @param target_Ms   Desired maximum sensitivity
 * @return Recommended filter order (1=PI, 2=PID), or -1 if unachievable
 */
int lambda_recommend_imc_order(const fopdt_model_t *model, double target_Ms)
{
    if (!model || target_Ms <= 1.0) return -1;

    /* For filter_n=1 (PI), Ms ~ 1 + 0.5*L/lambda_min
     * where lambda_min = L (smallest practical lambda).
     * So Ms_min_PI = 1 + 0.5 = 1.5.
     *
     * For filter_n=2 (PID), Ms ~ 1 + 0.3*L/lambda_min
     * Ms_min_PID = 1 + 0.3 = 1.3.
     *
     * If target_Ms can be achieved with PI (target_Ms >= 1.5), use PI.
     * If tighter Ms needed (target_Ms < 1.5), use PID.
     */
    if (target_Ms >= 1.5) {
        return 1;  /* PI is sufficient */
    } else if (target_Ms >= 1.3) {
        return 2;  /* PID needed */
    } else {
        /* Target Ms < 1.3 may require higher-order IMC */
        return 2;  /* Best we can do with PID */
    }
}

/*===========================================================================
 * L8: Lambda Optimization Considering Multiple Criteria
 *===========================================================================*/

/**
 * Multi-objective lambda optimization
 *
 * L8 Advanced: Optimize lambda considering three objectives:
 * 1. Minimize IAE (performance)
 * 2. Minimize Ms (robustness)
 * 3. Minimize TV (control effort / valve wear)
 *
 * Returns the Pareto-optimal lambda for given weights.
 *
 * @param model            FOPDT model
 * @param w_perf, w_rob, w_eff  Weights for performance, robustness, effort
 * @param opt_lambda       Output: optimal lambda
 * @param Kc, Ti           Output: optimal PI parameters
 * @return 0 on success, -1 on error
 */
int lambda_multi_objective_optimize(const fopdt_model_t *model,
                                     double w_perf, double w_rob, double w_eff,
                                     double *opt_lambda,
                                     double *Kc, double *Ti)
{
    if (!model || !opt_lambda || !Kc || !Ti) return -1;

    /* Normalize weights */
    double w_sum = w_perf + w_rob + w_eff;
    if (w_sum <= 0.0) return -1;
    w_perf /= w_sum;
    w_rob  /= w_sum;
    w_eff  /= w_sum;

    /* Grid search over lambda */
    int n_points = 50;
    double lo = model->L * 0.5;
    double hi = model->L * 8.0;
    if (lo < 0.1) lo = 0.1;

    double best_cost = 1e100;
    double best_lambda = lo;
    double best_Kc = 0.0, best_Ti = 0.0;

    /* Reference values for normalization */
    double IAE_ref = 0.0, Ms_ref = 0.0, TV_ref = 0.0;

    for (int i = 0; i < n_points; i++) {
        double lambda = lo + (double)i / (double)(n_points - 1) * (hi - lo);
        double Kc_i, Ti_i;
        if (lambda_tuning_pi(model, lambda, &Kc_i, &Ti_i) != 0) continue;

        /* IAE estimate: proportional to lambda * |step| */
        double IAE = 4.0 * lambda;

        /* Ms estimate */
        double Ms = lambda_estimate_Ms(model, Kc_i, Ti_i);

        /* TV (control effort) estimate:
         * Increases with larger Kc and smaller lambda */
        double TV = Kc_i * 4.0 * lambda;

        /* Track reference values */
        if (i == 0) {
            IAE_ref = IAE;
            Ms_ref = Ms;
            TV_ref = TV;
        }

        /* Normalize */
        double IAE_n = IAE / (IAE_ref + 1e-12);
        double Ms_n  = Ms  / (Ms_ref + 1e-12);
        double TV_n  = TV  / (TV_ref + 1e-12);

        double cost = w_perf * IAE_n + w_rob * Ms_n + w_eff * TV_n;

        if (cost < best_cost) {
            best_cost = cost;
            best_lambda = lambda;
            best_Kc = Kc_i;
            best_Ti = Ti_i;
        }
    }

    *opt_lambda = best_lambda;
    *Kc = best_Kc;
    *Ti = best_Ti;

    return 0;
}

/*===========================================================================
 * L8: Process Noise Impact on Lambda Selection
 *===========================================================================*/

/**
 * Adjust lambda for measurement noise level
 *
 * L8 Advanced: Noisy measurements require larger lambda to avoid
 * excessive control action. The derivative filter also helps.
 *
 * Lambda adjustment:
 *   lambda_adj = lambda_base * (1 + SNR_threshold / SNR_actual)
 *
 * where SNR is the signal-to-noise ratio of the measurement.
 * For SNR >> threshold, lambda_adj ~ lambda_base.
 * For SNR << threshold, lambda_adj >> lambda_base (conservative).
 *
 * @param lambda_base  Lambda for noise-free case
 * @param SNR_actual   Actual signal-to-noise ratio
 * @param SNR_threshold  SNR below which lambda should increase (e.g., 10)
 * @return Adjusted lambda
 */
double lambda_adjust_for_noise(double lambda_base,
                                double SNR_actual, double SNR_threshold)
{
    if (SNR_actual <= 0.0) return lambda_base * 10.0;  /* Very noisy */
    if (SNR_actual >= SNR_threshold * 10.0) return lambda_base;  /* Clean */

    double factor = 1.0 + SNR_threshold / SNR_actual;
    if (factor > 5.0) factor = 5.0;  /* Cap at 5x */
    return lambda_base * factor;
}

/*===========================================================================
 * L8: Lambda for Cascade Control
 *===========================================================================*/

/**
 * Lambda tuning for cascade control (secondary + primary loop)
 *
 * L8 Advanced: Cascade control uses two nested PI controllers.
 * The secondary (inner) loop must be faster than the primary
 * (outer) loop by a factor of 3-5 for proper cascade action.
 *
 * Tuning sequence:
 * 1. Tune secondary loop with lambda_secondary = 2*L_secondary
 *    (aggressive, since inner loop must be fast)
 * 2. Characterize the closed-loop secondary as a new FOPDT
 * 3. Tune primary loop with lambda_primary = 3-5 * lambda_secondary
 *
 * @param K_primary, T_primary, L_primary    Primary process model
 * @param K_secondary, T_secondary, L_secondary  Secondary process model
 * @param lambda_ratio  Ratio lambda_primary/lambda_secondary (typical 5)
 * @param Kc1, Ti1     Output: primary PI parameters
 * @param Kc2, Ti2     Output: secondary PI parameters
 * @return 0 on success, -1 on error
 */
int lambda_tuning_cascade(double K_primary, double T_primary, double L_primary,
                           double K_secondary, double T_secondary, double L_secondary,
                           double lambda_ratio,
                           double *Kc1, double *Ti1,
                           double *Kc2, double *Ti2)
{
    if (!Kc1 || !Ti1 || !Kc2 || !Ti2) return -1;
    if (lambda_ratio < 3.0) lambda_ratio = 3.0;

    /* Step 1: Tune secondary (inner) loop aggressively */
    fopdt_model_t sec_model = { K_secondary, T_secondary, L_secondary, 0, 0, 0 };
    double lambda_sec = 2.0 * L_secondary;
    if (lambda_sec < T_secondary * 0.5) lambda_sec = T_secondary * 0.5;
    lambda_tuning_pi(&sec_model, lambda_sec, Kc2, Ti2);

    /* Step 2: Approximate closed-loop secondary as FOPDT */
    /* The secondary CL response has time constant ~ lambda_sec */
    double T_eff = T_primary + lambda_sec;
    double L_eff = L_primary + L_secondary;

    /* Step 3: Tune primary (outer) loop */
    fopdt_model_t prim_model = { K_primary, T_eff, L_eff, 0, 0, 0 };
    double lambda_prim = lambda_ratio * lambda_sec;
    lambda_tuning_pi(&prim_model, lambda_prim, Kc1, Ti1);

    return 0;
}
