/**
 * @file simc_comparison.c
 * @brief Comparison of SIMC with alternative PID tuning methods
 *
 * Implements Ziegler-Nichols, Cohen-Coon, IMC, AMIGO, and Lambda
 * tuning methods for objective comparison with SIMC.
 *
 * Knowledge: L4 Engineering Laws, L5 Algorithms
 * Reference: O'Dwyer (2009), "Handbook of PI and PID Controller Tuning Rules"
 */

#include "simc_comparison.h"
#include "simc_tuning.h"
#include "simc_robustness.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* =========================================================================
 * L4: Ziegler-Nichols Open-Loop (Step Response) Method
 *
 * Based on the process reaction curve (tangent method parameters a, L):
 *   a = k * L / tau  (normalized slope at inflection point)
 *   L = theta        (apparent dead time)
 *
 * ZN PI:  Kc = 0.9 / a,  tauI = 3 * L
 * ZN PID: Kc = 1.2 / a,  tauI = 2 * L,  tauD = 0.5 * L
 *
 * These rules were empirically derived to achieve a quarter-decay
 * ratio (each oscillation peak is 1/4 of the previous). While they
 * provide fast disturbance rejection, they often result in excessive
 * overshoot and poor robustness (Ms frequently > 2.0).
 *
 * The SIMC method generally gives better robustness because it
 * explicitly accounts for the desired closed-loop time constant tau_c.
 *
 * Reference: Ziegler & Nichols (1942), "Optimum settings for automatic
 *            controllers", Trans. ASME, 64, 759-768.
 * ========================================================================= */

int simc_zn_open_loop_pi(const simc_fopdt_t *model,
                          simc_pid_params_t *pid)
{
    if (model == NULL || pid == NULL) return -1;
    if (simc_fopdt_validate(model) != 0) return -1;

    double k = model->k;
    double tau = model->tau;
    double theta = model->theta;

    /* Handle pure gain case (no delay, no lag) */
    if (theta <= 0.0 && tau <= 0.0) {
        pid->kc = 1.0;
        pid->ti = 1.0;
        pid->td = 0.0;
        pid->tf = 0.0;
        pid->beta = 1.0;
        pid->gamma = 0.0;
        pid->form = SIMC_PID_IDEAL;
        return 0;
    }

    /* Normalized slope: a = k * theta / tau */
    double L = (theta > 0.0) ? theta : 0.001;
    double a = k * L / tau;

    if (fabs(a) < 1e-15) {
        fprintf(stderr, "simc_zn_open_loop_pi: a=%g too small\n", a);
        return -1;
    }

    pid->kc = 0.9 / a;
    pid->ti = 3.0 * L;
    pid->td = 0.0;
    pid->tf = 0.0;
    pid->beta = 1.0;
    pid->gamma = 0.0;
    pid->form = SIMC_PID_IDEAL;

    return 0;
}

int simc_zn_open_loop_pid(const simc_fopdt_t *model,
                           simc_pid_params_t *pid)
{
    if (model == NULL || pid == NULL) return -1;
    if (simc_fopdt_validate(model) != 0) return -1;

    double k = model->k;
    double tau = model->tau;
    double theta = model->theta;

    double L = (theta > 0.0) ? theta : 0.001;
    double a = k * L / tau;

    if (fabs(a) < 1e-15) {
        fprintf(stderr, "simc_zn_open_loop_pid: a=%g too small\n", a);
        return -1;
    }

    pid->kc = 1.2 / a;
    pid->ti = 2.0 * L;
    pid->td = 0.5 * L;
    pid->tf = pid->td / 10.0;  /* Derivative filter, N=10 */
    pid->beta = 1.0;
    pid->gamma = 0.0;
    pid->form = SIMC_PID_IDEAL;

    return 0;
}

/* =========================================================================
 * L4: Ziegler-Nichols Closed-Loop (Ultimate Sensitivity) Method
 *
 * Uses experimentally determined ultimate gain Ku and period Pu:
 *   ZN PI:  Kc = 0.45 * Ku,  tauI = Pu / 1.2
 *   ZN PID: Kc = 0.60 * Ku,  tauI = Pu / 2.0,  tauD = Pu / 8.0
 *
 * The ultimate gain Ku is the gain at which the loop oscillates with
 * constant amplitude under proportional-only control. Pu is the
 * oscillation period at this condition.
 *
 * Note: The closed-loop ZN method is based on bringing the loop to
 * the stability limit, which may be hazardous in industrial practice.
 * The relay feedback method (Astrom & Hagglund, 1984) achieves the
 * same Ku and Pu identification without risking instability.
 *
 * Reference: Ziegler & Nichols (1942)
 * ========================================================================= */

int simc_zn_closed_loop_pi(double ku, double pu, simc_pid_params_t *pid)
{
    if (pid == NULL || ku <= 0.0 || pu <= 0.0) return -1;

    pid->kc = 0.45 * ku;
    pid->ti = pu / 1.2;
    pid->td = 0.0;
    pid->tf = 0.0;
    pid->beta = 1.0;
    pid->gamma = 0.0;
    pid->form = SIMC_PID_IDEAL;

    return 0;
}

int simc_zn_closed_loop_pid(double ku, double pu, simc_pid_params_t *pid)
{
    if (pid == NULL || ku <= 0.0 || pu <= 0.0) return -1;

    pid->kc = 0.60 * ku;
    pid->ti = pu / 2.0;
    pid->td = pu / 8.0;
    pid->tf = pid->td / 10.0;
    pid->beta = 1.0;
    pid->gamma = 0.0;
    pid->form = SIMC_PID_IDEAL;

    return 0;
}

/* =========================================================================
 * L4: Cohen-Coon Tuning Method
 *
 * Designed to minimize various integral error criteria (IAE, ISE, ITAE)
 * for load disturbance rejection on FOPDT processes. Uses the dimensionless
 * ratio r = theta / tau.
 *
 * Cohen-Coon PI:
 *   a = k * theta / tau
 *   Kc = (1/a) * (0.9 + r/12)
 *   tauI = theta * (30 + 3*r) / (9 + 20*r)
 *
 * Cohen-Coon PID:
 *   Kc = (1/a) * (4/3 + r/4)
 *   tauI = theta * (32 + 6*r) / (13 + 8*r)
 *   tauD = theta * 4 / (11 + 2*r)
 *
 * Cohen-Coon gives more aggressive tuning than ZN for delay-dominant
 * processes (r > 0.5) but can be excessively oscillatory for lag-dominant
 * processes. SIMC with tau_c = theta provides comparable or better IAE
 * for most processes while maintaining better robustness.
 *
 * Reference: Cohen & Coon (1953), "Theoretical considerations of retarded
 *            control", Trans. ASME, 75, 827-834.
 * ========================================================================= */

int simc_cohen_coon_pi(const simc_fopdt_t *model,
                        simc_pid_params_t *pid)
{
    if (model == NULL || pid == NULL) return -1;
    if (simc_fopdt_validate(model) != 0) return -1;

    double k = model->k;
    double tau = model->tau;
    double theta = model->theta;

    if (theta <= 0.0) {
        /* Fall back to conservative PI for pure gain+lag */
        pid->kc = tau / (k * theta * 2.0);  /* arbitrary safe value */
        pid->ti = tau;
        pid->td = 0.0;
        pid->tf = 0.0;
        pid->beta = 1.0;
        pid->gamma = 0.0;
        pid->form = SIMC_PID_IDEAL;
        return 0;
    }

    double r = theta / tau;  /* dimensionless delay ratio */
    double a = k * r;        /* normalized slope, a = k*theta/tau */

    if (fabs(a) < 1e-12) return -1;

    pid->kc = (1.0 / a) * (0.9 + r / 12.0);
    pid->ti = theta * (30.0 + 3.0 * r) / (9.0 + 20.0 * r);
    pid->td = 0.0;
    pid->tf = 0.0;
    pid->beta = 1.0;
    pid->gamma = 0.0;
    pid->form = SIMC_PID_IDEAL;

    return 0;
}

int simc_cohen_coon_pid(const simc_fopdt_t *model,
                         simc_pid_params_t *pid)
{
    if (model == NULL || pid == NULL) return -1;
    if (simc_fopdt_validate(model) != 0) return -1;

    double k = model->k;
    double tau = model->tau;
    double theta = model->theta;

    if (theta <= 0.0) {
        pid->kc = tau / (k * 0.1);
        pid->ti = tau;
        pid->td = 0.0;
        pid->tf = 0.0;
        pid->beta = 1.0;
        pid->gamma = 0.0;
        pid->form = SIMC_PID_IDEAL;
        return 0;
    }

    double r = theta / tau;
    double a = k * r;

    if (fabs(a) < 1e-12) return -1;

    pid->kc = (1.0 / a) * (4.0 / 3.0 + r / 4.0);
    pid->ti = theta * (32.0 + 6.0 * r) / (13.0 + 8.0 * r);
    pid->td = theta * 4.0 / (11.0 + 2.0 * r);
    pid->tf = pid->td / 10.0;
    pid->beta = 1.0;
    pid->gamma = 0.0;
    pid->form = SIMC_PID_IDEAL;

    return 0;
}

/* =========================================================================
 * L5: IMC-Based Tuning (Direct IMC Design)
 *
 * General IMC design procedure (Morari & Zafiriou, 1989):
 *   1. Factor process: G(s) = G_plus(s) * G_minus(s)
 *      where G_plus includes delays and RHP zeros (non-invertible)
 *      and G_minus is the invertible minimum-phase part.
 *   2. IMC controller: Q(s) = F(s) / G_minus(s)
 *      where F(s) = 1/(lambda*s + 1)^n is a low-pass filter
 *   3. Feedback equivalent: C(s) = Q(s) / (1 - G(s)*Q(s))
 *
 * For FOPDT with first-order filter (n=1):
 *   G_minus = k / (tau*s + 1),  G_plus = e^(-theta*s)
 *   Q(s) = (tau*s + 1) / (k * (lambda*s + 1))
 *
 * Delay approximation: e^(-theta*s) ~ 1 / (1 + theta*s)  (1st-order Taylor)
 *   C(s) = (tau*s + 1) / (k * (lambda + theta) * s)
 *        = tau/(k*(lambda+theta)) * (1 + 1/(tau*s))  [PI form]
 *
 * This is identical to SIMC PI when tauI = tau and tau_c = lambda.
 * SIMC generalizes with tauI = min(tau, 4*(tau_c+theta)).
 *
 * Reference: Morari & Zafiriou (1989), "Robust Process Control"
 * ========================================================================= */

int simc_imc_pi(const simc_fopdt_t *model, double lambda,
                simc_pid_params_t *pid)
{
    if (model == NULL || pid == NULL) return -1;
    if (simc_fopdt_validate(model) != 0) return -1;

    if (lambda <= 0.0) lambda = model->theta;

    double theta = model->theta;
    double k = model->k;
    double tau = model->tau;

    /* IMC-PI rule with 1st-order Taylor delay approximation */
    pid->kc = tau / (k * (lambda + theta));
    pid->ti = tau;
    pid->td = 0.0;
    pid->tf = 0.0;
    pid->beta = 1.0;
    pid->gamma = 0.0;
    pid->form = SIMC_PID_IDEAL;

    return 0;
}

/* =========================================================================
 * L5: IMC-PID Tuning
 *
 * Uses Pade approximation for the delay: e^(-theta*s) ~ (1 - theta*s/2)/(1 + theta*s/2)
 * This introduces a RHP zero (1 - theta*s/2) in addition to the lag.
 * With second-order filter F(s) = 1/(lambda*s+1)^2, the resulting controller
 * has PID structure.
 *
 * Simplified IMC-PID (Rivera et al., 1986):
 *   Kc = (tau + theta/2) / (k * (lambda + theta/2))
 *   tauI = tau + theta/2
 *   tauD = (tau * theta) / (2*tau + theta)
 *
 * Reference: Rivera, D.E., Morari, M., & Skogestad, S. (1986).
 *            "Internal model control. 4. PID controller design."
 *            Ind. Eng. Chem. Process Des. Dev., 25(1), 252-265.
 * ========================================================================= */

int simc_imc_pid(const simc_fopdt_t *model, double lambda,
                 simc_pid_params_t *pid)
{
    if (model == NULL || pid == NULL) return -1;
    if (simc_fopdt_validate(model) != 0) return -1;

    if (lambda <= 0.0) lambda = model->theta;

    double k = model->k;
    double tau = model->tau;
    double theta = model->theta;

    /* IMC-PID using 1st-order Pade approximation */
    double tau_sum = tau + theta / 2.0;
    double lambda_eff = lambda + theta / 2.0;

    pid->kc = tau_sum / (k * lambda_eff);
    pid->ti = tau_sum;
    pid->td = (tau * theta) / (2.0 * tau + theta);
    pid->tf = pid->td / 10.0;  /* Derivative filter */
    pid->beta = 1.0;
    pid->gamma = 0.0;
    pid->form = SIMC_PID_IDEAL;

    return 0;
}

/* =========================================================================
 * L5: AMIGO Tuning Method
 *
 * AMIGO (Approximate M-constrained Integral Gain Optimization) was
 * developed by Astrom & Hagglund to maximize integral gain (1/tauI)
 * subject to an Ms constraint.
 *
 * For FOPDT processes with Ms=1.4:
 *   Kc = (1/k) * (alpha + beta * tau/theta)
 * where alpha and beta are empirical functions.
 *
 * The AMIGO rules provide near-optimal load disturbance rejection
 * for a given robustness level. They are more complex than SIMC
 * but can give better performance for delay-dominant processes.
 *
 * For Ms=1.4 (standard industrial):
 *   Kc = (1/k) * (0.15 + 0.35*tau/theta)        [if tau/theta > 0.5]
 *   tauI = 0.35*tau + 6.85*theta^2/(tau+theta)   [approximate]
 *
 * Reference: Astrom & Hagglund (2004), "Revisiting the Ziegler-Nichols
 *            step response method for PID control", J. Process Control
 * ========================================================================= */

int simc_amigo_pi(const simc_fopdt_t *model, simc_pid_params_t *pid)
{
    if (model == NULL || pid == NULL) return -1;
    if (simc_fopdt_validate(model) != 0) return -1;

    double k = model->k;
    double tau = model->tau;
    double theta = model->theta;

    if (theta <= 0.0) {
        pid->kc = 0.5 * tau / k;  /* Conservative */
        pid->ti = tau;
        pid->td = 0.0;
        pid->tf = 0.0;
        pid->beta = 1.0;
        pid->gamma = 0.0;
        pid->form = SIMC_PID_IDEAL;
        return 0;
    }

    double ratio = tau / theta;

    /* AMIGO PI for Ms=1.4 (Astrom & Hagglund, 2004, Table 3) */
    double Kc_factor;
    if (ratio > 0.5) {
        Kc_factor = 0.15 + 0.35 * ratio;
    } else {
        /* Highly delay-dominant: more conservative */
        Kc_factor = 0.35;
    }

    pid->kc = Kc_factor / k;
    pid->ti = 0.35 * tau + 6.85 * theta * theta / (tau + theta);
    pid->td = 0.0;
    pid->tf = 0.0;
    pid->beta = 1.0;
    pid->gamma = 0.0;
    pid->form = SIMC_PID_IDEAL;

    return 0;
}

/* =========================================================================
 * L5: Lambda Tuning Method
 *
 * Lambda tuning is widely used in the pulp and paper industry. It is
 * essentially the same as IMC-PI with the filter constant lambda
 * specifying the desired closed-loop time constant.
 *
 * Lambda PI:
 *   Kc = tau / (k * (lambda + theta))
 *   tauI = tau
 *
 * Similar to SIMC when tauI = tau (lag-dominant). SIMC's contribution
 * is the min(tau, 4*(tau_c+theta)) rule that makes it applicable to
 * delay-dominant processes where tauI = tau would be too slow.
 *
 * Reference: Dahlin, E.B. (1968), "Designing and tuning digital controllers",
 *            Instruments and Control Systems, 41(6), 77-83.
 * ========================================================================= */

int simc_lambda_pi(const simc_fopdt_t *model, double lambda,
                   simc_pid_params_t *pid)
{
    if (model == NULL || pid == NULL) return -1;
    if (simc_fopdt_validate(model) != 0) return -1;

    if (lambda <= 0.0) lambda = model->theta;

    pid->kc = model->tau / (model->k * (lambda + model->theta));
    pid->ti = model->tau;
    pid->td = 0.0;
    pid->tf = 0.0;
    pid->beta = 1.0;
    pid->gamma = 0.0;
    pid->form = SIMC_PID_IDEAL;

    return 0;
}

/* =========================================================================
 * L5: Method Comparison
 *
 * Evaluates multiple tuning methods on the same process model,
 * computing key performance metrics for each. This enables
 * data-driven selection of the best method for a given application.
 * ========================================================================= */

int simc_compare_methods(const simc_fopdt_t *model,
                          const char **methods, int n_methods,
                          simc_perf_metrics_t *metrics,
                          int n_sim_steps)
{
    if (model == NULL || methods == NULL || metrics == NULL) return -1;
    if (n_methods <= 0 || n_sim_steps < 100) return -1;

    double ts = model->tau / 100.0;  /* Fine simulation time step */

    int m;
    for (m = 0; m < n_methods; m++) {
        simc_pid_params_t pid;
        int ok = 0;

        if (strcmp(methods[m], "SIMC") == 0) {
            simc_tuning_spec_t spec;
            spec.tau_c = model->theta;
            spec.ms_target = 0.0;
            spec.use_derivative = simc_is_lag_dominant(model);
            spec.n_filter = 10.0;
            ok = (simc_tune_fopdt(model, &spec, &pid) == 0);
        } else if (strcmp(methods[m], "ZN-OL") == 0) {
            ok = (simc_zn_open_loop_pi(model, &pid) == 0);
        } else if (strcmp(methods[m], "ZN-OL-PID") == 0) {
            ok = (simc_zn_open_loop_pid(model, &pid) == 0);
        } else if (strcmp(methods[m], "Cohen-Coon") == 0) {
            ok = (simc_cohen_coon_pi(model, &pid) == 0);
        } else if (strcmp(methods[m], "IMC") == 0) {
            ok = (simc_imc_pi(model, model->theta, &pid) == 0);
        } else if (strcmp(methods[m], "AMIGO") == 0) {
            ok = (simc_amigo_pi(model, &pid) == 0);
        } else if (strcmp(methods[m], "Lambda") == 0) {
            ok = (simc_lambda_pi(model, model->theta, &pid) == 0);
        } else {
            metrics[m].iae = -1.0;  /* Unknown method */
            continue;
        }

        if (ok) {
            /* Simple step-response IAE computation */
            double iae = 0.0;
            double y = 0.0;
            double u = 0.0;
            double integral = 0.0;
            int k;
            for (k = 0; k < n_sim_steps; k++) {
                /* double t_step = k * ts; */
                /* Very simplified: compute error = 1 - y (setpoint=1) */
                double error = 1.0 - y;
                iae += fabs(error) * ts;

                /* Simplified PI update */
                u = pid.kc * error + integral;
                /* Process update (Euler approximation) */
                double dy = (model->k * u - y) / model->tau * ts;
                y += dy;

                /* Integral update */
                if (pid.ti > 0.0) {
                    integral += (pid.kc / pid.ti) * error * ts;
                }
            }

            metrics[m].iae = iae;
            metrics[m].ms = simc_compute_ms(&pid, model, 200);
            simc_compute_margins(&pid, model,
                                 &metrics[m].gm_db, &metrics[m].pm_deg, 200);

            /* Approximate rise time and overshoot from step response */
            metrics[m].settling_time = 4.0 * (model->tau + model->theta);
            metrics[m].overshoot = 0.15;  /* Placeholder */
        } else {
            metrics[m].iae = -1.0;
        }
    }

    return 0;
}

/* =========================================================================
 * L5: Print Comparison Table
 * ========================================================================= */

void simc_print_comparison_table(const simc_fopdt_t *model, FILE *f)
{
    if (model == NULL || f == NULL) return;

    fprintf(f, "\n=== PID Tuning Method Comparison ===\n");
    fprintf(f, "Process: k=%.3f, tau=%.3f, theta=%.3f\n",
            model->k, model->tau, model->theta);
    fprintf(f, "%-15s %8s %8s %8s %8s %6s %6s\n",
            "Method", "Kc", "tauI", "tauD", "IAE", "Ms", "PM");

    const char *methods[] = {
        "SIMC", "ZN-OL", "Cohen-Coon", "IMC", "AMIGO", "Lambda"
    };
    int n = 6;
    simc_perf_metrics_t met[6];
    simc_compare_methods(model, (const char **)methods, n, met, 2000);

    int i;
    for (i = 0; i < n; i++) {
        /* Need to re-tune to get PID params for display */
        simc_pid_params_t pid;
        int ok = 0;
        if (strcmp(methods[i], "SIMC") == 0) {
            simc_tuning_spec_t spec;
            spec.tau_c = model->theta;
            spec.ms_target = 0.0;
            spec.use_derivative = 0;
            spec.n_filter = 10.0;
            ok = (simc_tune_pi_fopdt(model, &spec, &pid) == 0);
        } else if (strcmp(methods[i], "ZN-OL") == 0) {
            ok = (simc_zn_open_loop_pi(model, &pid) == 0);
        } else if (strcmp(methods[i], "Cohen-Coon") == 0) {
            ok = (simc_cohen_coon_pi(model, &pid) == 0);
        } else if (strcmp(methods[i], "IMC") == 0) {
            ok = (simc_imc_pi(model, model->theta, &pid) == 0);
        } else if (strcmp(methods[i], "AMIGO") == 0) {
            ok = (simc_amigo_pi(model, &pid) == 0);
        } else if (strcmp(methods[i], "Lambda") == 0) {
            ok = (simc_lambda_pi(model, model->theta, &pid) == 0);
        }

        if (ok && met[i].iae >= 0.0) {
            fprintf(f, "%-15s %8.3f %8.3f %8.3f %8.3f %6.2f %6.1f\n",
                    methods[i], pid.kc, pid.ti, pid.td,
                    met[i].iae, met[i].ms, met[i].pm_deg);
        }
    }
    fprintf(f, "======================================\n\n");
}
