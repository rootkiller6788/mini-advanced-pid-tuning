/**
 * @file lambda_tuning.c
 * @brief Core Lambda Tuning Implementation
 *
 * Implements the fundamental lambda tuning formulas for PI and PID
 * control of First-Order-Plus-Dead-Time (FOPDT) processes.
 *
 * Knowledge Levels: L4 Engineering Laws, L5 Algorithms
 */

#include "lambda_tuning.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*===========================================================================
 * L1/L2: Memory Management
 *===========================================================================*/

fopdt_model_t *lambda_fopdt_create(double K, double T, double L)
{
    if (K <= 0.0 || T <= 0.0 || L < 0.0) {
        return NULL;  /* Invalid physical parameters */
    }
    fopdt_model_t *model = (fopdt_model_t *)malloc(sizeof(fopdt_model_t));
    if (!model) return NULL;
    model->K = K;
    model->T = T;
    model->L = L;
    model->bias = 0.0;
    model->y0 = 0.0;
    model->u0 = 0.0;
    return model;
}

void lambda_fopdt_free(fopdt_model_t *model)
{
    free(model);
}

step_response_t *lambda_step_allocate(int n_samples)
{
    if (n_samples <= 0) return NULL;
    step_response_t *sr = (step_response_t *)malloc(sizeof(step_response_t));
    if (!sr) return NULL;
    sr->time   = (double *)calloc((size_t)n_samples, sizeof(double));
    sr->output = (double *)calloc((size_t)n_samples, sizeof(double));
    sr->input  = (double *)calloc((size_t)n_samples, sizeof(double));
    if (!sr->time || !sr->output || !sr->input) {
        free(sr->time); free(sr->output); free(sr->input);
        free(sr);
        return NULL;
    }
    sr->n_samples = n_samples;
    sr->dt = 0.0;
    sr->step_magnitude = 0.0;
    sr->start_time = 0.0;
    return sr;
}

void lambda_step_free(step_response_t *sr)
{
    if (sr) {
        free(sr->time);
        free(sr->output);
        free(sr->input);
        free(sr);
    }
}

sim_result_t *lambda_sim_result_allocate(int n_steps)
{
    if (n_steps <= 0) return NULL;
    sim_result_t *sr = (sim_result_t *)malloc(sizeof(sim_result_t));
    if (!sr) return NULL;
    sr->t = (double *)calloc((size_t)n_steps, sizeof(double));
    sr->y = (double *)calloc((size_t)n_steps, sizeof(double));
    sr->u = (double *)calloc((size_t)n_steps, sizeof(double));
    sr->r = (double *)calloc((size_t)n_steps, sizeof(double));
    sr->e = (double *)calloc((size_t)n_steps, sizeof(double));
    if (!sr->t || !sr->y || !sr->u || !sr->r || !sr->e) {
        free(sr->t); free(sr->y); free(sr->u); free(sr->r); free(sr->e);
        free(sr);
        return NULL;
    }
    sr->n_steps = n_steps;
    sr->IAE = 0.0; sr->ISE = 0.0; sr->ITAE = 0.0; sr->TV = 0.0;
    sr->settling_time = 0.0; sr->overshoot_pct = 0.0;
    return sr;
}

void lambda_sim_result_free(sim_result_t *sr)
{
    if (sr) {
        free(sr->t); free(sr->y); free(sr->u); free(sr->r); free(sr->e);
        free(sr);
    }
}

/*===========================================================================
 * L2: Analytical FOPDT Step Response
 *===========================================================================*/

double lambda_fopdt_step_response(const fopdt_model_t *model,
                                   double t, double du)
{
    /* L2 Core Concept: y(t) = y0 + K*du * (1 - exp(-max(0, t-L)/T))
     *
     * This is the analytical solution of the FOPDT ODE:
     *   T * dy/dt + y(t) = K * u(t - L)
     *
     * with initial condition y(0) = y0 and step input at t = 0.
     *
     * The max(0, t-L) implements the Heaviside step function:
     * for t < L, the exponent is 0/T = 0, so exp(0) = 1, and
     * y(t) = y0 + K*du*(1-1) = y0 (no response yet).
     */
    if (!model) return 0.0;
    double tau = t - model->L;
    if (tau < 0.0) tau = 0.0;
    return model->y0 + model->K * du * (1.0 - exp(-tau / model->T));
}

int lambda_generate_step_curve(const fopdt_model_t *model,
                                double step_magnitude,
                                double dt, int n_samples,
                                step_response_t *sr)
{
    if (!model || !sr || n_samples <= 0 || dt <= 0.0) return -1;
    if (sr->n_samples != n_samples) return -1;

    sr->dt = dt;
    sr->step_magnitude = step_magnitude;
    sr->start_time = 0.0;

    for (int i = 0; i < n_samples; i++) {
        double t = i * dt;
        sr->time[i] = t;
        sr->input[i] = (t >= 0.0) ? model->u0 + step_magnitude : model->u0;
        sr->output[i] = lambda_fopdt_step_response(model, t, step_magnitude);
    }
    return 0;
}

/*===========================================================================
 * L4: Core Lambda Tuning Formulas (Dahlin, 1968)
 *===========================================================================*/

int lambda_tuning_pi(const fopdt_model_t *model, double lambda,
                     double *Kc, double *Ti)
{
    /* L4 Fundamental Law / L5 Algorithm.
     *
     * Derivation:
     * Desired CLTF:  H(s) = exp(-L*s) / (lambda*s + 1)
     * Process:       G(s) = K*exp(-L*s) / (T*s + 1)
     * Controller:    C(s) = H / (G*(1-H))
     *
     * With exp(-L*s) ~ 1 - L*s (1st order Taylor):
     *   C(s) = (T*s+1) / (K*lambda*s) * (1 + L*s)   [approx for small Ls]
     *        = T/(K*(lambda+L)) + 1/(K*(lambda+L)*s) + T*L/(K*lambda*(lambda+L))*s
     *
     * For PI: ignore the s term (no derivative). Matching Kc*(1 + 1/(Ti*s)):
     *   Kc = T / (K * (lambda + L))
     *   Ti = T
     *
     * Boundary conditions:
     * - K must be > 0 (positive process gain for self-regulating)
     * - T must be > 0 (stable first-order process)
     * - lambda must be > 0 (stable desired closed loop)
     * - L >= 0 (dead time must be non-negative)
     */
    if (!model || !Kc || !Ti) return -1;
    if (model->K <= 0.0 || model->T <= 0.0 || model->L < 0.0) return -1;
    if (lambda <= 0.0) return -1;

    double denom = model->K * (lambda + model->L);
    if (denom <= 0.0) return -1;

    *Kc = model->T / denom;
    *Ti = model->T;
    return 0;
}

int lambda_tuning_pid(const fopdt_model_t *model, double lambda,
                      double *Kc, double *Ti, double *Td)
{
    /* L4 Fundamental Law / L5 Algorithm.
     *
     * Uses the "half-rule" for dead time apportionment:
     * Half of L is treated as integral lag, half as pure delay.
     * This allows the PID controller to use derivative action
     * for dead time compensation.
     *
     * Formulas:
     *   Kc = (T + L/2) / (K * (lambda + L/2))
     *   Ti = T + L/2
     *   Td = (T * L) / (2*T + L)
     *
     * For the Td formula:
     * - When L << T (lag-dominant): Td -> T*L/(2T) = L/2 (small)
     * - When T << L (dead-time-dominant): Td -> T*L/L = T (capped)
     * - When T = L: Td = T*T/(3T) = T/3
     *
     * Use PI instead of PID when L/T < 0.2 (lag-dominant),
     * as derivative provides negligible benefit and amplifies noise.
     */
    if (!model || !Kc || !Ti || !Td) return -1;
    if (model->K <= 0.0 || model->T <= 0.0 || model->L < 0.0) return -1;
    if (lambda <= 0.0) return -1;

    double T_eff = model->T + model->L / 2.0;
    double lambda_eff = lambda + model->L / 2.0;
    double denom = model->K * lambda_eff;

    if (denom <= 0.0) return -1;

    *Kc = T_eff / denom;
    *Ti = T_eff;
    *Td = (model->T * model->L) / (2.0 * model->T + model->L);
    return 0;
}

int lambda_tuning_full(const fopdt_model_t *model,
                       const lambda_design_t *design,
                       lambda_tuning_result_t *result)
{
    /* L4-L5 Combined: Complete lambda tuning workflow.
     *
     * Steps:
     * 1. Validate inputs
     * 2. Choose PI or PID based on design->use_derivative
     * 3. Compute tuning parameters
     * 4. Convert between PID forms
     * 5. Estimate robustness metrics
     * 6. Generate text recommendation
     */
    if (!model || !design || !result) return -1;
    if (model->K <= 0.0 || model->T <= 0.0 || model->L < 0.0) return -1;
    if (design->lambda <= 0.0) return -1;

    memset(result, 0, sizeof(lambda_tuning_result_t));

    double Kc, Ti, Td;
    int ok;

    if (design->use_derivative) {
        ok = lambda_tuning_pid(model, design->lambda, &Kc, &Ti, &Td);
    } else {
        ok = lambda_tuning_pi(model, design->lambda, &Kc, &Ti);
        Td = 0.0;
    }
    if (ok != 0) return -1;

    /* Fill ISA form parameters */
    result->pid.Kc_isa = Kc;
    result->pid.Ti_isa = Ti;
    result->pid.Td_isa = Td;
    result->pid.N_isa = 8.0;  /* Default derivative filter */

    /* Convert to parallel form */
    lambda_convert_isa_to_parallel(&result->pid,
                                    &result->pid.Kp,
                                    &result->pid.Ki,
                                    &result->pid.Kd);

    /* Convert to series form */
    lambda_convert_isa_to_series(&result->pid, &result->pid);

    /* Robustness metrics */
    result->lambda_over_L = design->lambda / model->L;

    /* Estimate gain margin:
     * For lambda-tuned PI, GM ~ 2 + (lambda/L - 1) * 1.5
     * Formula derived from Skogestad & Postlethwaite (2005) for FOPDT.
     */
    if (model->L > 0.0) {
        double ratio = design->lambda / model->L;
        result->gain_margin = 2.0 + (ratio - 1.0) * 1.5;
        if (result->gain_margin < 1.5) result->gain_margin = 1.5;
    } else {
        result->gain_margin = 10.0;  /* Dead-time-free: very robust */
    }

    /* Phase margin estimate:
     * PM ~ 45 + 15 * ln(lambda/L)  [degrees]
     * From Astrom & Hagglund (1995), Section 7.4.
     */
    if (model->L > 0.0) {
        double ratio = design->lambda / model->L;
        result->phase_margin = 45.0 + 15.0 * log(ratio);
        if (result->phase_margin < 20.0) result->phase_margin = 20.0;
        if (result->phase_margin > 80.0) result->phase_margin = 80.0;
    } else {
        result->phase_margin = 80.0;
    }

    /* Ms estimate: Ms ~ 1 + 0.5 * L/lambda */
    result->Ms = lambda_estimate_Ms(model, Kc, Ti);

    /* Mt estimate: Mt ~ 1 + 0.3 * L/lambda */
    if (model->L > 0.0) {
        result->Mt = 1.0 + 0.3 * model->L / design->lambda;
    } else {
        result->Mt = 1.0;
    }

    /* Estimated closed-loop time constant */
    result->closed_loop_T = design->lambda;

    /* Textual recommendation based on robustness */
    if (result->lambda_over_L >= 2.0) {
        result->recommendation =
            "Robust design. Good for regulatory control and processes "
            "with uncertain dynamics. Recommended for most applications.";
    } else if (result->lambda_over_L >= 1.5) {
        result->recommendation =
            "Moderate design. Good balance of performance and robustness. "
            "Suitable for well-characterized processes.";
    } else if (result->lambda_over_L >= 1.0) {
        result->recommendation =
            "Aggressive design. Fast setpoint tracking but may oscillate "
            "with model mismatch. Verify robustness before commissioning.";
    } else {
        result->recommendation =
            "Too aggressive. Risk of instability. Increase lambda to at "
            "least 1.0*L. Not recommended for industrial deployment.";
    }

    return 0;
}

int lambda_verify_robustness(const lambda_tuning_result_t *result)
{
    /* L4 Engineering Rule: lambda/L ratio is the primary robustness
     * indicator for lambda-tuned controllers.
     */
    if (!result) return -1;
    if (result->lambda_over_L >= 1.5) return 1;   /* robust */
    if (result->lambda_over_L >= 1.0) return 0;   /* marginal */
    return -1;  /* aggressive */
}

/*===========================================================================
 * L3: PID Form Conversions
 *===========================================================================*/

void lambda_convert_isa_to_parallel(const pid_params_t *isa,
                                    double *Kp, double *Ki, double *Kd)
{
    /* L3 Engineering Structure.
     * ISA -> Parallel:
     *   Kp = Kc_isa
     *   Ki = Kc_isa / Ti_isa
     *   Kd = Kc_isa * Td_isa
     *
     * The parallel form is used by Siemens SIMATIC S7 (CONT_C block).
     * Division by zero is guarded: if Ti_isa is 0, Ki is set to 0
     * (which disables integral action).
     */
    if (!isa || !Kp || !Ki || !Kd) return;

    *Kp = isa->Kc_isa;

    if (isa->Ti_isa > 0.0) {
        *Ki = isa->Kc_isa / isa->Ti_isa;
    } else {
        *Ki = 0.0;  /* Integral action disabled */
    }

    *Kd = isa->Kc_isa * isa->Td_isa;
}

void lambda_convert_parallel_to_isa(double Kp, double Ki, double Kd,
                                    double *Kc_isa, double *Ti_isa,
                                    double *Td_isa)
{
    /* L3 Engineering Structure.
     * Parallel -> ISA:
     *   Kc_isa = Kp
     *   Ti_isa = Kp / Ki    (requires Ki > 0)
     *   Td_isa = Kd / Kp    (requires Kp > 0)
     */
    if (!Kc_isa || !Ti_isa || !Td_isa) return;

    *Kc_isa = Kp;

    if (Ki > 0.0 && Kp > 0.0) {
        *Ti_isa = Kp / Ki;
    } else {
        *Ti_isa = 0.0;  /* Integral disabled or gain zero */
    }

    if (Kp > 0.0) {
        *Td_isa = Kd / Kp;
    } else {
        *Td_isa = 0.0;
    }
}

int lambda_convert_isa_to_series(const pid_params_t *isa,
                                  pid_params_t *series)
{
    /* L3 Engineering Structure.
     *
     * Series form: C(s) = Kc' * (1 + 1/(Ti'*s)) * (1 + Td'*s)
     * The equivalence to ISA form requires Ti_isa >= 4*Td_isa.
     *
     * Conversion formula (Astrom & Hagglund 1995, Eq 3.21-3.23):
     *   F = 0.5 * (1 + sqrt(1 - 4*Td_isa/Ti_isa))
     *   Kc_series = Kc_isa * F
     *   Ti_series = Ti_isa * F
     *   Td_series = Ti_isa * (1 - F)
     *
     * When Ti_isa < 4*Td_isa, the series form requires complex zeros
     * and cannot be realized as a cascade PI * PD. In this case,
     * we return -1 to indicate the conversion is not realizable.
     */
    if (!isa || !series) return -1;
    if (isa->Ti_isa <= 0.0) return -1;

    /* Check realizability condition */
    if (isa->Ti_isa < 4.0 * isa->Td_isa) {
        /* Series form not realizable: complex zeros.
         * Set series parameters to ISA values as approximation. */
        series->Kc_series = isa->Kc_isa;
        series->Ti_series = isa->Ti_isa;
        series->Td_series = isa->Td_isa;
        return -1;
    }

    double discriminant = 1.0 - 4.0 * isa->Td_isa / isa->Ti_isa;
    double F = 0.5 * (1.0 + sqrt(discriminant));

    series->Kc_series = isa->Kc_isa * F;
    series->Ti_series = isa->Ti_isa * F;
    series->Td_series = isa->Ti_isa * (1.0 - F);

    /* Copy ISA parameters as well for completeness */
    series->Kc_isa = isa->Kc_isa;
    series->Ti_isa = isa->Ti_isa;
    series->Td_isa = isa->Td_isa;
    series->N_isa = isa->N_isa;
    series->Kp = isa->Kp;
    series->Ki = isa->Ki;
    series->Kd = isa->Kd;

    return 0;
}

/*===========================================================================
 * L4: Lambda Recommendation
 *===========================================================================*/

double lambda_recommend_from_L(double L, int robustness_level)
{
    /* L4 Engineering Guideline: lambda = factor * L
     *
     * factor depends on desired robustness:
     *   level 1 (aggressive): factor = 1.0
     *   level 2 (moderate):   factor = 2.0
     *   level 3 (robust):     factor = 3.0
     *
     * These factors ensure lambda/L >= 1, which is the
     * minimum for stable lambda-tuned control.
     */
    if (L <= 0.0) return -1.0;

    double factor;
    switch (robustness_level) {
        case 1: factor = 1.0; break;
        case 2: factor = 2.0; break;
        case 3: factor = 3.0; break;
        default: return -1.0;
    }
    return factor * L;
}

/*===========================================================================
 * L5: Skogestad SIMC Tuning
 *===========================================================================*/

int lambda_skogestad_simc_pi(const fopdt_model_t *model, double lambda,
                             double *Kc, double *Ti)
{
    /* L5 Algorithm: Skogestad SIMC PI tuning (2003).
     *
     * Formulas:
     *   Kc = (1/K) * T / (tau_c + L)
     *   Ti = min(T, 4*(tau_c + L))
     *
     * The min() in Ti is the key innovation of SIMC. For lag-dominant
     * processes (T >> tau_c + L), Ti = 4*(tau_c+L) < T, which prevents
     * integral windup. For delay-dominant processes (L >> T),
     * Ti = T provides the standard lambda tuning result.
     *
     * Reference: Skogestad, S. (2003) "Simple analytic rules for model
     * reduction and PID controller tuning", J. Process Control, 13, 291-309.
     */
    if (!model || !Kc || !Ti) return -1;
    if (model->K <= 0.0 || model->T <= 0.0 || model->L < 0.0) return -1;
    if (lambda <= 0.0) return -1;

    *Kc = (1.0 / model->K) * model->T / (lambda + model->L);

    double ti_candidate = 4.0 * (lambda + model->L);
    *Ti = (model->T < ti_candidate) ? model->T : ti_candidate;

    /* Ensure Ti is positive */
    if (*Ti <= 0.0) *Ti = model->T;

    return 0;
}

/*===========================================================================
 * L5: IMC-Based PID
 *===========================================================================*/

int lambda_imc_pid(const fopdt_model_t *model, double lambda,
                   int filter_n, double *Kc, double *Ti, double *Td)
{
    /* L5 Algorithm: IMC-based PID design.
     *
     * For FOPDT: G(s) = K*exp(-L*s)/(T*s + 1)
     *
     * Factorize: G_plus = K/(T*s+1), G_minus = exp(-L*s)
     *
     * IMC filter: F(s) = 1/(lambda*s + 1)^filter_n
     *
     * IMC controller: Q = G_plus_inv * F = (T*s+1)/K * 1/(lambda*s+1)^n
     *
     * Feedback equivalent: C = Q / (1 - G*Q)
     *   C = (T*s+1) / (K * ((lambda*s+1)^n - exp(-L*s)))
     *
     * For filter_n=1 (PI):
     *   exp(-L*s) ~ 1 - L*s  (1st order Taylor)
     *   C = (T*s+1) / (K*(lambda+L)*s)  // same as lambda PI!
     *
     * For filter_n=2 (PID):
     *   exp(-L*s) ~ 1 - L*s + (L*s)^2/2  (2nd order Taylor)
     *   C ~ (T*s+1)/(K*((lambda*s+1)^2 - (1-L*s+(L*s)^2/2)))
     *     = (T*s+1)/(K*(2*lambda*s + lambda^2*s^2 + L*s - L^2*s^2/2))
     *   // After partial fraction expansion and PID matching...
     *   // This yields the lambda tuning PID formulas.
     *
     * Reference: Morari, M. and Zafiriou, E. (1989) "Robust Process
     * Control", Prentice Hall.
     */
    if (!model || !Kc || !Ti || !Td) return -1;
    if (model->K <= 0.0 || model->T <= 0.0 || model->L < 0.0) return -1;
    if (lambda <= 0.0) return -1;

    if (filter_n == 1) {
        /* IMC-PI: equivalent to standard lambda tuning PI */
        *Td = 0.0;
        return lambda_tuning_pi(model, lambda, Kc, Ti);
    } else if (filter_n == 2) {
        /* IMC-PID with 2nd-order filter */
        return lambda_tuning_pid(model, lambda, Kc, Ti, Td);
    } else {
        /* Unsupported filter order */
        return -1;
    }
}

/*===========================================================================
 * L5: Chien-Hrones-Reswick (CHR) Tuning
 *===========================================================================*/

int lambda_chr_tuning(const fopdt_model_t *model, int mode, int overshoot,
                      double *Kc, double *Ti, double *Td)
{
    /* L5 Algorithm: CHR tuning rules (Chien, Hrones, Reswick, 1952).
     *
     * CHR provides setpoint and disturbance rejection variants.
     * Used here as comparison baseline against lambda tuning.
     *
     * PI parameters:
     *   Setpoint, 0% overshoot:  Kc=0.35*T/(K*L), Ti=1.2*T
     *   Setpoint, 20% overshoot: Kc=0.6*T/(K*L),  Ti=1.0*T
     *   Disturbance, 0% OS:      Kc=0.6*T/(K*L),  Ti=4.0*L
     *   Disturbance, 20% OS:     Kc=0.7*T/(K*L),  Ti=2.3*L
     *
     * PID parameters (setpoint mode):
     *   0% overshoot:  Kc=0.6*T/(K*L),  Ti=1.0*T,    Td=0.5*L
     *   20% overshoot: Kc=0.95*T/(K*L), Ti=1.4*T,    Td=0.47*L
     *
     * PID parameters (disturbance mode):
     *   0% overshoot:  Kc=0.95*T/(K*L), Ti=2.4*L,    Td=0.42*L
     *   20% overshoot: Kc=1.2*T/(K*L),  Ti=2.0*L,    Td=0.42*L
     *
     * CHR requires L > 0. For lag-dominant processes (L~0),
     * CHR gives infinite gain. Lambda tuning handles this gracefully.
     */
    if (!model || !Kc || !Ti || !Td) return -1;
    if (model->K <= 0.0 || model->T <= 0.0 || model->L <= 0.0) return -1;

    *Kc = 0.0; *Ti = 0.0; *Td = 0.0;

    if (!overshoot) {
        /* 0% overshoot */
        if (mode == 0) {
            /* Setpoint tracking */
            *Kc = 0.35 * model->T / (model->K * model->L);
            *Ti = 1.2 * model->T;
            /* PID adds derivative for dead-time compensation */
            if (model->L / model->T > 0.2) {
                *Kc = 0.6 * model->T / (model->K * model->L);
                *Ti = model->T;
                *Td = 0.5 * model->L;
            }
        } else {
            /* Disturbance rejection */
            *Kc = 0.6 * model->T / (model->K * model->L);
            *Ti = 4.0 * model->L;
            if (model->L / model->T > 0.2) {
                *Kc = 0.95 * model->T / (model->K * model->L);
                *Ti = 2.4 * model->L;
                *Td = 0.42 * model->L;
            }
        }
    } else {
        /* 20% overshoot */
        if (mode == 0) {
            /* Setpoint tracking */
            *Kc = 0.6 * model->T / (model->K * model->L);
            *Ti = model->T;
            if (model->L / model->T > 0.2) {
                *Kc = 0.95 * model->T / (model->K * model->L);
                *Ti = 1.4 * model->T;
                *Td = 0.47 * model->L;
            }
        } else {
            /* Disturbance rejection */
            *Kc = 0.7 * model->T / (model->K * model->L);
            *Ti = 2.3 * model->L;
            if (model->L / model->T > 0.2) {
                *Kc = 1.2 * model->T / (model->K * model->L);
                *Ti = 2.0 * model->L;
                *Td = 0.42 * model->L;
            }
        }
    }
    return 0;
}

/*===========================================================================
 * L5: Closed-Loop Dynamics Analysis
 *===========================================================================*/

void lambda_closed_loop_dynamics(const fopdt_model_t *model,
                                  double Kc, double Ti,
                                  double *zeta, double *wn)
{
    /* L5 Analysis: Estimate zeta and wn for the closed-loop response.
     *
     * For PI-controlled FOPDT with 1st-order Taylor dead time approximation:
     *
     * Characteristic equation:
     *   1 + C(s)*G(s) ~ 0
     *   1 + Kc*K*(Ti*s+1)*exp(-L*s)/(Ti*s*(T*s+1)) ~ 0
     *
     * With exp(-L*s) ~ 1 - L*s:
     *   Ti*T*s^2 + (Ti - Kc*K*L)*s + Kc*K ~ 0
     *
     * Standard second-order form: s^2 + 2*zeta*wn*s + wn^2 = 0
     *
     * So:
     *   wn = sqrt(Kc*K / (Ti*T))
     *   zeta = (Ti - Kc*K*L) / (2 * sqrt(Kc*K*Ti*T))
     */
    if (!model || !zeta || !wn) return;

    /* Guard against pathological cases */
    if (Ti <= 0.0 || model->T <= 0.0 || Kc <= 0.0) {
        *zeta = 0.0;
        *wn = 0.0;
        return;
    }

    double wn_sq = Kc * model->K / (Ti * model->T);
    if (wn_sq <= 0.0) {
        *wn = 0.0;
        *zeta = 0.0;
        return;
    }
    *wn = sqrt(wn_sq);

    double numerator = Ti - Kc * model->K * model->L;
    double denominator = 2.0 * sqrt(Kc * model->K * Ti * model->T);

    if (denominator <= 0.0) {
        *zeta = 0.0;
    } else {
        *zeta = numerator / denominator;
    }
}

/*===========================================================================
 * L5: Ms Estimation
 *===========================================================================*/

double lambda_estimate_Ms(const fopdt_model_t *model,
                           double Kc, double Ti)
{
    (void)Ti;  /* Ti is embedded in the Ms approximation via Kc and model */
    /* L5 Analysis: Approximate Ms for lambda-tuned PI.
     *
     * Ms = max_omega |1 / (1 + G(j*omega) * C(j*omega))|
     *
     * For lambda-tuned PI: Ms ~ 1 + 0.5 * L / lambda
     *
     * This approximation is derived from the fact that at
     * frequencies near the gain crossover, the phase lag of
     * the dead time reduces the phase margin, increasing |S|.
     *
     * More precisely, for lambda-tuned controllers:
     *   Ms ~ 1 + 0.5 * L / lambda  (for lambda >= L)
     *
     * Reference: Astrom et al. (1998) "Towards intelligent PID control",
     * Automatica, 28(1), pp. 1-9.
     */
    if (!model) return -1.0;
    if (model->L <= 0.0) return 1.0;  /* No dead time: ideal, Ms = 1 */

    /* Recover lambda from Kc and Ti assuming lambda tuning PI:
     * Kc = T/(K*(lambda+L)), Ti = T
     * => lambda = T/Kc/K - L
     */
    double lambda_est = model->T / (Kc * model->K) - model->L;
    if (lambda_est <= 0.0) lambda_est = model->L;  /* fallback */

    double Ms = 1.0 + 0.5 * model->L / lambda_est;
    return Ms;
}

/*===========================================================================
 * L5: Lambda from Target Ms (Bisection Search)
 *===========================================================================*/

double lambda_from_Ms_target(const fopdt_model_t *model,
                              double target_Ms,
                              double *Kc, double *Ti)
{
    /* L5 Algorithm: Find lambda that achieves target Ms.
     *
     * Bisection search on lambda in [0.5*L, 10*L]:
     *
     * The function Ms(lambda) is monotonically decreasing:
     * smaller lambda -> larger Ms (more aggressive)
     * larger lambda -> smaller Ms (more robust)
     *
     * We can therefore use bisection to find lambda such that
     * Ms(lambda) = target_Ms.
     *
     * Tolerance: 1e-6 relative change in lambda, or max 50 iterations.
     */
    if (!model || !Kc || !Ti) return -1.0;
    if (model->K <= 0.0 || model->T <= 0.0 || model->L < 0.0) return -1.0;
    if (target_Ms <= 1.0) return -1.0;  /* Ms must be > 1 */

    double lo = 0.5 * model->L;
    double hi = 10.0 * model->L;
    if (hi < 1.0) hi = 10.0;  /* Ensure range for small L */

    /* Check if target is achievable */
    double Kc_lo = 0.0, Ti_lo = 0.0;
    lambda_tuning_pi(model, lo, &Kc_lo, &Ti_lo);
    double Ms_lo = lambda_estimate_Ms(model, Kc_lo, Ti_lo);

    double Kc_hi = 0.0, Ti_hi = 0.0;
    lambda_tuning_pi(model, hi, &Kc_hi, &Ti_hi);
    double Ms_hi = lambda_estimate_Ms(model, Kc_hi, Ti_hi);

    if (target_Ms > Ms_lo) {
        /* Target is too aggressive - return lo as closest achievable */
        *Kc = Kc_lo;
        *Ti = Ti_lo;
        return lo;
    }
    if (target_Ms < Ms_hi) {
        /* Target is more robust than needed - return hi */
        *Kc = Kc_hi;
        *Ti = Ti_hi;
        return hi;
    }

    /* Bisection search */
    for (int iter = 0; iter < 50; iter++) {
        double mid = (lo + hi) / 2.0;
        double Kc_mid = 0.0, Ti_mid = 0.0;
        lambda_tuning_pi(model, mid, &Kc_mid, &Ti_mid);
        double Ms_mid = lambda_estimate_Ms(model, Kc_mid, Ti_mid);

        if (fabs(hi - lo) < 1e-6 * fmax(hi, 1.0)) {
            *Kc = Kc_mid;
            *Ti = Ti_mid;
            return mid;
        }

        if (Ms_mid > target_Ms) {
            lo = mid;  /* Need larger lambda for smaller Ms */
        } else {
            hi = mid;
        }
    }

    /* Return midpoint after max iterations */
    double final = (lo + hi) / 2.0;
    lambda_tuning_pi(model, final, Kc, Ti);
    return final;
}

/*===========================================================================
 * L5: Reporting
 *===========================================================================*/

void lambda_print_tuning_report(const lambda_tuning_result_t *result)
{
    if (!result) {
        printf("Error: NULL tuning result.\n");
        return;
    }

    printf("\n");
    printf("============================================================\n");
    printf("         LAMBDA TUNING REPORT (Dahlin, 1968)\n");
    printf("============================================================\n\n");

    printf("PID Parameters:\n");
    printf("  ISA Form:        Kc = %7.4f, Ti = %8.2f s, Td = %7.3f s\n",
           result->pid.Kc_isa, result->pid.Ti_isa, result->pid.Td_isa);
    printf("  Parallel Form:   Kp = %7.4f, Ki = %8.5f 1/s, Kd = %7.3f s\n",
           result->pid.Kp, result->pid.Ki, result->pid.Kd);
    printf("  Series Form:     Kc = %7.4f, Ti = %8.2f s, Td = %7.3f s\n",
           result->pid.Kc_series, result->pid.Ti_series, result->pid.Td_series);

    printf("\nRobustness Metrics:\n");
    printf("  lambda/L =        %7.2f\n", result->lambda_over_L);
    printf("  Gain Margin:      %7.2f (factor)\n", result->gain_margin);
    printf("  Phase Margin:     %7.1f degrees\n", result->phase_margin);
    printf("  Max Sensitivity:  %7.3f (Ms < 1.7 is robust)\n", result->Ms);
    printf("  Max Compl. Sens.: %7.3f\n", result->Mt);
    printf("  Closed-Loop T:    %7.2f s\n", result->closed_loop_T);

    printf("\nAssessment: %s\n", result->recommendation);
    printf("============================================================\n");
}
