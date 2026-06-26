/**
 * @file lambda_discrete.c
 * @brief Discrete-Time Lambda Tuning and PID Implementation
 *
 * Implements discrete-time PID controllers with position and
 * incremental (velocity) forms. Provides Dahlin's discrete
 * lambda tuning design and Tustin discretization.
 *
 * Knowledge Levels: L3 Engineering Structures, L5 Algorithms
 */

#include "lambda_discrete.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*===========================================================================
 * L3/L5: Discrete PID Initialization
 *===========================================================================*/

int lambda_discrete_pid_init(discrete_pid_t *dp,
                              double Kc, double Ti, double Td,
                              double Ts, discrete_pid_form_t form)
{
    /* L3/L5: Initialize discrete PID with pre-computed coefficients.
     *
     * Pre-computing coefficients (a0, a1, a2, b1) reduces the
     * per-sample computation from several operations to a few
     * multiply-accumulates.
     *
     * Position form coefficients:
     *   a0 = Kc
     *   a1 = Kc * Ts / Ti
     *   a2 = Kc * Td / Ts
     *   b1 = Tf / (Tf + Ts)   [derivative filter coefficient]
     *
     * Incremental form: delta_u = a0*e(k) + a1*e(k-1) + a2*e(k-2)
     *   a0 = Kc * (1 + Ts/Ti + Td/Ts)
     *   a1 = -Kc * (1 + 2*Td/Ts)
     *   a2 = Kc * Td / Ts
     */
    if (!dp) return -1;
    if (Kc < 0.0 || Ti <= 0.0 || Td < 0.0 || Ts <= 0.0) return -1;

    memset(dp, 0, sizeof(discrete_pid_t));

    dp->Kc = Kc;
    dp->Ti = Ti;
    dp->Td = Td;
    dp->Ts = Ts;

    /* Derivative filter */
    dp->N = 8.0;
    dp->Tf = (Td > 0.0) ? Td / dp->N : Ts * 0.1;

    /* Anti-windup tracking time constant */
    dp->Tt = sqrt(Ti * (Td > 0.0 ? Td : Ti * 0.1));

    /* Setpoint weights */
    dp->b = 1.0;
    dp->c = 0.0;

    dp->form = form;

    if (form == FORM_POSITION || form == FORM_DERIVATIVE_ON_MEASURE) {
        dp->a0 = Kc;
        dp->a1 = Kc * Ts / Ti;
        dp->a2 = Kc * Td / Ts;
        dp->b1 = dp->Tf / (dp->Tf + Ts);
    } else {
        /* Incremental form */
        dp->a0 = Kc * (1.0 + Ts / Ti + Td / Ts);
        dp->a1 = -Kc * (1.0 + 2.0 * Td / Ts);
        dp->a2 = Kc * Td / Ts;
        dp->b1 = dp->Tf / (dp->Tf + Ts);
    }

    /* Anti-windup coefficient */
    dp->aw_coeff = (dp->Tt > 0.0) ? Ts / dp->Tt : 0.0;

    /* Output limits (wide open by default) */
    dp->u_min = 0.0;
    dp->u_max = 100.0;
    dp->aw_enabled = 1;

    return 0;
}

void lambda_discrete_pid_config(discrete_pid_t *dp,
                                 double u_min, double u_max, double Tt)
{
    if (!dp) return;
    dp->u_min = u_min;
    dp->u_max = u_max;
    if (Tt > 0.0) {
        dp->Tt = Tt;
        dp->aw_coeff = dp->Ts / Tt;
    }
}

/*===========================================================================
 * L5: Position Form Discrete PID
 *===========================================================================*/

double lambda_discrete_pid_position(discrete_pid_t *dp, double sp, double pv)
{
    /* L5 Algorithm: Position form discrete PID.
     *
     * u(k) = P(k) + I(k) + D(k)
     *
     * P(k) = Kc * (b * SP - PV)           [2DOF proportional]
     * D(k) = b1*D(k-1) + (1-b1)*a2*(PV(k-1)-PV(k))  [filtered deriv on meas]
     * v(k) = P(k) + I(k) + D(k)
     * u(k) = clamp(v(k))
     *
     * Anti-windup (back-calculation):
     *   I(k+1) = I(k) + a1*e(k) + aw_coeff*(u(k) - v(k))
     */
    if (!dp) return 0.0;

    double e = sp - pv;

    /* Proportional with setpoint weight */
    double P = dp->a0 * (dp->b * sp - pv);

    /* Filtered derivative on measurement */
    double D = 0.0;
    if (dp->a2 > 0.0) {
        double dPV = dp->y_prev - pv;  /* Negative of PV change */
        double D_raw = dp->a2 * dPV;
        D = dp->b1 * dp->D_filt + (1.0 - dp->b1) * D_raw;
    }

    /* Unsaturated output */
    double v = P + dp->I + D;

    /* Saturation */
    double u = v;
    if (u > dp->u_max) {
        u = dp->u_max;
        dp->saturated_hi = 1;
    } else {
        dp->saturated_hi = 0;
    }
    if (u < dp->u_min) {
        u = dp->u_min;
        dp->saturated_lo = 1;
    } else {
        dp->saturated_lo = 0;
    }

    /* Anti-windup */
    if (dp->aw_enabled) {
        dp->I += dp->a1 * e + dp->aw_coeff * (u - v);
    } else {
        dp->I += dp->a1 * e;
    }

    /* Update state */
    dp->D_filt = D;
    dp->y_prev = pv;
    dp->e_prev = e;
    dp->u_prev = u;
    dp->u_sat_prev = u;

    return u;
}

/*===========================================================================
 * L5: Incremental (Velocity) Form Discrete PID
 *===========================================================================*/

double lambda_discrete_pid_incremental(discrete_pid_t *dp,
                                        double sp, double pv)
{
    /* L5 Algorithm: Incremental (velocity) form.
     *
     * delta_u(k) = Kc*(e(k)-e(k-1)) + Kc*Ts/Ti*e(k)
     *            + Kc*Td/Ts*(e(k)-2*e(k-1)+e(k-2))
     *
     * This can be written as:
     *   delta_u(k) = a0*e(k) + a1*e(k-1) + a2*e(k-2)
     *
     * where the coefficients are pre-computed in init().
     *
     * u(k) = u(k-1) + delta_u(k)
     * u(k) = clamp(u(k))
     *
     * Anti-windup: If saturated, back off u(k-1) so that
     * subsequent delta_u values can bring output back into range.
     * This is done by NOT updating u_prev when saturated.
     *
     * The incremental form is inherently bumpless: switching from
     * MANUAL to AUTO just means continuing from the manual output,
     * since only the change is computed.
     */
    if (!dp) return 0.0;

    double e = sp - pv;

    /* Compute delta_u using pre-computed coefficients */
    double delta_u = dp->a0 * e + dp->a1 * dp->e_prev + dp->a2 * dp->e_prev2;

    /* New output */
    double u = dp->u_prev + delta_u;

    /* Saturation with anti-windup */
    int was_saturated = 0;
    if (u > dp->u_max) {
        u = dp->u_max;
        was_saturated = 1;
        dp->saturated_hi = 1;
    } else {
        dp->saturated_hi = 0;
    }
    if (u < dp->u_min) {
        u = dp->u_min;
        was_saturated = 1;
        dp->saturated_lo = 1;
    } else {
        dp->saturated_lo = 0;
    }

    /* Update state (shift error history) */
    dp->e_prev2 = dp->e_prev;
    dp->e_prev = e;

    /* If saturated, do NOT update u_prev (inherent AW for incremental) */
    if (!was_saturated || !dp->aw_enabled) {
        dp->u_prev = u;
    } else {
        dp->saturated_count++;
        /* Keep u_prev at previous value so integration stops */
    }
    dp->u_sat_prev = u;
    dp->y_prev = pv;

    return u;
}

/*===========================================================================
 * L5: Dahlin's Discrete Lambda Tuning
 *===========================================================================*/

double lambda_discrete_cl_pole(double lambda, double Ts)
{
    /* L5: Desired discrete closed-loop pole.
     *
     * Continuous desired pole: s = -1/lambda
     * Discrete equivalent:   z = exp(s*Ts) = exp(-Ts/lambda)
     *
     * This is the dominant pole of the desired closed-loop
     * pulse transfer function in Dahlin's method.
     */
    if (lambda <= 0.0 || Ts <= 0.0) return -1.0;
    return exp(-Ts / lambda);
}

int lambda_dahlin_discrete_design(const fopdt_model_t *model,
                                   double lambda, double Ts,
                                   discrete_pid_t *dp)
{
    /* L5 Algorithm: Dahlin's (1968) discrete lambda tuning.
     *
     * For a FOPDT process with ZOH:
     *   G(z) = K*(1-p)*z^{-d-1} / (1 - p*z^{-1})
     *   where p = exp(-Ts/T), d = floor(L/Ts)
     *
     * Desired closed-loop:
     *   H(z) = (1-q)*z^{-d-1} / (1 - q*z^{-1})
     *   where q = exp(-Ts/lambda)
     *
     * Dahlin's controller:
     *   C(z) = (1/G(z)) * H(z) / (1 - H(z))
     *        = (1-p*z^{-1})*(1-q)*z^{-d-1} / [K*(1-p)*z^{-d-1}*(1 - q*z^{-1} - (1-q)*z^{-d-1})]
     *        = (1-p*z^{-1})*(1-q) / [K*(1-p)*(1 - q*z^{-1} - (1-q)*z^{-d-1})]
     *
     * For d=0 (negligible dead time relative to Ts):
     *   C(z) = (1-q)*(1-p*z^{-1}) / [K*(1-p)*(1 - z^{-1})]
     *        = a0 + a1*z^{-1} + ...  [PI structure]
     *
     * For d>=1:
     *   Dahlin's controller contains ringing poles (oscillatory
     *   control action). The "ringing pole" at z = -1 can be
     *   removed by a modified Dahlin design.
     *
     * This implementation handles the general case with a
     * PID approximation:
     *   Kc = (1-q) / (K*(1-p))
     *   Ti = T  (from continuous lambda)
     *   Td = L/2 (from half-rule)
     */
    if (!model || !dp || Ts <= 0.0 || lambda <= 0.0) return -1;

    double p = exp(-Ts / model->T);
    double q = exp(-Ts / lambda);

    /* Guard against numerical issues */
    if (fabs(1.0 - p) < 1e-12 || fabs(1.0 - q) < 1e-12) return -1;

    /* Discrete lambda-tuned PID */
    double Kc = (1.0 - q) / (model->K * (1.0 - p));
    double Ti = model->T;
    double Td = model->L / 2.0;

    /* Initialize discrete PID */
    return lambda_discrete_pid_init(dp, Kc, Ti, Td, Ts,
                                     FORM_DERIVATIVE_ON_MEASURE);
}

/*===========================================================================
 * L3: Sampling Time Selection
 *===========================================================================*/

double lambda_recommend_sampling(const fopdt_model_t *model,
                                  double lambda)
{
    /* L3 Engineering Rule: Sampling period selection.
     *
     * Multiple criteria must be satisfied simultaneously:
     *
     * 1. Nyquist for derivative: Ts <= Td / 10
     * 2. Dead time capture:      Ts <= L / 3
     * 3. Closed-loop resolution: Ts <= lambda / 10
     * 4. Process dynamics:       Ts <= T / 20
     *
     * The most restrictive criterion determines Ts.
     *
     * Additionally, Ts must be compatible with the DCS/PLC
     * scan time capabilities:
     * - Fast DCS (DeltaV):    Ts_min = 0.1 s
     * - Standard DCS (Honeywell): Ts_min = 0.5 s
     * - PLC (Siemens S7):     Ts_min = 0.01 s (cyclic interrupt)
     * - Slow SCADA/RTU:       Ts_min = 1.0 s
     */
    if (!model) return -1.0;

    double ts1 = (model->T > 0.0) ? model->T / 20.0 : 1.0;
    double ts2 = (model->L > 0.0) ? model->L / 3.0 : 1.0;
    double ts3 = (lambda > 0.0) ? lambda / 10.0 : 1.0;

    /* Find the smallest (most restrictive) */
    double ts = ts1;
    if (ts2 < ts) ts = ts2;
    if (ts3 < ts) ts = ts3;

    /* Apply practical limits */
    if (ts < 0.01) ts = 0.01;   /* Fastest practical scan time */
    if (ts > 10.0) ts = 10.0;   /* Slowest practical for PID */

    return ts;
}

/*===========================================================================
 * L5: Tustin Discretization
 *===========================================================================*/

void lambda_tustin_discretize(double Kc, double Ti, double Td, double Ts,
                               double *a0, double *a1, double *a2)
{
    /* L5: Tustin (bilinear) discretization of PID.
     *
     * Tustin transform: s = (2/Ts) * (z-1)/(z+1)
     *
     * Applied to C(s) = Kc*(1 + 1/(Ti*s) + Td*s):
     *
     * P(s) = Kc
     * I(s) = Kc/(Ti*s) -> I(z) = Kc*Ts/(2*Ti) * (z+1)/(z-1)
     * D(s) = Kc*Td*s  -> D(z) = 2*Kc*Td/Ts * (z-1)/(z+1)
     *
     * Combined: C(z) = Kc + Kc*Ts/(2*Ti)*(z+1)/(z-1) + 2*Kc*Td/Ts*(z-1)/(z+1)
     *
     * Putting over common denominator (z-1)(z+1):
     *   C(z) = [a0*z^2 + a1*z + a2] / (z^2 - 1)
     *
     * Time-domain difference equation:
     *   delta_u(k) = a0*e(k) + a1*e(k-1) + a2*e(k-2)
     *   u(k) = u(k-1) + delta_u(k)
     *
     * With:
     *   a0 = Kc * (1 + Ts/(2*Ti) + 2*Td/Ts)
     *   a1 = Kc * (Ts/Ti - 4*Td/Ts)
     *   a2 = Kc * (-1 + Ts/(2*Ti) + 2*Td/Ts)
     *
     * Note: This form is incrementally computed from the
     * previous output u(k-1), providing inherent bumpless transfer.
     *
     * Guard conditions: Ti>0, Ts>0. If Ti == 0, skip I term.
     * If Td == 0, skip D term.
     */
    if (!a0 || !a1 || !a2) return;

    double half_Ts_over_Ti = (Ti > 0.0) ? Ts / (2.0 * Ti) : 0.0;
    double two_Td_over_Ts = (Ts > 0.0) ? 2.0 * Td / Ts : 0.0;

    *a0 = Kc * (1.0 + half_Ts_over_Ti + two_Td_over_Ts);
    *a1 = Kc * (Ts / Ti - 4.0 * Td / Ts);
    *a2 = Kc * (-1.0 + half_Ts_over_Ti + two_Td_over_Ts);
}

/*===========================================================================
 * L6: Discrete Closed-Loop Simulation
 *===========================================================================*/

int lambda_simulate_discrete_closed_loop(const sim_config_t *config,
                                          discrete_pid_t *dp,
                                          sim_result_t *result)
{
    /* L6: Simulate discrete-time PID with FOPDT process.
     *
     * The discrete controller runs at fixed sampling period Ts.
     * The process is simulated with Euler integration at a
     * finer time step (sim_dt) to accurately capture continuous
     * dynamics. Zero-order hold (ZOH) is applied: the controller
     * output is held constant between samples.
     */
    if (!config || !dp || !result) return -1;

    int n = result->n_steps;
    double sim_dt = config->sim_dt;
    double Ts = dp->Ts;
    double y = config->process.y0;
    double u = config->process.u0;
    double sp = config->setpoint;

    /* Dead time buffer */
    int L_steps = (int)ceil(config->process.L / sim_dt);
    if (L_steps < 0) L_steps = 0;
    if (L_steps > n) L_steps = n;
    double *u_history = (double *)calloc((size_t)(L_steps + 1), sizeof(double));
    if (!u_history) return -1;
    for (int i = 0; i <= L_steps; i++) u_history[i] = config->process.u0;
    int hist_idx = 0;

    result->IAE = 0.0; result->ISE = 0.0;
    result->ITAE = 0.0; result->TV = 0.0;

    int sample_counter = 0;
    double u_held = config->process.u0;

    for (int k = 0; k < n; k++) {
        double t = (double)k * sim_dt;

        /* Zero-order hold: update control only at sampling instants */
        sample_counter++;
        if (sample_counter >= (int)(Ts / sim_dt) || k == 0) {
            sample_counter = 0;
            /* Execute discrete PID */
            if (dp->form == FORM_INCREMENTAL) {
                u = lambda_discrete_pid_incremental(dp, sp, y);
            } else {
                u = lambda_discrete_pid_position(dp, sp, y);
            }
            /* Apply limits */
            if (u > config->u_max) u = config->u_max;
            if (u < config->u_min) u = config->u_min;
            u_held = u;
        }

        /* Store current input */
        u_history[hist_idx] = u_held;
        hist_idx = (hist_idx + 1) % (L_steps + 1);

        /* Delayed input */
        int delayed_idx = (hist_idx - L_steps + L_steps + 1) % (L_steps + 1);
        double u_delayed = u_history[delayed_idx];

        /* Process dynamics */
        double dy = (config->process.K * u_delayed - y) / config->process.T;
        y += dy * sim_dt;

        /* Performance indices */
        double e = sp - y;
        double abs_e = fabs(e);
        result->IAE += abs_e * sim_dt;
        result->ISE += e * e * sim_dt;
        result->ITAE += t * abs_e * sim_dt;

        /* Store */
        result->t[k] = t;
        result->y[k] = y;
        result->u[k] = u_held;
        result->r[k] = sp;
        result->e[k] = e;
    }

    free(u_history);
    return 0;
}
