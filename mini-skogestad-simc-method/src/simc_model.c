/**
 * @file simc_model.c
 * @brief Process model analysis, step response, and identification
 *
 * Implements FOPDT/SOPDT/integrating process model analysis,
 * step response simulation, and model identification from data.
 *
 * Knowledge: L1 Definitions, L2 Core Concepts, L3 Engineering Structures
 * Reference: Seborg, Edgar, Mellichamp (2016), Ch. 6-7
 */

#include "simc_model.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

/* =========================================================================
 * L2: FOPDT Model Properties
 * ========================================================================= */

double simc_fopdt_gain_per_tau(const simc_fopdt_t *model)
{
    if (model == NULL || model->tau <= 0.0) return 0.0;
    return model->k / model->tau;
}

double simc_fopdt_time_constant(const simc_fopdt_t *model)
{
    if (model == NULL) return 0.0;
    return model->tau;
}

/* =========================================================================
 * L3: Step Response Identification - Area Method
 *
 * The area method (Astrom & Hagglund, 1995) uses the normalized step
 * response to estimate FOPDT parameters.
 *
 * For normalized step response y_norm(t) = y(t) / (k * u_step):
 *   tau + theta = integral_0^inf (1 - y_norm(t)) dt  = A0
 *
 * And theta can be found from the intercept of the maximum-slope tangent.
 *
 * Algorithm:
 *   1. Compute steady-state gain k = delta_y / delta_u
 *   2. Normalize: y_norm[i] = (y[i] - y[0]) / (y[inf] - y[0])
 *   3. Compute area A0 using trapezoidal integration
 *   4. Find maximum-slope tangent via numerical differentiation
 *   5. theta = intercept of tangent on time axis
 *   6. tau = A0 - theta
 *
 * The maximum slope point is where dy/dt is largest (inflection point
 * for FOPDT response).
 *
 * Complexity: O(n)
 * Reference: Astrom & Hagglund (1995), sec 2.7.2, Fig. 2.17
 * ========================================================================= */

double simc_identify_delay_from_step(const double *t, const double *y,
                                     int n, double u_step)
{
    if (t == NULL || y == NULL || n < 10 || u_step == 0.0) {
        return -1.0;
    }

    /* Compute gain */
    double y0 = y[0];
    double y_inf = y[n - 1];
    double dy = y_inf - y0;
    double k = dy / u_step;
    if (fabs(k) < 1e-12) return -1.0;

    /* Normalize */
    double *y_norm = (double *)malloc((size_t)n * sizeof(double));
    if (y_norm == NULL) return -1.0;
    int i;
    for (i = 0; i < n; i++) {
        y_norm[i] = (y[i] - y0) / dy;
    }

    /* Compute area A0 = integral (1 - y_norm) dt via trapezoidal rule */
    double A0 = 0.0;
    for (i = 1; i < n; i++) {
        double f_i = 1.0 - y_norm[i];
        double f_im1 = 1.0 - y_norm[i - 1];
        double dt_i = t[i] - t[i - 1];
        A0 += 0.5 * (f_i + f_im1) * dt_i;
    }

    /* Find maximum slope point and its intercept */
    double max_slope = 0.0;
    int max_idx = 0;
    for (i = 1; i < n; i++) {
        double dt_i = t[i] - t[i - 1];
        if (dt_i <= 0.0) continue;
        double slope = (y_norm[i] - y_norm[i - 1]) / dt_i;
        if (slope > max_slope) {
            max_slope = slope;
            max_idx = i;
        }
    }

    /* Tangent line at max slope: y - y[max_idx] = max_slope * (t - t[max_idx])
     * Intercept with time axis (y = 0):
     *   t_intercept = t[max_idx] - y_norm[max_idx] / max_slope
     * This is the apparent dead time theta. */
    double theta;
    if (max_slope > 0.0) {
        theta = t[max_idx] - y_norm[max_idx] / max_slope;
        if (theta < 0.0) theta = 0.0;
    } else {
        theta = 0.0;
    }

    /* tau = A0 - theta (the area between curve and unity) */
    double tau = A0 - theta;
    if (tau < 0.0) {
        /* Degenerate case: use total area */
        tau = A0;
        theta = 0.0;
    }

    free(y_norm);
    return theta;
}

/* =========================================================================
 * L3: Process Gain Identification from Step Response
 * ========================================================================= */

double simc_identify_gain_from_step(const double *y, int n, double u_step)
{
    if (y == NULL || n < 5 || u_step == 0.0) {
        return 0.0;
    }

    /* Average the last 20% of data points for robust steady-state estimate */
    int n_avg = n / 5;
    if (n_avg < 3) n_avg = 3;
    if (n_avg > n) n_avg = n;

    double sum = 0.0;
    int i;
    for (i = n - n_avg; i < n; i++) {
        sum += y[i];
    }
    double y_avg = sum / (double)n_avg;

    double y0 = y[0];
    return (y_avg - y0) / u_step;
}

/* =========================================================================
 * L3: Full FOPDT Identification using Area Method
 * ========================================================================= */

int simc_identify_fopdt(const double *t, const double *y, int n,
                        double u_step, simc_fopdt_t *model)
{
    if (t == NULL || y == NULL || model == NULL || n < 10) {
        return -1;
    }

    if (u_step == 0.0) {
        fprintf(stderr, "simc_identify_fopdt: zero step magnitude\n");
        return -1;
    }

    /* Step 1: Compute gain */
    double k = simc_identify_gain_from_step(y, n, u_step);
    if (fabs(k) < 1e-12) {
        fprintf(stderr, "simc_identify_fopdt: negligible gain detected\n");
        return -1;
    }

    /* Step 2: Normalize the response */
    double y0 = y[0];
    double dy = k * u_step;
    double *y_norm = (double *)malloc((size_t)n * sizeof(double));
    if (y_norm == NULL) return -1;

    int i;
    for (i = 0; i < n; i++) {
        y_norm[i] = (y[i] - y0) / dy;
    }

    /* Step 3: Compute area A0 = integral (1 - y_norm) dt */
    double A0 = 0.0;
    for (i = 1; i < n; i++) {
        double f_i = 1.0 - y_norm[i];
        double f_im1 = 1.0 - y_norm[i - 1];
        double dt_i = t[i] - t[i - 1];
        if (dt_i > 0.0) {
            A0 += 0.5 * (f_i + f_im1) * dt_i;
        }
    }

    /* Step 4: Maximum-slope tangent method for theta */
    double max_slope = 0.0;
    int max_idx = 0;
    for (i = 1; i < n; i++) {
        double dt_i = t[i] - t[i - 1];
        if (dt_i <= 0.0) continue;
        double slope = (y_norm[i] - y_norm[i - 1]) / dt_i;
        if (slope > max_slope) {
            max_slope = slope;
            max_idx = i;
        }
    }

    double theta, tau;
    if (max_slope > 1e-12) {
        theta = t[max_idx] - y_norm[max_idx] / max_slope;
        if (theta < 0.0) theta = 0.0;
        tau = A0 - theta;
        if (tau < 0.0) {
            tau = A0 * 0.5; /* Heuristic fallback */
            theta = A0 * 0.5;
        }
    } else {
        /* Pure gain (no dynamics): tau ~ 0, theta ~ 0 */
        tau = A0;
        theta = 0.0;
    }

    model->k     = k;
    model->tau   = tau;
    model->theta = theta;

    free(y_norm);

    if (simc_fopdt_validate(model) != 0) {
        fprintf(stderr, "simc_identify_fopdt: identified model failed validation\n");
        return -1;
    }

    return 0;
}

/* =========================================================================
 * L3: Two-Point FOPDT Identification Method
 *
 * Based on the times to reach 28.3% and 63.2% of steady state.
 * For an ideal FOPDT (no measurement noise):
 *   y(t1) = 0.283*y_inf  =>  t1 = theta + tau/3
 *   y(t2) = 0.632*y_inf  =>  t2 = theta + tau
 *
 * Solving:
 *   tau  = 1.5 * (t2 - t1)
 *   theta = t2 - tau
 *
 * Advantage: Simple, requires only two time points.
 * Disadvantage: Sensitive to measurement noise at the specific percentages.
 *
 * Reference: Marlin (2000), "Process Control", Ch. 7
 * ========================================================================= */

int simc_identify_fopdt_two_point(const double *t, const double *y, int n,
                                   double u_step, simc_fopdt_t *model)
{
    if (t == NULL || y == NULL || model == NULL || n < 5) {
        return -1;
    }

    /* Compute gain */
    double k = simc_identify_gain_from_step(y, n, u_step);
    if (fabs(k) < 1e-12) return -1;

    double y0 = y[0];
    double y_inf = y[n - 1];
    double dy = y_inf - y0;

    /* Find time at 28.3% and 63.2% by linear interpolation */
    double y283 = y0 + 0.283 * dy;
    double y632 = y0 + 0.632 * dy;

    double t283 = -1.0, t632 = -1.0;
    int i;
    for (i = 1; i < n; i++) {
        if (t283 < 0.0 && y[i - 1] <= y283 && y[i] >= y283) {
            /* Linear interpolation */
            double frac = (y283 - y[i - 1]) / (y[i] - y[i - 1]);
            t283 = t[i - 1] + frac * (t[i] - t[i - 1]);
        }
        if (t632 < 0.0 && y[i - 1] <= y632 && y[i] >= y632) {
            double frac = (y632 - y[i - 1]) / (y[i] - y[i - 1]);
            t632 = t[i - 1] + frac * (t[i] - t[i - 1]);
        }
        if (t283 >= 0.0 && t632 >= 0.0) break;
    }

    if (t283 < 0.0 || t632 < 0.0) {
        fprintf(stderr, "simc_identify_fopdt_two_point: cannot find "
                "28.3%% and 63.2%% time points\n");
        return -1;
    }

    double tau = 1.5 * (t632 - t283);
    double theta = t632 - tau;
    if (theta < 0.0) theta = 0.0;
    if (tau < 0.0) tau = 0.001; /* Minimum time constant */

    model->k     = k;
    model->tau   = tau;
    model->theta = theta;

    return simc_fopdt_validate(model);
}

/* =========================================================================
 * L2: FOPDT to SOPDT Estimate
 * ========================================================================= */

void simc_fopdt_to_sopdt_estimate(const simc_fopdt_t *fopdt,
                                   simc_sopdt_t *sopdt)
{
    if (fopdt == NULL || sopdt == NULL) return;

    sopdt->k     = fopdt->k;
    sopdt->tau1  = fopdt->tau * 0.7;  /* Primary lag ~70% of FOPDT tau */
    sopdt->tau2  = fopdt->tau * 0.3;  /* Secondary lag ~30% */
    sopdt->theta = fopdt->theta;
}

/* =========================================================================
 * L3: FOPDT Step Response - Analytical Solution
 *
 * The FOPDT transfer function: Y(s)/U(s) = k * e^(-theta*s) / (tau*s + 1)
 *
 * For a step input of magnitude u_step applied at t=0:
 *   u(t) = u_initial + u_step * H(t)  [H(t) = Heaviside step]
 *
 * Time-domain solution (inverse Laplace transform):
 *   y(t) = u_initial * k + u_step * k * [1 - exp(-(t-theta)/tau)] * H(t-theta)
 *
 * Or more explicitly:
 *   For t < theta:  y(t) = k * u_initial
 *   For t >= theta: y(t) = k * (u_initial + u_step * (1 - exp(-(t-theta)/tau)))
 *
 * The time shift property of Laplace: L{f(t-theta)} = e^(-theta*s) * F(s)
 *
 * Reference: Seborg et al. (2016), eq. 6-23
 * ========================================================================= */

double simc_fopdt_step_response(const simc_fopdt_t *model, double t,
                                 double u_initial, double u_step)
{
    if (model == NULL) return 0.0;

    double y_initial = model->k * u_initial;
    double y_final = model->k * (u_initial + u_step);

    if (t < model->theta) {
        /* Before dead time has elapsed */
        return y_initial;
    }

    /* After dead time: first-order rise toward final value */
    double elapsed = t - model->theta;
    double fraction = 1.0 - exp(-elapsed / model->tau);
    return y_initial + (y_final - y_initial) * fraction;
}

/* =========================================================================
 * L3: FOPDT Step Response Vector
 * ========================================================================= */

void simc_fopdt_step_vector(const simc_fopdt_t *model, const double *t,
                             double *y, int n, double u_initial, double u_step)
{
    if (model == NULL || t == NULL || y == NULL) return;

    int i;
    for (i = 0; i < n; i++) {
        y[i] = simc_fopdt_step_response(model, t[i], u_initial, u_step);
    }
}

/* =========================================================================
 * L3: SOPDT Step Response
 *
 * For G(s) = k * e^(-theta*s) / ((tau1*s+1)*(tau2*s+1))
 *
 * Case 1: tau1 != tau2 (distinct real poles)
 *   y(t) = k * u_step * [1 - (tau1*exp(-t/tau1) - tau2*exp(-t/tau2))
 *                         / (tau1 - tau2)]  for t >= theta
 *
 * Case 2: tau1 == tau2 (repeated pole)
 *   y(t) = k * u_step * [1 - (1 + t/tau) * exp(-t/tau)]  for t >= theta
 *   where tau = tau1 = tau2
 *
 * Derivation: Partial fraction expansion of 1/((tau1*s+1)(tau2*s+1))
 * Followed by inverse Laplace transform with time shift for delay.
 *
 * Reference: Seborg et al. (2016), eq. 6-35
 * ========================================================================= */

double simc_sopdt_step_response(const simc_sopdt_t *model, double t,
                                 double u_initial, double u_step)
{
    if (model == NULL) return 0.0;

    if (t < model->theta) {
        return model->k * u_initial;
    }

    double elapsed = t - model->theta;
    double y_initial = model->k * u_initial;
    double y_ss = model->k * u_step;

    double tau_diff = model->tau1 - model->tau2;
    double fraction;

    if (fabs(tau_diff) < 1e-9) {
        /* Repeated poles */
        double tau = model->tau1;
        fraction = 1.0 - (1.0 + elapsed / tau) * exp(-elapsed / tau);
    } else {
        /* Distinct poles */
        double term1 = model->tau1 * exp(-elapsed / model->tau1);
        double term2 = model->tau2 * exp(-elapsed / model->tau2);
        fraction = 1.0 - (term1 - term2) / tau_diff;
    }

    return y_initial + y_ss * fraction;
}

/* =========================================================================
 * L3: Integrating Process Step Response
 *
 * For G(s) = k_prime * e^(-theta*s) / s:
 *
 * Laplace: Y(s) = k_prime * e^(-theta*s) / s^2 * u_step
 * Time domain:
 *   y(t) = k_prime * u_step * (t - theta)   for t >= theta
 *          0                                  for t < theta
 *
 * This is a pure ramp starting at theta with slope k_prime * u_step.
 * The output grows unbounded, characteristic of integrating processes.
 * A controller must provide feedback to stabilize.
 *
 * The response can also be written with initial condition:
 *   y(t) = y(0) + k_prime * u_step * max(0, t - theta)
 *
 * Where y(0) is the initial output at t=0.
 * ========================================================================= */

double simc_integ_step_response(const simc_integ_t *model, double t,
                                 double u_initial, double u_step)
{
    if (model == NULL) return 0.0;

    if (t < model->theta) {
        return model->k_prime * u_initial * t;
    }

    /* Contribution before delay */
    double y_before = model->k_prime * u_initial * model->theta;

    /* Contribution after delay */
    double elapsed = t - model->theta;
    double y_after = model->k_prime * (u_initial + u_step) * elapsed;

    return y_before + y_after;
}

/* =========================================================================
 * L3: Integrating-Plus-Lag Step Response
 *
 * For G(s) = k_prime * e^(-theta*s) / (s * (tau*s + 1)):
 *
 * Step response for t >= theta:
 *   y(t) = k_prime * u_step * [(t-theta) - tau * (1 - exp(-(t-theta)/tau))]
 *
 * Derivation: Y(s) = k_prime * e^(-theta*s) * u_step / (s^2 * (tau*s + 1))
 * Partial fraction: 1/(s^2*(tau*s+1)) = 1/s^2 - tau/s + tau^2/(tau*s+1)
 * Inverse Laplace: t - tau + tau*exp(-t/tau)
 * Shift by theta.
 *
 * For small t-theta: y(t) ~ 0 (linear startup region)
 * For large t-theta: y(t) ~ k_prime * u_step * (t-theta-tau) (ramp, offset by tau)
 * ========================================================================= */

double simc_integ_lag_step_response(const simc_integ_lag_t *model, double t,
                                     double u_initial, double u_step)
{
    if (model == NULL) return 0.0;
    (void)u_initial; /* Initial condition assumed zero for simplicity */

    if (t < model->theta) {
        return 0.0;
    }

    double elapsed = t - model->theta;
    double ramp = elapsed;
    double lag = model->tau * (1.0 - exp(-elapsed / model->tau));

    return model->k_prime * u_step * (ramp - lag);
}

/* =========================================================================
 * L3: FOPDT Frequency Response
 *
 * G(j*omega) = k * e^(-j*omega*theta) / (j*omega*tau + 1)
 *
 * Magnitude:
 *   |G(j*omega)| = k / sqrt((omega*tau)^2 + 1)
 *
 * Phase:
 *   arg(G) = -omega*theta - atan(omega*tau)
 *
 * Note: The delay e^(-j*omega*theta) contributes only phase lag
 * (-omega*theta radians) without affecting magnitude. This is the
 * fundamental reason why delays limit achievable bandwidth: they add
 * phase lag without adding roll-off.
 *
 * The bandwidth omega_B is approximately where |G| = 1 (0 dB):
 *   omega_B = sqrt(k^2 - 1) / tau   (assuming negligible delay)
 * ========================================================================= */

void simc_fopdt_freq_response(const simc_fopdt_t *model, double omega,
                               double *mag, double *phase)
{
    if (model == NULL || mag == NULL || phase == NULL) return;

    if (omega < 0.0) omega = 0.0;

    double denom = sqrt((omega * model->tau) * (omega * model->tau) + 1.0);

    *mag   = model->k / denom;
    *phase = -omega * model->theta - atan(omega * model->tau);
}

/* =========================================================================
 * L3: FOPDT Ultimate Gain and Period
 *
 * The ultimate point is where the Nyquist plot crosses the negative
 * real axis. At this point:
 *   |G(j*omega_u)| * Ku = 1   [magnitude condition]
 *   arg(G(j*omega_u)) = -pi   [phase condition]
 *
 * Phase condition for FOPDT:
 *   -omega_u * theta - atan(omega_u * tau) = -pi
 *
 * This is a transcendental equation. We solve it using Newton-Raphson
 * iteration. Once omega_u is found:
 *   Ku = 1 / |G(j*omega_u)|
 *   Pu = 2 * pi / omega_u
 *
 * Initial guess: omega_u0 = pi / (2 * theta) (for delay-dominant)
 *              or omega_u0 = pi / tau (for lag-dominant)
 *
 * Newton step: f(omega) = omega*theta + atan(omega*tau) - pi = 0
 *              f'(omega) = theta + tau/(1 + (omega*tau)^2)
 *              omega_new = omega - f/f'
 *
 * Reference: Astrom & Hagglund (1995), sec 2.6.2
 * ========================================================================= */

int simc_fopdt_ultimate_gain(const simc_fopdt_t *model,
                              double *ku, double *pu)
{
    if (model == NULL || ku == NULL || pu == NULL) {
        return -1;
    }
    if (model->tau <= 0.0) {
        return -1;
    }

    double theta = model->theta;
    double tau = model->tau;

    /* Initial guess: high enough to reach -pi phase */
    double omega = M_PI / (2.0 * theta + tau);
    if (omega < 0.001) omega = 0.001;

    /* Newton-Raphson: solve omega*theta + atan(omega*tau) = pi */
    int iter;
    for (iter = 0; iter < 100; iter++) {
        double f = omega * theta + atan(omega * tau) - M_PI;
        double f_prime = theta + tau / (1.0 + (omega * tau) * (omega * tau));

        if (fabs(f) < 1e-10) break;

        double omega_new = omega - f / f_prime;
        if (omega_new <= 0.0) {
            omega_new = omega * 0.5;
        }
        if (fabs(omega_new - omega) < 1e-12) break;

        omega = omega_new;
    }

    if (iter == 100) {
        fprintf(stderr, "simc_fopdt_ultimate_gain: Newton-Raphson did not "
                "converge after 100 iterations\n");
        return -1;
    }

    /* Compute Ku from magnitude condition */
    double denom = sqrt((omega * tau) * (omega * tau) + 1.0);
    *ku = denom / model->k;  /* = 1 / |G(j*omega_u)| */
    *pu = 2.0 * M_PI / omega;

    return 0;
}

/* =========================================================================
 * L3: Tangent Method for Apparent Dead Time and Time Constant
 *
 * The tangent method draws the maximum-slope tangent to the step
 * response curve. The intercept of this tangent with the time axis
 * gives the apparent dead time theta. The time from the intercept
 * to 63.2% of steady state gives the time constant tau.
 *
 * This is the "classical" graphical method for FOPDT identification,
 * also known as the "process reaction curve" method (Ziegler-Nichols).
 *
 * Algorithm:
 *   1. Find point of maximum slope via numerical differentiation
 *   2. Compute tangent line at this point
 *   3. theta = time-axis intercept of tangent
 *   4. From theta along time axis to 63.2% point: tau = t_632 - theta
 *
 * Complexity: O(n)
 * ========================================================================= */

void simc_tangent_method(const double *t, const double *y, int n,
                          double *tau, double *theta)
{
    if (t == NULL || y == NULL || tau == NULL || theta == NULL || n < 5) {
        if (tau) *tau = 0.0;
        if (theta) *theta = 0.0;
        return;
    }

    double max_slope = 0.0;
    int max_idx = 0;
    int i;

    /* Find maximum slope */
    for (i = 1; i < n; i++) {
        double dt_i = t[i] - t[i - 1];
        if (dt_i <= 0.0) continue;
        double slope = (y[i] - y[i - 1]) / dt_i;
        if (slope > max_slope) {
            max_slope = slope;
            max_idx = i;
        }
    }

    if (max_slope <= 0.0) {
        *tau = t[n - 1] - t[0];
        *theta = 0.0;
        return;
    }

    /* Tangent intercept: t_intercept = t[max_idx] - y[max_idx] / max_slope */
    double t_intercept = t[max_idx] - (y[max_idx] - y[0]) / max_slope;
    if (t_intercept < t[0]) t_intercept = t[0];

    /* Time constant: time from intercept to 63.2% rise */
    double y_inf = y[n - 1];
    double y0 = y[0];
    double dy = y_inf - y0;
    double y632 = y0 + 0.632 * dy;

    /* Find t_632 by interpolation */
    double t632 = t[n - 1]; /* default */
    for (i = 1; i < n; i++) {
        if (y[i - 1] <= y632 && y[i] >= y632) {
            double frac = (y632 - y[i - 1]) / (y[i] - y[i - 1]);
            t632 = t[i - 1] + frac * (t[i] - t[i - 1]);
            break;
        }
    }

    *theta = t_intercept - t[0];
    if (*theta < 0.0) *theta = 0.0;
    *tau = t632 - t_intercept;
    if (*tau < 0.0) *tau = 0.001;
}

/* =========================================================================
 * L3: Inverse Response Detection
 *
 * An inverse response occurs when the process initially moves in the
 * opposite direction to its final steady-state change. This is caused
 * by RHP zeros (non-minimum phase behavior).
 *
 * Detection algorithm:
 *   Scan the first few data points. If the initial response direction
 *   is opposite to the final steady-state direction, flag as inverse.
 *
 * Formal criterion:
 *   sign(y[1] - y[0]) != sign(y_inf - y[0])
 *   AND |y[1] - y[0]| > noise_threshold
 *
 * Common causes:
 *   - Drum boiler level (shrink-swell effect)
 *   - Distillation column with competing effects
 *   - Two parallel paths with different speeds
 * ========================================================================= */

int simc_has_inverse_response(const double *y, int n, double y_inf)
{
    if (y == NULL || n < 3) return 0;

    double y0 = y[0];
    double dy_final = y_inf - y0;

    if (fabs(dy_final) < 1e-12) return 0;

    /* Check first few points for initial opposite-direction movement */
    double dy_initial = y[1] - y0;

    /* If initial movement is opposite to final direction, inverse response */
    if (dy_initial * dy_final < 0.0) {
        /* Require the initial movement to be non-negligible */
        if (fabs(dy_initial) > 0.01 * fabs(dy_final)) {
            return 1;
        }
    }

    /* Also check: did the response cross zero (or initial value)? */
    int i;
    for (i = 2; i < n && i < 10; i++) {
        double dy_i = y[i] - y0;
        if (dy_i * dy_final < 0.0 && fabs(dy_i) > 0.01 * fabs(dy_final)) {
            return 1;
        }
    }

    return 0;
}
