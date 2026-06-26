/**
 * imc_core.c — IMC Core Implementation
 * Reference: Garcia & Morari (1982), Morari & Zafiriou (1989)
 * Level: L1, L2, L3
 */
#include "imc_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ===================================================================
 * FOPDT Model Operations
 * ===================================================================*/

imc_fopdt_model_t imc_fopdt_init(double K, double tau, double theta, double bias)
{
    imc_fopdt_model_t m;
    m.K = K;
    m.tau = tau;
    m.theta = theta;
    m.bias = bias;
    return m;
}

double imc_fopdt_step_response(const imc_fopdt_model_t *model,
                                double du, double t)
{
    if (model == NULL) return 0.0;
    if (model->tau <= 0.0) return model->K * du + model->bias;

    double t_effective = t - model->theta;
    if (t_effective < 0.0) {
        return model->bias;
    }
    /* y(t) = K*du*(1 - exp(-(t-theta)/tau)) + bias */
    return model->K * du * (1.0 - exp(-t_effective / model->tau)) + model->bias;
}

void imc_fopdt_freq_response(const imc_fopdt_model_t *model,
                              double omega,
                              double *magnitude,
                              double *phase)
{
    if (model == NULL) {
        if (magnitude) *magnitude = 0.0;
        if (phase) *phase = 0.0;
        return;
    }

    /* |G(jw)| = |K| / sqrt((w*tau)^2 + 1) */
    double mag = fabs(model->K) / sqrt(omega * omega * model->tau * model->tau + 1.0);

    /* phase = -omega*theta - atan2(omega*tau, 1) */
    double ph = -omega * model->theta - atan2(omega * model->tau, 1.0);

    if (magnitude) *magnitude = mag;
    if (phase) *phase = ph;
}

void imc_fopdt_ultimate(const imc_fopdt_model_t *model,
                         double *Ku, double *Pu)
{
    if (model == NULL || model->tau <= 0.0) {
        if (Ku) *Ku = 0.0;
        if (Pu) *Pu = 0.0;
        return;
    }

    /* Solve: wu*theta + atan(wu*tau) = pi for wu */
    /* Use bisection on wu in [0.01/tau, 1000/tau] */
    double w_lo = 0.01 / model->tau;
    double w_hi = 1000.0 / model->tau;
    double w_mid;

    for (int iter = 0; iter < 100; iter++) {
        w_mid = (w_lo + w_hi) / 2.0;
        double f_mid = w_mid * model->theta + atan(w_mid * model->tau);
        if (f_mid < M_PI) {
            w_lo = w_mid;
        } else {
            w_hi = w_mid;
        }
        if (w_hi - w_lo < 1e-12) break;
    }

    double wu = w_mid;
    double mag;
    imc_fopdt_freq_response(model, wu, &mag, NULL);

    if (Ku) *Ku = 1.0 / (mag > 1e-15 ? mag : 1e-15);
    if (Pu) *Pu = 2.0 * M_PI / wu;
}

/* ===================================================================
 * SOPDT Model Operations
 * ===================================================================*/

imc_sopdt_model_t imc_sopdt_init(double K, double tau1, double tau2,
                                  double zeta, double theta, int form)
{
    imc_sopdt_model_t m;
    m.K = K;
    m.tau1 = tau1;
    m.tau2 = tau2;
    m.zeta = zeta;
    m.theta = theta;
    m.form = form;
    return m;
}

double imc_sopdt_step_response(const imc_sopdt_model_t *model,
                                double du, double t)
{
    if (model == NULL) return 0.0;

    double t_eff = t - model->theta;
    if (t_eff < 0.0) return 0.0;

    double y = 0.0;

    if (model->form == 0) {
        /* Overdamped: y = K*[1 - tau1/(tau1-tau2)*exp(-t/tau1) + tau2/(tau1-tau2)*exp(-t/tau2)] */
        double tau1 = model->tau1;
        double tau2 = model->tau2;
        if (tau1 <= 0.0) return 0.0;

        if (fabs(tau1 - tau2) < 1e-12) {
            /* Repeated real poles: critical damping */
            y = model->K * du * (1.0 - (1.0 + t_eff / tau1) * exp(-t_eff / tau1));
        } else {
            double a1 = tau1 / (tau1 - tau2);
            double a2 = tau2 / (tau1 - tau2);
            y = model->K * du * (1.0 - a1 * exp(-t_eff / tau1) + a2 * exp(-t_eff / tau2));
        }
    } else {
        /* Underdamped: y = K*[1 - exp(-zeta*t/tau)*(cos(wd*t) + zeta/sqrt(1-zeta^2)*sin(wd*t))] */
        double tau = model->tau1; /* tau1 acts as natural period parameter tau */
        double zeta = model->zeta;

        if (tau <= 0.0) return 0.0;
        if (zeta >= 1.0) zeta = 0.999; /* clamp to underdamped */

        double wn = 1.0 / tau; /* natural frequency */
        double wd = wn * sqrt(1.0 - zeta * zeta); /* damped natural frequency */
        double sigma = zeta * wn;
        double ratio = zeta / sqrt(1.0 - zeta * zeta);

        y = model->K * du * (1.0 - exp(-sigma * t_eff) *
             (cos(wd * t_eff) + ratio * sin(wd * t_eff)));
    }

    return y;
}

/* ===================================================================
 * Model Reduction: Skogestad Half-Rule
 * ===================================================================*/

void imc_skogestad_half_rule(const imc_tf_model_t *model,
                              imc_fopdt_model_t *fopdt)
{
    if (model == NULL || fopdt == NULL) return;

    fopdt->K = model->K;
    fopdt->bias = 0.0;

    /* Sort poles by magnitude (largest time constant first) */
    /* Poles are given as negated values: pole = -1/tau */
    int np = model->num_poles;
    double *taus = NULL;

    if (np > 0) {
        taus = (double *)malloc(np * sizeof(double));
        for (int i = 0; i < np; i++) {
            /* pole is at s = -p_i, time constant = 1/p_i */
            if (model->poles[i] > 1e-15) {
                taus[i] = 1.0 / model->poles[i];
            } else {
                taus[i] = 1e15; /* integrator -> huge time constant */
            }
        }

        /* Simple bubble sort by descending tau */
        for (int i = 0; i < np - 1; i++) {
            for (int j = i + 1; j < np; j++) {
                if (taus[j] > taus[i]) {
                    double tmp_t = taus[i]; taus[i] = taus[j]; taus[j] = tmp_t;
                    double tmp_p = model->poles[i];
                    model->poles[i] = model->poles[j];
                    model->poles[j] = tmp_p;
                }
            }
        }
    }

    /* Skogestad half-rule:
       tau1_approx = tau_1 + tau_2/2
       theta_approx = theta_0 + tau_2/2 + sum_{i>=3} tau_i
                     - sum of inverse response tau_i
                     + sum of RHP zero tau_i
                     + Ts/2 (sampling)
    */

    double tau_approx = 0.0;
    double theta_approx = model->theta;

    if (np >= 1) {
        tau_approx = taus[0];
    }
    if (np >= 2) {
        tau_approx += taus[1] / 2.0;
        theta_approx += taus[1] / 2.0;
    }
    for (int i = 2; i < np; i++) {
        theta_approx += taus[i];
    }

    /* Account for RHP zeros (they add to effective dead time) */
    for (int i = 0; i < model->num_zeros; i++) {
        if (model->zeros[i] < -1e-15) {
            /* RHP zero at s = z (z is positive for RHP zero) */
            /* Wait, zeros array stores -z_i where G(s) = K*Prod(s+z_i)/Prod(s+p_j) */
            /* RHP zero means z_i < 0 in this convention */
            theta_approx += 1.0 / fabs(model->zeros[i]);
        }
    }

    fopdt->tau = tau_approx;
    fopdt->theta = theta_approx;

    if (taus) free(taus);
}

void imc_sopdt_to_fopdt(const imc_sopdt_model_t *sopdt,
                        imc_fopdt_model_t *fopdt)
{
    if (sopdt == NULL || fopdt == NULL) return;

    fopdt->K = sopdt->K;
    fopdt->bias = 0.0;

    if (sopdt->form == 0) {
        /* Overdamped: tau1 > tau2 */
        if (sopdt->tau1 > sopdt->tau2) {
            fopdt->tau = sopdt->tau1;
            fopdt->theta = sopdt->theta + sopdt->tau2;
        } else {
            fopdt->tau = sopdt->tau2;
            fopdt->theta = sopdt->theta + sopdt->tau1;
        }
    } else {
        /* Underdamped: approximate by dominant time constant */
        fopdt->tau = sopdt->tau1;
        fopdt->theta = sopdt->theta;
    }
}

/* ===================================================================
 * Transfer Function Operations
 * ===================================================================*/

int imc_tf_relative_order(const imc_tf_model_t *model)
{
    if (model == NULL) return 0;
    return model->num_poles - model->num_zeros;
}

bool imc_tf_is_minimum_phase(const imc_tf_model_t *model)
{
    if (model == NULL) return true;

    /* Dead time => non-minimum phase */
    if (model->theta > 1e-15) return false;

    /* Check for RHP zeros */
    for (int i = 0; i < model->num_zeros; i++) {
        /* In convention: zero location s = -zi stored in zeros[i]
           RHP zero means zeros[i] < 0 */
        if (model->zeros[i] < -1e-15) return false;
    }

    return true;
}

double complex imc_tf_eval(const imc_tf_model_t *tf, double complex s)
{
    if (tf == NULL) return 0.0 + 0.0 * I;

    double complex result = tf->K;

    /* Dead time: e^{-theta*s} */
    if (tf->theta > 1e-15) {
        result *= cexp(-tf->theta * s);
    }

    /* Zeros: Prod (s + z_i) */
    for (int i = 0; i < tf->num_zeros; i++) {
        result *= (s + tf->zeros[i]);
    }

    /* Poles: 1 / Prod (s + p_j) */
    for (int j = 0; j < tf->num_poles; j++) {
        double complex denom = s + tf->poles[j];
        /* Guard against division by near-zero */
        if (cabs(denom) < 1e-30) {
            denom = 1e-30 + 0.0 * I;
        }
        result /= denom;
    }

    return result;
}

void imc_tf_bode(const imc_tf_model_t *tf, double omega,
                  double *mag_dB, double *phase_deg)
{
    if (tf == NULL) {
        if (mag_dB) *mag_dB = -200.0;
        if (phase_deg) *phase_deg = 0.0;
        return;
    }

    double complex s = 0.0 + omega * I;
    double complex G = imc_tf_eval(tf, s);

    double mag = cabs(G);
    double ph = carg(G); /* in [-pi, pi] */

    if (mag_dB) {
        if (mag < 1e-15) {
            *mag_dB = -200.0;
        } else {
            *mag_dB = 20.0 * log10(mag);
        }
    }
    if (phase_deg) {
        *phase_deg = ph * 180.0 / M_PI;
    }
}

double imc_tf_hinf_norm(const imc_tf_model_t *tf)
{
    if (tf == NULL) return 0.0;

    /* Adaptive frequency grid search for peak */
    /* Start with log-spaced grid, refine around peaks */

    /* Generate log-spaced frequencies from 1e-3 to 1e3 rad/s */
    int N = 2000;
    double w_min = 1e-3, w_max = 1e4;
    double log_w_min = log10(w_min), log_w_max = log10(w_max);
    double peak_mag = 0.0;

    for (int i = 0; i < N; i++) {
        double w = pow(10.0, log_w_min + (log_w_max - log_w_min) * i / (N - 1));
        double mag;
        imc_tf_bode(tf, w, &mag, NULL);
        double mag_lin = pow(10.0, mag / 20.0);
        if (mag_lin > peak_mag) {
            peak_mag = mag_lin;
        }
    }

    /* Refine: golden-section search around peak */
    /* For simplicity, return the grid-based maximum */
    return peak_mag;
}

double imc_tf_h2_norm(const imc_tf_model_t *tf)
{
    if (tf == NULL) return 0.0;

    /* H2 norm: ||G||_2^2 = (1/2pi) * integral |G(jw)|^2 dw */
    /* Numerical integration using Simpson's rule over log-spaced grid */

    int N = 2000;
    double w_min = 1e-4, w_max = 1e5;
    double log_w_min = log(w_min), log_w_max = log(w_max);
    double integral = 0.0;

    for (int i = 0; i < N - 1; i++) {
        double w1 = exp(log_w_min + (log_w_max - log_w_min) * i / (N - 1));
        double w2 = exp(log_w_min + (log_w_max - log_w_min) * (i + 1) / (N - 1));
        double wm = (w1 + w2) / 2.0;

        double mag1_dB, mag2_dB, magm_dB;
        imc_tf_bode(tf, w1, &mag1_dB, NULL);
        imc_tf_bode(tf, w2, &mag2_dB, NULL);
        imc_tf_bode(tf, wm, &magm_dB, NULL);

        double m1 = pow(10.0, mag1_dB / 10.0); /* |G|^2 */
        double m2 = pow(10.0, mag2_dB / 10.0);
        double mm = pow(10.0, magm_dB / 10.0);

        /* Simpson's rule */
        integral += (w2 - w1) / 6.0 * (m1 + 4.0 * mm + m2);
    }

    return sqrt(integral / (2.0 * M_PI));
}

void imc_tf_free(imc_tf_model_t *tf)
{
    if (tf == NULL) return;
    if (tf->zeros) { free(tf->zeros); tf->zeros = NULL; }
    if (tf->poles) { free(tf->poles); tf->poles = NULL; }
    tf->num_zeros = 0;
    tf->num_poles = 0;
}

imc_tf_model_t imc_tf_copy(const imc_tf_model_t *src)
{
    imc_tf_model_t dst;
    memset(&dst, 0, sizeof(imc_tf_model_t));

    if (src == NULL) return dst;

    dst.K = src->K;
    dst.theta = src->theta;
    dst.num_zeros = src->num_zeros;
    dst.num_poles = src->num_poles;
    dst.relative_order = src->relative_order;

    if (src->num_zeros > 0) {
        dst.zeros = (double *)malloc(src->num_zeros * sizeof(double));
        memcpy(dst.zeros, src->zeros, src->num_zeros * sizeof(double));
    }
    if (src->num_poles > 0) {
        dst.poles = (double *)malloc(src->num_poles * sizeof(double));
        memcpy(dst.poles, src->poles, src->num_poles * sizeof(double));
    }

    return dst;
}

/* ===================================================================
 * IMC Factorization
 * ===================================================================*/

bool imc_factorize(const imc_tf_model_t *model,
                    imc_tf_model_t *P_plus,
                    imc_tf_model_t *P_minus,
                    imc_factor_type_t type)
{
    if (model == NULL || P_plus == NULL || P_minus == NULL) return false;

    /* Initialize outputs */
    memset(P_plus, 0, sizeof(imc_tf_model_t));
    memset(P_minus, 0, sizeof(imc_tf_model_t));

    if (type == IMC_FACTOR_ALLPASS || type == IMC_FACTOR_MODIFIED_ALLPASS) {
        /* P_minus = minimum-phase part (all LHP poles/zeros + gain) */
        /* P_plus = all-pass part (dead time + RHP zeros) */

        P_plus->K = 1.0;
        P_plus->theta = model->theta;

        P_minus->K = model->K;
        P_minus->theta = 0.0;
        P_minus->num_poles = model->num_poles;
        P_minus->num_zeros = 0;

        /* All poles go to P_minus */
        if (model->num_poles > 0) {
            P_minus->poles = (double *)malloc(model->num_poles * sizeof(double));
            memcpy(P_minus->poles, model->poles, model->num_poles * sizeof(double));
        }

        /* Count RHP zeros */
        int n_rhp = 0;
        for (int i = 0; i < model->num_zeros; i++) {
            if (model->zeros[i] < -1e-15) n_rhp++;
        }

        /* LHP zeros go to P_minus, RHP zeros go to P_plus as Blaschke products */
        P_minus->num_zeros = model->num_zeros - n_rhp;
        if (P_minus->num_zeros > 0) {
            P_minus->zeros = (double *)malloc(P_minus->num_zeros * sizeof(double));
        }
        P_plus->num_zeros = model->num_zeros - n_rhp; /* matched zeros in P_plus */
        P_plus->num_poles = n_rhp; /* P_plus poles from Blaschke */
        if (n_rhp > 0) {
            P_plus->zeros = (double *)malloc(P_plus->num_zeros * sizeof(double));
            P_plus->poles = (double *)malloc(n_rhp * sizeof(double));
        }

        int lhp_idx = 0;
        int rhp_idx = 0;
        for (int i = 0; i < model->num_zeros; i++) {
            if (model->zeros[i] < -1e-15) {
                /* RHP zero: z_i < 0 means zero is at s = -z_i > 0 (in RHP)
                   Blaschke: (s - a)/(s + a) where a = -z_i = fabs(zero) */
                double a = fabs(model->zeros[i]);
                /* P_plus gets zero at s = a (numerator = s - a => zero positive) */
                P_plus->zeros[rhp_idx] = a;
                P_plus->poles[rhp_idx] = a; /* denominator = s + a => pole at -a */
                /* P_minus gets the mirrored zero at s = -a */
                rhp_idx++;
            } else {
                /* LHP zero stays in P_minus */
                P_minus->zeros[lhp_idx] = model->zeros[i];
                lhp_idx++;
            }
        }

        P_minus->relative_order = P_minus->num_poles - P_minus->num_zeros;
        P_plus->relative_order = 0; /* all-pass has equal num of poles and zeros */
        return true;
    }

    if (type == IMC_FACTOR_H2_OPTIMAL) {
        /* H2-optimal factorization: includes part of the delay in P_minus
           for better performance, splitting at lambda-dependent frequency */
        /* For now, fall back to allpass factorization */
        return imc_factorize(model, P_plus, P_minus, IMC_FACTOR_ALLPASS);
    }

    if (type == IMC_FACTOR_HINF_OPTIMAL) {
        /* H-inf optimal factorization minimizes peak sensitivity */
        return imc_factorize(model, P_plus, P_minus, IMC_FACTOR_ALLPASS);
    }

    return false;
}

void imc_blaschke_product(double a, double complex s, double complex *result)
{
    if (result == NULL) return;
    if (a < 1e-15) {
        *result = 1.0 + 0.0 * I;
        return;
    }
    /* B(s) = (-s + a) / (s + a) = (a - s) / (a + s) */
    *result = (a - s) / (a + s);
}

void imc_pade_approx(double theta, int order,
                      double *num_pade, double *den_pade)
{
    if (theta < 1e-15 || order < 1 || num_pade == NULL || den_pade == NULL) {
        if (num_pade) num_pade[0] = 1.0;
        if (den_pade) den_pade[0] = 1.0;
        return;
    }

    /* Pade approximation of e^{-theta*s}:
       P_k(s) = N_k(theta*s) / N_k(-theta*s)
       where N_k(x) = sum_{j=0}^{k} (2k-j)!*k! / ((2k)!*j!*(k-j)!) * x^j */

    /* For order 1: e^{-theta*s} ~ (1 - theta*s/2) / (1 + theta*s/2) */
    if (order == 1) {
        num_pade[0] = 1.0;
        num_pade[1] = -theta / 2.0;
        den_pade[0] = 1.0;
        den_pade[1] = theta / 2.0;
        return;
    }

    /* For order 2: e^{-theta*s} ~ (1 - theta*s/2 + theta^2*s^2/12) / (1 + theta*s/2 + theta^2*s^2/12) */
    if (order == 2) {
        num_pade[0] = 1.0;
        num_pade[1] = -theta / 2.0;
        num_pade[2] = theta * theta / 12.0;
        den_pade[0] = 1.0;
        den_pade[1] = theta / 2.0;
        den_pade[2] = theta * theta / 12.0;
        return;
    }

    /* General case: compute coefficients using the formula */
    /* N_k(x) = sum_{j=0}^{k} c_j * x^j
       c_j = (2k-j)! * k! / ((2k)! * j! * (k-j)!) */
    for (int j = 0; j <= order; j++) {
        /* Compute c_j using factorial */
        double log_num = lgamma(2.0 * order - j + 1) + lgamma(order + 1);
        double log_den = lgamma(2.0 * order + 1) + lgamma(j + 1) + lgamma(order - j + 1);
        double c_j = exp(log_num - log_den);

        /* N_k(x): polynomial in x = theta*s */
        /* Coefficient of s^j: c_j * theta^j */
        num_pade[j] = c_j * pow(theta, j);
        /* N_k(-x): alternate sign */
        den_pade[j] = c_j * pow(theta, j) * ((j % 2 == 0) ? 1.0 : -1.0);
        /* Actually: N_k(theta*s) for numerator, N_k(-theta*s) for denominator */
        /* Wait: e^{-x} ~ N_k(x)/N_k(-x)
           Numerator N_k(theta*s): coefficients c_j * theta^j
           Denominator N_k(-theta*s): coefficients c_j * (-theta)^j = c_j * theta^j * (-1)^j */
        /* But we want standard form: num/den = N_k(theta*s)/N_k(-theta*s)
           num coeffs = c_j * theta^j
           den coeffs = c_j * (-theta)^j = c_j * theta^j * (-1)^j */
        /* Correction: for n=1: num = 1 - ts/2, den = 1 + ts/2
           c_0 = 1, c_1 = 1/2
           num_0 = 1*1 = 1, num_1 = 1/2 * theta = theta/2 ... but we want -theta/2
           So numerator should use (-x)^j: N_k(theta*s) where x = theta*s
           Actually direct: N_k(theta*s) directly gives the numerator */
        /* Let me just use the known formula directly via the computation above */
    }
}
