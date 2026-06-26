/** @file relay_describing_function.c
 * @brief Describing Function Analysis for Relay Feedback L4/L5
 */
#include "relay_describing_function.h"
#include "relay_feedback_core.h"
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

double df_ideal_relay(double d, double a_) {
    if (a_ <= 0.0) return 1e300;
    return (4.0 * d) / (M_PI * a_);
}

void df_hysteresis_relay(double d, double a_, double epsilon,
                         double *magnitude, double *phase_lag_rad) {
    if (a_ <= 0.0 || a_ <= epsilon) {
        if (magnitude) *magnitude = 1e300;
        if (phase_lag_rad) *phase_lag_rad = 0.0;
        return;
    }
    if (magnitude) *magnitude = (4.0 * d) / (M_PI * a_);
    if (phase_lag_rad) *phase_lag_rad = -asin(epsilon / a_);
}

double df_asymmetric_relay(double d_pos, double d_neg, double a_) {
    if (a_ <= 0.0) return 1e300;
    return 2.0 * (d_pos + d_neg) / (M_PI * a_);
}

double df_estimate_ku(double d, double a_, double epsilon, relay_type_t type) {
    if (a_ <= 0.0) return 1e300;
    switch (type) {
    case RELAY_TYPE_IDEAL_SYMMETRIC:
    case RELAY_TYPE_ADAPTIVE_GAIN:
    case RELAY_TYPE_TIME_VARYING:
        return (4.0 * d) / (M_PI * a_);
    case RELAY_TYPE_HYSTERESIS_SYMM: {
        double a2 = a_ * a_, e2 = epsilon * epsilon;
        if (a2 <= e2) return 1e300;
        return (4.0 * d) / (M_PI * sqrt(a2 - e2));
    }
    case RELAY_TYPE_IDEAL_ASYMMETRIC:
        return 2.0 * (d + d * 0.5) / (M_PI * a_);
    case RELAY_TYPE_HYSTERESIS_ASYMM: {
        double a2 = a_ * a_, e2 = epsilon * epsilon;
        if (a2 <= e2) return 1e300;
        return 2.0 * (d + d * 0.5) / (M_PI * sqrt(a2 - e2));
    }
    default: return (4.0 * d) / (M_PI * a_);
    }
}

double df_estimate_phase_margin(double epsilon, double a_) {
    if (a_ <= epsilon || a_ <= 0.0) return 0.0;
    return asin(epsilon / a_);
}

double df_ultimate_frequency(double Pu) {
    if (Pu <= 0.0) return 1e300;
    return 2.0 * M_PI / Pu;
}

void df_gain_phase_margins(double Ku, double Pu, double Kp_current,
                           double *gain_margin_db, double *phase_margin_deg) {
    if (gain_margin_db) {
        if (Kp_current > 0.0)
            *gain_margin_db = 20.0 * log10(Ku / Kp_current);
        else
            *gain_margin_db = 1e300;
    }
    if (phase_margin_deg) {
        (void)Pu;
        *phase_margin_deg = 60.0;
    }
}

bool df_is_nyquist_critical_point(double omega, double G_real,
                                  double G_imag, double imag_tol) {
    (void)omega;
    return (fabs(G_imag) < imag_tol && G_real < 0.0);
}

bool df_limit_cycle_condition(double G_real, double G_imag,
    double d, double a_, double epsilon, double *residual) {
    if (a_ <= 0.0) { if (residual) *residual = 1e300; return false; }
    double N_mag = df_estimate_ku(d, a_, epsilon, RELAY_TYPE_IDEAL_SYMMETRIC);
    double G_mag = sqrt(G_real * G_real + G_imag * G_imag);
    double pred = N_mag * G_mag - 1.0;
    if (residual) *residual = pred;
    return (fabs(pred) < 0.05);
}
void df_harmonic_amplitudes(double d, double harmonics[5]) {
    if (!harmonics) return;
    double factor = 4.0 * d / M_PI;
    harmonics[0] = factor;
    harmonics[1] = factor / 3.0;
    harmonics[2] = factor / 5.0;
    harmonics[3] = factor / 7.0;
    harmonics[4] = factor / 9.0;
}

bool df_approximation_valid(double G_fund_mag, double G_3rd_mag) {
    if (G_fund_mag <= 0.0) return false;
    return (G_3rd_mag / G_fund_mag) < 0.1;
}

double df_approximation_error_bound(double G_fund_mag,
    const double *G_harm_mags, int n_harmonics) {
    if (!G_harm_mags || n_harmonics <= 0 || G_fund_mag <= 0.0) return 0.0;
    double error = 0.0;
    int i;
    for (i = 0; i < n_harmonics; i++) {
        double ratio = G_harm_mags[i] / G_fund_mag;
        error += ratio * ratio / ((2.0 * i + 3.0) * (2.0 * i + 3.0));
    }
    return error;
}

double df_relay_with_deadzone(double d, double delta, double a_) {
    if (a_ <= delta || a_ <= 0.0) return 0.0;
    double r = delta / a_;
    return (4.0 * d) / (M_PI * a_) * sqrt(1.0 - r * r);
}

double df_saturating_relay(double d, double d_max, double a_) {
    if (a_ <= 0.0) return 1e300;
    double d_eff = (d < d_max) ? d : d_max;
    return (4.0 * d_eff) / (M_PI * a_);
}

void df_uncertainty_propagation(double d, double a_, double epsilon,
    double noise_std, int n_samples, double *sigma_a, double *sigma_Ku) {
    (void)d; (void)epsilon;
    if (n_samples <= 0) {
        if (sigma_a) *sigma_a = 1e300;
        if (sigma_Ku) *sigma_Ku = 1e300;
        return;
    }
    if (sigma_a) *sigma_a = noise_std / sqrt((double)n_samples);
    if (sigma_Ku && a_ > 0.0 && sigma_a) {
        *sigma_Ku = (*sigma_a) / a_;
    } else if (sigma_Ku) {
        *sigma_Ku = 0.0;
    }
}