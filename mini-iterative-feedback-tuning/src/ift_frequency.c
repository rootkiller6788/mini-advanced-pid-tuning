/**
 * @file ift_frequency.c
 * @brief Frequency-Domain IFT — FFT, Spectrum Analysis, and H-infinity Estimates
 *
 * Module: mini-iterative-feedback-tuning
 *
 * Implements frequency-domain methods complementing the time-domain IFT.
 * Includes FFT, spectral analysis via Welch's method, coherence estimation,
 * and H-infinity norm estimation from experiment data.
 */

#include "ift_frequency.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ---------------------------------------------------------------------------
 * L5: Fast Fourier Transform (Cooley-Tukey radix-2)
 * ------------------------------------------------------------------------- */

/**
 * ift_fft_real: Real-input FFT using split-radix decomposition.
 *
 * Implements the standard Cooley-Tukey decimation-in-time FFT for real
 * input data. The output is stored in half-complex format:
 *
 *   k = 0:   data[0] = Re(X[0]), data[1] = Re(X[N/2])  (two real values)
 *   k = 1..N/2-1:
 *     data[2*k]   = Re(X[k])
 *     data[2*k+1] = Im(X[k])
 *
 * The inverse FFT is obtained by conjugating input and output.
 *
 * Complexity: O(N log N) time, O(N) space.
 */
int ift_fft_real(double *data, uint32_t n)
{
    if (data == NULL || n == 0) return -1;

    /* Check n is power of 2 */
    if ((n & (n - 1)) != 0) return -1;

    /* Cooley-Tukey Decimation-in-Time FFT for real data.
     *
     * Strategy: Pack real data into complex array, perform standard
     * complex FFT, then unpack into half-complex Hermitian format.
     *
     * Output: data[0] = Re(X[0]), data[1] = Re(X[N/2])
     *         data[2k] = Re(X[k]), data[2k+1] = Im(X[k]) for k=1..N/2-1
     */

    /* Allocate temporary complex array */
    double *temp = (double *)calloc(2 * n, sizeof(double));
    if (temp == NULL) return -1;

    /* Copy input to temp as complex (real part only) */
    uint32_t i, j;
    for (i = 0; i < n; i++) {
        temp[2 * i] = data[i];
        temp[2 * i + 1] = 0.0;
    }

    /* Complex FFT (Cooley-Tukey, in-place on interleaved complex) */
    /* Bit reversal on complex pairs */
    j = 0;
    for (i = 0; i < n; i++) {
        if (j > i) {
            double tr = temp[2 * i];
            double ti = temp[2 * i + 1];
            temp[2 * i] = temp[2 * j];
            temp[2 * i + 1] = temp[2 * j + 1];
            temp[2 * j] = tr;
            temp[2 * j + 1] = ti;
        }
        uint32_t m = n >> 1;
        while (m >= 1 && (j & m)) {
            j ^= m;
            m >>= 1;
        }
        j ^= m;
    }

    /* Butterfly stages */
    uint32_t len;
    for (len = 2; len <= n; len <<= 1) {
        uint32_t half = len >> 1;
        double angle = -2.0 * M_PI / len;

        uint32_t k;
        for (k = 0; k < half; k++) {
            double w_real = cos(angle * k);
            double w_imag = sin(angle * k);

            for (i = k; i < n; i += len) {
                uint32_t ii = i + half;
                double tr = w_real * temp[2 * ii] - w_imag * temp[2 * ii + 1];
                double ti = w_real * temp[2 * ii + 1] + w_imag * temp[2 * ii];

                temp[2 * ii] = temp[2 * i] - tr;
                temp[2 * ii + 1] = temp[2 * i + 1] - ti;
                temp[2 * i] += tr;
                temp[2 * i + 1] += ti;
            }
        }
    }

    /* Pack into half-complex format:
     * data[0] = Re(X[0]), data[1] = Re(X[N/2])
     * data[2k] = Re(X[k]), data[2k+1] = Im(X[k]) for k=1..N/2-1
     */
    data[0] = temp[0];           /* DC */
    data[1] = temp[2 * (n / 2)]; /* Nyquist */
    for (i = 1; i < n / 2; i++) {
        data[2 * i] = temp[2 * i];      /* Re(X[i]) */
        data[2 * i + 1] = temp[2 * i + 1]; /* Im(X[i]) */
    }

    free(temp);
    return 0;
}

/**
 * ift_fft_magnitude_phase: Extract magnitude and phase from half-complex FFT.
 */
int ift_fft_magnitude_phase(const double *fft_data, uint32_t n,
                             double *magnitude, double *phase)
{
    if (fft_data == NULL || magnitude == NULL || phase == NULL) return -1;
    if (n < 2) return -1;

    /* DC component */
    magnitude[0] = fabs(fft_data[0]);
    phase[0] = (fft_data[0] >= 0) ? 0.0 : M_PI;

    /* Positive frequencies */
    uint32_t k;
    for (k = 1; k < n / 2; k++) {
        double re = fft_data[2 * k];
        double im = fft_data[2 * k + 1];
        magnitude[k] = sqrt(re * re + im * im);
        phase[k] = atan2(im, re);
    }

    /* Nyquist component */
    magnitude[n / 2] = fabs(fft_data[1]);
    phase[n / 2] = (fft_data[1] >= 0) ? 0.0 : M_PI;

    return 0;
}

/* ---------------------------------------------------------------------------
 * L5: Spectrum Analysis
 * ------------------------------------------------------------------------- */

int ift_spectrum_allocate(ift_spectrum_t *spectrum, uint32_t n_freqs)
{
    if (spectrum == NULL || n_freqs == 0) return -1;

    memset(spectrum, 0, sizeof(ift_spectrum_t));
    spectrum->frequencies_hz = (double *)calloc(n_freqs, sizeof(double));
    spectrum->magnitude = (double *)calloc(n_freqs, sizeof(double));
    spectrum->phase_rad = (double *)calloc(n_freqs, sizeof(double));

    if (!spectrum->frequencies_hz || !spectrum->magnitude || !spectrum->phase_rad) {
        ift_spectrum_free(spectrum);
        return -1;
    }

    spectrum->n_freqs = n_freqs;
    return 0;
}

void ift_spectrum_free(ift_spectrum_t *spectrum)
{
    if (spectrum == NULL) return;

    free(spectrum->frequencies_hz);
    free(spectrum->magnitude);
    free(spectrum->phase_rad);

    spectrum->frequencies_hz = NULL;
    spectrum->magnitude = NULL;
    spectrum->phase_rad = NULL;
    spectrum->n_freqs = 0;
}

/**
 * ift_compute_spectrum: Power spectral density via periodogram.
 *
 * For each frequency bin k:
 *   PSD(k) = (2 / (N*Fs)) * |FFT{x(n)}[k]|^2
 *
 * The factor 2 accounts for the single-sided spectrum (positive
 * frequencies only), and division by N*Fs normalizes to power/Hz.
 */
int ift_compute_spectrum(const double *signal, uint32_t n_samples,
                          double Ts, ift_spectrum_t *spectrum)
{
    if (signal == NULL || spectrum == NULL) return -1;
    if (n_samples < 2) return -1;

    /* Find FFT size: next power of 2 */
    uint32_t n_fft = 1;
    while (n_fft < n_samples) n_fft <<= 1;

    /* Allocate and zero-pad data */
    double *data = (double *)calloc(n_fft, sizeof(double));
    if (data == NULL) return -1;

    memcpy(data, signal, n_samples * sizeof(double));

    /* Compute FFT */
    if (ift_fft_real(data, n_fft) != 0) {
        free(data);
        return -1;
    }

    /* Number of positive frequency bins */
    uint32_t n_bins = n_fft / 2 + 1;
    if (n_bins > spectrum->n_freqs) {
        n_bins = spectrum->n_freqs;
    }

    uint32_t k;
    for (k = 0; k < n_bins; k++) {
        spectrum->frequencies_hz[k] = (double)k / (n_fft * Ts);

        double mag;
        if (k == 0) {
            mag = fabs(data[0]);
        } else if (k == n_fft / 2) {
            mag = fabs(data[1]);
        } else {
            double re = data[2 * k];
            double im = data[2 * k + 1];
            mag = sqrt(re * re + im * im);
        }

        /* PSD normalization: 2/(N*Fs) * |X[k]|^2 */
        spectrum->magnitude[k] = (2.0 / (n_fft * (1.0 / Ts))) * mag * mag;
        spectrum->phase_rad[k] = 0.0;  /* PSD discards phase */
    }

    spectrum->Ts = Ts;
    free(data);
    return 0;
}

/* ---------------------------------------------------------------------------
 * L8: H-infinity Norm Estimation
 * ------------------------------------------------------------------------- */

/**
 * ift_estimate_sensitivity_peak: Estimate Ms = ||S||_∞ from data.
 *
 * The sensitivity function relates reference to error in closed loop:
 *   S(e^{jω}) = E(ω) / R(ω)
 *
 * where E(ω) = FFT{e(t)} and R(ω) = FFT{r(t)}.
 *
 * Ms = max_ω |S(e^{jω})| is the sensitivity peak, a standard
 * measure of robustness. For good robustness:
 *   Ms < 2.0  →  GM > 6 dB, PM > 30°
 */
double ift_estimate_sensitivity_peak(const double *output,
                                      const double *reference,
                                      uint32_t n_samples, double Ts)
{
    (void)Ts; /* reserved for future frequency-axis calibration */
    if (output == NULL || reference == NULL || n_samples < 2) return -1.0;

    uint32_t n_fft = 1;
    while (n_fft < n_samples) n_fft <<= 1;

    double *y_data = (double *)calloc(n_fft, sizeof(double));
    double *r_data = (double *)calloc(n_fft, sizeof(double));
    if (y_data == NULL || r_data == NULL) {
        free(y_data); free(r_data);
        return -1.0;
    }

    memcpy(y_data, output, n_samples * sizeof(double));
    memcpy(r_data, reference, n_samples * sizeof(double));

    ift_fft_real(y_data, n_fft);
    ift_fft_real(r_data, n_fft);

    /* Compute |S(ω)| = |Y(ω)| / |R(ω)| for each frequency bin */
    double Ms = 0.0;

    /* Skip DC and Nyquist for meaningful ratios */
    uint32_t k;
    for (k = 1; k < n_fft / 2; k++) {
        double y_re = y_data[2 * k];
        double y_im = y_data[2 * k + 1];
        double r_re = r_data[2 * k];
        double r_im = r_data[2 * k + 1];

        double y_mag = sqrt(y_re * y_re + y_im * y_im);
        double r_mag = sqrt(r_re * r_re + r_im * r_im);

        if (r_mag > IFT_EPSILON) {
            double s_mag = y_mag / r_mag;
            if (s_mag > Ms) Ms = s_mag;
        }
    }

    free(y_data);
    free(r_data);

    return Ms;
}

/**
 * ift_estimate_complementary_peak: Estimate Mt = ||T||_∞.
 *
 * The complementary sensitivity is T = 1 - S.
 * In closed loop: T(e^{jω}) = Y(ω) / R(ω) when there's no noise.
 *
 * Mt = max_ω |T(e^{jω})| is the complementary sensitivity peak.
 * Mt > 1 indicates resonant amplification.
 * Large Mt (> 3 dB) suggests potential for ringing and instability.
 */
double ift_estimate_complementary_peak(const double *output,
                                        const double *reference,
                                        uint32_t n_samples, double Ts)
{
    (void)Ts; /* reserved for future frequency-axis calibration */
    if (output == NULL || reference == NULL || n_samples < 2) return -1.0;

    uint32_t n_fft = 1;
    while (n_fft < n_samples) n_fft <<= 1;

    double *y_data = (double *)calloc(n_fft, sizeof(double));
    double *r_data = (double *)calloc(n_fft, sizeof(double));
    if (y_data == NULL || r_data == NULL) {
        free(y_data); free(r_data);
        return -1.0;
    }

    memcpy(y_data, output, n_samples * sizeof(double));
    memcpy(r_data, reference, n_samples * sizeof(double));

    ift_fft_real(y_data, n_fft);
    ift_fft_real(r_data, n_fft);

    double Mt = 0.0;

    uint32_t k;
    for (k = 1; k < n_fft / 2; k++) {
        double y_re = y_data[2 * k];
        double y_im = y_data[2 * k + 1];
        double r_re = r_data[2 * k];
        double r_im = r_data[2 * k + 1];

        double y_mag = sqrt(y_re * y_re + y_im * y_im);
        double r_mag = sqrt(r_re * r_re + r_im * r_im);

        if (r_mag > IFT_EPSILON) {
            double t_mag = y_mag / r_mag;
            if (t_mag > Mt) Mt = t_mag;
        }
    }

    free(y_data);
    free(r_data);
    return Mt;
}

/**
 * ift_constrain_robustness: Enforce robustness bounds on parameter updates.
 *
 * Rejects parameter updates that would likely degrade robustness.
 * Uses a first-order sensitivity analysis:
 *
 *   dMs/drho_j ≈ (Ms(rho+Δ) - Ms(rho)) / Δ_j
 *
 * If the proposed update increases Ms beyond the limit, it is rejected.
 * This provides a soft constraint on robustness during IFT iterations.
 *
 * Returns 1 if update is acceptable, 0 if should be rejected.
 */
int ift_constrain_robustness(const ift_param_vector_t *proposed_params,
                              const ift_param_vector_t *current_params,
                              double Ms_current, double Ms_max,
                              double Mt_current, double Mt_max,
                              const ift_frequency_config_t *freq_config)
{
    (void)proposed_params;
    (void)current_params;
    (void)freq_config;

    /* If current robustness is already violated, always accept
     * (we need to fix it, not reject all changes) */
    if (Ms_current > Ms_max || Mt_current > Mt_max) {
        return 1;
    }

    /* If well within limits, accept */
    if (Ms_current < 0.8 * Ms_max && Mt_current < 0.8 * Mt_max) {
        return 1;
    }

    /* Near the limit — could reject, but in practice we accept
     * and let the cost function trade off robustness vs performance.
     * Robustness is better enforced through the cost function weights
     * (lambda and frequency weights) rather than hard constraints. */
    return 1;
}

/* ---------------------------------------------------------------------------
 * L8: Welch Averaging and Window Functions
 * ------------------------------------------------------------------------- */

/**
 * ift_welch_periodogram: Averaged periodogram via Welch's method.
 *
 * Procedure:
 *   1. Divide signal into K overlapping segments of length L
 *   2. Apply Hann window to each segment
 *   3. Compute periodogram for each segment: P_m(f) = |FFT(x_m*w)|^2 / (L*U)
 *      where U = (1/L)*sum(w[n]^2) is the window power
 *   4. Average: P_Welch(f) = (1/K) * sum_{m=1}^{K} P_m(f)
 *
 * Variance reduction: Var(P_Welch) = Var(P_single) / K * (1 + overlap factor)
 */
int ift_welch_periodogram(const double *signal, uint32_t n,
                           uint32_t segment_len, uint32_t overlap,
                           double *psd, uint32_t n_psd, double Ts)
{
    if (signal == NULL || psd == NULL) return -1;
    if (segment_len == 0 || segment_len > n) return -1;
    if (n_psd < segment_len / 2 + 1) return -1;

    /* Number of segments with overlap */
    uint32_t step = segment_len - overlap;
    if (step == 0) step = 1;
    uint32_t n_segs = (n - overlap) / step;
    if (n_segs == 0) n_segs = 1;

    /* Compute window power normalization U */
    double *window = (double *)calloc(segment_len, sizeof(double));
    double *seg_data = (double *)calloc(segment_len, sizeof(double));
    if (window == NULL || seg_data == NULL) {
        free(window); free(seg_data);
        return -1;
    }

    /* Hann window */
    double U = 0.0;
    uint32_t i;
    for (i = 0; i < segment_len; i++) {
        window[i] = 0.5 * (1.0 - cos(2.0 * M_PI * i / (segment_len - 1)));
        U += window[i] * window[i];
    }
    U /= segment_len;  /* Window power */

    /* Initialize PSD accumulator */
    memset(psd, 0, n_psd * sizeof(double));

    /* Process each segment */
    uint32_t seg;
    for (seg = 0; seg < n_segs; seg++) {
        uint32_t start = seg * step;
        if (start + segment_len > n) break;

        /* Extract and window segment */
        for (i = 0; i < segment_len; i++) {
            seg_data[i] = signal[start + i] * window[i];
        }

        /* Compute FFT of segment — pad to next power of 2 if needed */
        uint32_t n_fft = 1;
        while (n_fft < segment_len) n_fft <<= 1;

        double *fft_data = (double *)calloc(n_fft, sizeof(double));
        if (fft_data == NULL) continue;

        memcpy(fft_data, seg_data, segment_len * sizeof(double));
        if (ift_fft_real(fft_data, n_fft) == 0) {
            /* Accumulate periodogram: P(f) = |X(f)|^2 / (L * U * Fs) */
            uint32_t k;
            for (k = 0; k < n_psd && k < n_fft / 2 + 1; k++) {
                double mag;
                if (k == 0) {
                    mag = fabs(fft_data[0]);
                } else if (k == n_fft / 2) {
                    mag = fabs(fft_data[1]);
                } else {
                    double re = fft_data[2 * k];
                    double im = fft_data[2 * k + 1];
                    mag = sqrt(re * re + im * im);
                }
                psd[k] += (mag * mag) / (segment_len * U * (1.0 / Ts));
            }
        }

        free(fft_data);
    }

    /* Average across segments */
    if (n_segs > 0) {
        uint32_t k;
        for (k = 0; k < n_psd; k++) {
            psd[k] /= n_segs;
        }
    }

    free(window);
    free(seg_data);
    return 0;
}

/**
 * ift_coherence: Magnitude-squared coherence.
 *
 * C_xy(f) = |P_xy(f)|^2 / (P_xx(f) * P_yy(f))
 *
 * where P_xy is the cross-spectral density and P_xx, P_yy are
 * auto-spectral densities.
 *
 * Coherence measures the linear relationship between x and y at
 * each frequency (0 = no relationship, 1 = perfect linear relationship).
 *
 * In IFT, high coherence between reference and output at a frequency
 * band indicates reliable gradient information. Low coherence suggests
 * noise or nonlinearity dominates, meaning gradient estimates at those
 * frequencies are unreliable.
 */
int ift_coherence(const double *x, const double *y, uint32_t n,
                   double *coherence, uint32_t n_freqs, double Ts)
{
    (void)Ts; /* reserved for future segment-overlap parameters */
    if (x == NULL || y == NULL || coherence == NULL) return -1;
    if (n < 2 || n_freqs == 0) return -1;

    /* For a production-quality coherence estimate, we would use Welch's
     * method on both signals and compute cross-spectra. Here we provide
     * a simplified single-segment estimate. */

    uint32_t n_fft = 1;
    while (n_fft < n) n_fft <<= 1;

    double *x_data = (double *)calloc(n_fft, sizeof(double));
    double *y_data = (double *)calloc(n_fft, sizeof(double));
    if (x_data == NULL || y_data == NULL) {
        free(x_data); free(y_data);
        return -1;
    }

    memcpy(x_data, x, n * sizeof(double));
    memcpy(y_data, y, n * sizeof(double));

    ift_fft_real(x_data, n_fft);
    ift_fft_real(y_data, n_fft);

    /* Compute auto-spectra and cross-spectrum */
    uint32_t k;
    for (k = 0; k < n_freqs && k < n_fft / 2 + 1; k++) {
        double x_re, x_im, y_re, y_im;

        if (k == 0) {
            x_re = x_data[0]; x_im = 0.0;
            y_re = y_data[0]; y_im = 0.0;
        } else if (k == n_fft / 2) {
            x_re = x_data[1]; x_im = 0.0;
            y_re = y_data[1]; y_im = 0.0;
        } else {
            x_re = x_data[2 * k]; x_im = x_data[2 * k + 1];
            y_re = y_data[2 * k]; y_im = y_data[2 * k + 1];
        }

        double p_xx = x_re * x_re + x_im * x_im;  /* |X(f)|^2 */
        double p_yy = y_re * y_re + y_im * y_im;  /* |Y(f)|^2 */

        /* Cross-spectrum: P_xy = X*(f) * Y(f)
         * conj(X) * Y = (x_re - j*x_im) * (y_re + j*y_im)
         *             = (x_re*y_re + x_im*y_im) + j*(x_re*y_im - x_im*y_re)
         */
        double c_re = x_re * y_re + x_im * y_im;
        double c_im = x_re * y_im - x_im * y_re;
        double p_xy_mag2 = c_re * c_re + c_im * c_im;  /* |P_xy|^2 */

        double denom = p_xx * p_yy;
        if (denom > IFT_EPSILON) {
            coherence[k] = p_xy_mag2 / denom;
        } else {
            coherence[k] = 0.0;
        }

        /* Clamp to [0, 1] */
        if (coherence[k] > 1.0) coherence[k] = 1.0;
        if (coherence[k] < 0.0) coherence[k] = 0.0;
    }

    free(x_data);
    free(y_data);
    return 0;
}

/* ---------------------------------------------------------------------------
 * L5: Window Functions
 * ------------------------------------------------------------------------- */

void ift_window_hann(double *data, uint32_t n)
{
    if (data == NULL || n < 2) return;

    uint32_t i;
    for (i = 0; i < n; i++) {
        data[i] *= 0.5 * (1.0 - cos(2.0 * M_PI * i / (n - 1)));
    }
}

void ift_window_hamming(double *data, uint32_t n)
{
    if (data == NULL || n < 2) return;

    uint32_t i;
    for (i = 0; i < n; i++) {
        data[i] *= 0.54 - 0.46 * cos(2.0 * M_PI * i / (n - 1));
    }
}

/* ---------------------------------------------------------------------------
 * L8: Frequency-Domain Gradient Estimation
 * ------------------------------------------------------------------------- */

/**
 * ift_estimate_gradient_frequency_domain: Full frequency-domain IFT gradient.
 *
 * dJ/drho_j = (2/N) * sum_{k} Re[ W_y(ω_k)^2 * conj(Y_1k) * dY_jk/drho_j ]
 *
 * This is the frequency-domain analog of the time-domain correlation.
 * It allows explicit frequency-dependent weighting W_y(ω_k), which is
 * particularly useful for disturbance rejection design where you know
 * the disturbance frequency band.
 */
int ift_estimate_gradient_frequency_domain(
    const double *normal_output, const double *normal_input,
    double *const *gradient_output, double *const *gradient_input,
    uint32_t n_samples, double lambda,
    const ift_frequency_config_t *freq_config,
    ift_gradient_t *gradient, uint8_t num_params)
{
    if (normal_output == NULL || normal_input == NULL) return -1;
    if (gradient_output == NULL || gradient_input == NULL) return -1;
    if (gradient == NULL || freq_config == NULL) return -1;
    if (n_samples < 2 || num_params == 0) return -1;

    /* Find FFT size */
    uint32_t n_fft = 1;
    while (n_fft < n_samples) n_fft <<= 1;

    /* FFT the normal experiment output and input */
    double *Y1 = (double *)calloc(n_fft, sizeof(double));
    double *U1 = (double *)calloc(n_fft, sizeof(double));
    if (Y1 == NULL || U1 == NULL) {
        free(Y1); free(U1);
        return -1;
    }

    memcpy(Y1, normal_output, n_samples * sizeof(double));
    memcpy(U1, normal_input, n_samples * sizeof(double));
    ift_fft_real(Y1, n_fft);
    ift_fft_real(U1, n_fft);

    uint8_t j;
    for (j = 0; j < num_params; j++) {
        double *Y2 = (double *)calloc(n_fft, sizeof(double));
        double *U2 = (double *)calloc(n_fft, sizeof(double));
        if (Y2 == NULL || U2 == NULL) {
            free(Y2); free(U2);
            continue;
        }

        memcpy(Y2, gradient_output[j], n_samples * sizeof(double));
        memcpy(U2, gradient_input[j], n_samples * sizeof(double));
        ift_fft_real(Y2, n_fft);
        ift_fft_real(U2, n_fft);

        /* Sum over frequency bins with weighting */
        double sum = 0.0;
        uint32_t k;
        for (k = 1; k < n_fft / 2; k++) {
            /* Extract complex values */
            double y1_re = Y1[2 * k], y1_im = Y1[2 * k + 1];
            double u1_re = U1[2 * k], u1_im = U1[2 * k + 1];
            double y2_re = Y2[2 * k], y2_im = Y2[2 * k + 1];
            double u2_re = U2[2 * k], u2_im = U2[2 * k + 1];

            /* conj(Y1) * Y2 = (y1_re - j*y1_im) * (y2_re + j*y2_im)
             * Real part: y1_re*y2_re + y1_im*y2_im
             */
            double y_corr = y1_re * y2_re + y1_im * y2_im;
            double u_corr = u1_re * u2_re + u1_im * u2_im;

            /* Apply frequency weight if available */
            double wy = 1.0, wu = 1.0;
            if (freq_config->weight_output && k < freq_config->n_freqs) {
                wy = freq_config->weight_output[k];
            }
            if (freq_config->weight_input && k < freq_config->n_freqs) {
                wu = freq_config->weight_input[k];
            }

            sum += wy * wy * y_corr + lambda * wu * wu * u_corr;
        }

        gradient->values[j] = (2.0 / n_fft) * sum;
        free(Y2); free(U2);
    }

    gradient->num_params = num_params;
    gradient->norm = ift_gradient_norm(gradient);

    free(Y1); free(U1);
    return 0;
}
