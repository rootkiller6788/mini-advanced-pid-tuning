/**
 * @file ift_frequency.h
 * @brief Frequency-Domain IFT — H-infinity and Frequency-Weighted Methods
 *
 * Module: mini-iterative-feedback-tuning
 * Knowledge Coverage: L5 Algorithms, L8 Advanced Topics
 *
 * Frequency-domain IFT extends the standard time-domain formulation
 * to directly shape closed-loop transfer functions.
 *
 * The frequency-domain cost function is:
 *
 *   J(rho) = ∫_{-pi}^{pi} [ |W_y*S(rho)|^2 * Phi_r(ω)
 *                          + |W_u*C(rho)*S(rho)|^2 * Phi_r(ω) ] dω
 *
 * where:
 *   S(rho) = 1/(1 + G*C(rho))      (sensitivity function)
 *   C(rho)*S(rho) = T(rho)/G       (control sensitivity)
 *   W_y = output frequency weight
 *   W_u = input frequency weight
 *   Phi_r = reference signal power spectral density
 *
 * Using Parseval's theorem, the frequency-domain gradient is the
 * Fourier-domain equivalent of the time-domain correlation:
 *
 *   dJ/drho_j = (1/pi) * ∫ Re[ W_y * Y(ω) * dY_j(ω)/drho_j
 *                              + lambda * W_u * U(ω) * dU_j(ω)/drho_j ] dω
 *
 * Reference:
 *   Kammer, Bitmead, Bartlett, "Direct iterative tuning via spectral
 *   analysis," Automatica, vol. 36, pp. 1301-1307, 2000.
 */

#ifndef IFT_FREQUENCY_H
#define IFT_FREQUENCY_H

#include "ift_core.h"
#include "ift_experiment.h"
#include "ift_gradient.h"
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L5: Frequency-Domain Data Structures
 * ------------------------------------------------------------------------- */

/**
 * Complex number for frequency-domain computations.
 */
typedef struct {
    double real;
    double imag;
} ift_complex_t;

/**
 * Frequency grid specification for spectral analysis.
 */
typedef struct {
    double *frequencies_hz;       /**< Frequency vector (Hz) */
    double *magnitude;            /**< Magnitude spectrum per frequency */
    double *phase_rad;            /**< Phase spectrum per frequency */
    uint32_t n_freqs;             /**< Number of frequency points */
    double Ts;                    /**< Sampling time (for DFT scaling) */
} ift_spectrum_t;

/**
 * Frequency-domain IFT configuration.
 */
typedef struct {
    double w_low_hz;              /**< Lower frequency bound */
    double w_high_hz;             /**< Upper frequency bound */
    double *weight_output;        /**< W_y(ω) frequency weighting for output */
    double *weight_input;         /**< W_u(ω) frequency weighting for input */
    uint32_t n_freqs;             /**< Number of frequency points */
    int use_log_spacing;          /**< Logarithmic frequency spacing */
    double Ts;                    /**< Sampling time */
} ift_frequency_config_t;

/* ---------------------------------------------------------------------------
 * L5: Frequency-Domain API
 * ------------------------------------------------------------------------- */

/**
 * ift_fft_real: Compute real-input FFT (in-place, radix-2).
 *
 * Uses the split-radix algorithm for real data to compute the
 * discrete Fourier transform:
 *
 *   X[k] = sum_{n=0}^{N-1} x[n] * exp(-j*2*pi*k*n/N)
 *
 * The output is stored in half-complex format:
 *   k=0: DC component (real)
 *   k=1..N/2: Complex values (real, imag interleaved)
 *   k=N/2: Nyquist component (real)
 *
 * @param data    [in/out] Real input data → half-complex output
 * @param n       [in]     Number of points (must be power of 2)
 * @return 0 on success, -1 on invalid size
 */
int ift_fft_real(double *data, uint32_t n);

/**
 * ift_fft_magnitude_phase: Extract magnitude and phase from FFT.
 *
 * Converts half-complex FFT output to magnitude (in linear units)
 * and phase (in radians) spectra.
 */
int ift_fft_magnitude_phase(const double *fft_data, uint32_t n,
                             double *magnitude, double *phase);

/**
 * ift_compute_spectrum: Compute power spectral density via Welch's method.
 *
 * Divides signal into overlapping segments, applies Hann window,
 * computes periodogram for each segment, and averages.
 *
 * Segment length L = N/4, overlap = L/2.
 */
int ift_compute_spectrum(const double *signal, uint32_t n_samples,
                          double Ts, ift_spectrum_t *spectrum);

/**
 * ift_spectrum_allocate: Allocate spectrum structure.
 */
int ift_spectrum_allocate(ift_spectrum_t *spectrum, uint32_t n_freqs);

/**
 * ift_spectrum_free: Free spectrum buffers.
 */
void ift_spectrum_free(ift_spectrum_t *spectrum);

/* ---------------------------------------------------------------------------
 * L8: Frequency-Domain IFT Gradient
 * ------------------------------------------------------------------------- */

/**
 * ift_estimate_gradient_frequency_domain: Full frequency-domain gradient.
 *
 * Implements the Kammer et al. (2000) frequency-domain IFT gradient:
 *
 *   dJ/drho_j = (2/N) * sum_{k=1}^{N/2-1} Re[
 *       |W_y(ω_k)|^2 * conj(Y^(1)(ω_k)) * dY_j/drho_j(ω_k)
 *     + lambda * |W_u(ω_k)|^2 * conj(U^(1)(ω_k)) * dU_j/drho_j(ω_k)
 *   ]
 *
 * where ω_k = 2*pi*k/(N*Ts) are the DFT frequency bins.
 *
 * This formulation allows precise frequency-band weighting of the
 * optimization criterion, useful for:
 *   - Disturbance rejection at specific frequencies
 *   - Noise sensitivity shaping
 *   - Robustness constraints via H-infinity weighting
 */
int ift_estimate_gradient_frequency_domain(
    const double *normal_output, const double *normal_input,
    double *const *gradient_output, double *const *gradient_input,
    uint32_t n_samples, double lambda,
    const ift_frequency_config_t *freq_config,
    ift_gradient_t *gradient, uint8_t num_params);

/* ---------------------------------------------------------------------------
 * L8: H-infinity Norm Estimation for Robustness
 * ------------------------------------------------------------------------- */

/**
 * ift_estimate_sensitivity_peak: Estimate ||S||_∞ from experiment data.
 *
 * The sensitivity peak Ms = max_ω |S(e^{jω})| is a key robustness
 * metric. Estimating it from experiment data uses:
 *
 *   |S(e^{jω})| = |Y(ω)| / |R(ω)|
 *
 * where Y(ω) and R(ω) are the DFTs of output and reference.
 *
 * Ms < 2.0 is a typical robustness requirement (6 dB gain margin,
 * 30° phase margin).
 */
double ift_estimate_sensitivity_peak(const double *output,
                                      const double *reference,
                                      uint32_t n_samples, double Ts);

/**
 * ift_estimate_complementary_peak: Estimate ||T||_∞ = max_ω |T(e^{jω})|.
 *
 * T = 1 - S = G*C/(1+G*C), estimated from closed-loop data.
 * ||T||_∞ > 1 indicates resonant peaks and potential ringing.
 */
double ift_estimate_complementary_peak(const double *output,
                                        const double *reference,
                                        uint32_t n_samples, double Ts);

/**
 * ift_constrain_robustness: Check and enforce robustness constraints.
 *
 * Rejects parameter updates that would violate:
 *   - Ms ≤ Ms_max (sensitivity peak constraint)
 *   - Mt ≤ Mt_max (complementary sensitivity peak constraint)
 *
 * Returns 1 if constraints satisfied, 0 if update should be rejected.
 */
int ift_constrain_robustness(const ift_param_vector_t *proposed_params,
                              const ift_param_vector_t *current_params,
                              double Ms_current, double Ms_max,
                              double Mt_current, double Mt_max,
                              const ift_frequency_config_t *freq_config);

/* ---------------------------------------------------------------------------
 * L8: Welch Averaging and Spectrum Utilities
 * ------------------------------------------------------------------------- */

/**
 * ift_welch_periodogram: Compute averaged periodogram via Welch's method.
 *
 * Divides signal of length N into K segments of length L with D overlap:
 *   K = floor((N - D) / (L - D))
 *
 * Each segment is windowed (Hann window) and FFT'd. The spectral
 * estimate is the average of all segment periodograms.
 *
 * This reduces variance by ~1/K compared to a single periodogram.
 */
int ift_welch_periodogram(const double *signal, uint32_t n,
                           uint32_t segment_len, uint32_t overlap,
                           double *psd, uint32_t n_psd, double Ts);

/**
 * ift_coherence: Compute magnitude-squared coherence between two signals.
 *
 * C_xy(ω) = |P_xy(ω)|^2 / (P_xx(ω) * P_yy(ω))
 *
 * Coherence ∈ [0,1] measures the linear relationship between signals
 * at each frequency. High coherence at a frequency band indicates
 * reliable gradient information; low coherence suggests noise dominance.
 */
int ift_coherence(const double *x, const double *y, uint32_t n,
                   double *coherence, uint32_t n_freqs, double Ts);

/**
 * ift_window_hann: Apply Hann window to data.
 *
 * w[n] = 0.5 * (1 - cos(2*pi*n/(N-1))),  n = 0..N-1
 */
void ift_window_hann(double *data, uint32_t n);

/**
 * ift_window_hamming: Apply Hamming window.
 *
 * w[n] = 0.54 - 0.46 * cos(2*pi*n/(N-1))
 */
void ift_window_hamming(double *data, uint32_t n);

#ifdef __cplusplus
}
#endif

#endif /* IFT_FREQUENCY_H */
