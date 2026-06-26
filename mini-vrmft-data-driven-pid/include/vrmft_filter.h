/**
 * =============================================================================
 * mini-vrmft-data-driven-pid -- VRFT Filter Design
 * =============================================================================
 *
 * Reference:
 *   Campi, Lecchini, Savaresi (2002), Automatica 38(8), 1337-1346.
 *
 * The pre-filter L(z) is crucial for VRFT performance.  Without filtering,
 * the VRFT criterion:
 *
 *   J(θ) = Σ || u(t) - C(θ,q) * (T_d^{-1}(q)*y(t) - y(t)) ||²
 *
 * is a biased approximation of the model-reference criterion:
 *
 *   J_MR(θ) = Σ || (T_d(q) - T(θ,q)) * r(t) ||²
 *
 * The L-filter reduces this bias by shaping the frequency content.
 *
 * L4: The optimal L-filter is |L(e^{jω})|² = |T_d(e^{jω})|² * Φ_u(ω) / Φ_r(ω)
 *     where Φ_u and Φ_r are the input and reference spectra.
 *
 * =============================================================================
 */

#ifndef VRMFT_FILTER_H
#define VRMFT_FILTER_H

#include "vrmft.h"

#ifdef __cplusplus
extern "C" {
#endif

/* --------------------------------------------------------------------------
 * L3: Filter Types and Structures
 * -------------------------------------------------------------------------- */

/**
 * Discrete-time transfer function representation.
 *
 *   H(z) = (b0 + b1*z^{-1} + ... + bm*z^{-m})
 *        / (1  + a1*z^{-1} + ... + an*z^{-n})
 */
typedef struct {
    double *b;         /**< Numerator coefficients   [m+1], b[0] = b0 */
    double *a;         /**< Denominator coefficients [n+1], a[0] = 1  */
    int     m;         /**< Numerator order                           */
    int     n;         /**< Denominator order                         */
} VRMFTDiscreteTF;

/**
 * Continuous-time transfer function representation.
 *
 *   H(s) = (b0*s^m + ... + bm) / (s^n + a1*s^{n-1} + ... + an)
 */
typedef struct {
    double *num;       /**< Numerator coefficients   [m+1] */
    double *den;       /**< Denominator coefficients [n+1] */
    int     m;         /**< Numerator order                  */
    int     n;         /**< Denominator order                */
} VRMFTContinuousTF;

/**
 * Second-order Butterworth filter section.
 *
 *   H(s) = omega_n^2 / (s^2 + sqrt(2)*omega_n*s + omega_n^2)
 *
 * Bilinear transform discretization:
 *   s = (2/Ts) * (1 - z^{-1}) / (1 + z^{-1})
 */
typedef struct {
    double omega_n;    /**< Natural frequency (rad/s)      */
    double zeta;       /**< Damping ratio (Butterworth=0.707) */
    double Ts;         /**< Sampling time (s)              */
    double a1, a2;     /**< Denominator: 1 + a1*z^{-1} + a2*z^{-2} */
    double b0, b1, b2; /**< Numerator:   b0 + b1*z^{-1} + b2*z^{-2} */
} VRMFTButterworth2;

/**
 * State-space representation of a SISO filter.
 *
 *   x(t+1) = A * x(t) + B * u(t)
 *   y(t)   = C * x(t) + D * u(t)
 *
 * Controllable canonical form for:
 *   y(t) + a1*y(t-1) + ... + an*y(t-n) = b0*u(t) + ... + bm*u(t-m)
 */
typedef struct {
    double *A;         /**< State matrix     [n x n], row-major */
    double *B;         /**< Input matrix      [n x 1]            */
    double *C;         /**< Output matrix     [1 x n]            */
    double  D;         /**< Feedthrough scalar                   */
    double *x;         /**< Current state     [n]                */
    int     n;         /**< State dimension (= filter order)     */
} VRMFTStateSpaceFilter;

/* --------------------------------------------------------------------------
 * L5: Filter Design Algorithms
 * -------------------------------------------------------------------------- */

/*
 * Design the VRFT L-filter.
 *
 * The L-filter approximates the ideal frequency weighting:
 *   |L(e^{jω})|² ≈ |T_d(e^{jω})|²
 *
 * Implementation: 2nd-order low-pass filter with bandwidth alpha.
 *   L(z) = ((1 - alpha) / (1 - alpha * z^{-1}))^2
 *
 * where alpha = exp(-Ts / tau_L) and tau_L = tau_d / 3.
 *
 * This is a double exponentially-weighted moving average (double EWMA),
 * which provides a smooth low-pass characteristic with -40 dB/decade roll-off.
 *
 * @param alpha   Smoothing factor, 0..1 (closer to 1 = narrower bandwidth)
 * @param filter  [out] Discrete transfer function (order 2)
 * @return 0 on success.
 *
 * Complexity: O(1)
 */
int vrmft_filter_design_L(double alpha, VRMFTDiscreteTF *filter);

/*
 * Design the VRFT C-filter (controller-dependent filter).
 *
 * The C-filter uses the controller structure to shape the identification:
 *   F(z) = C(theta_0, z) * T_d(z)
 *
 * where theta_0 is an initial controller estimate.  This filter
 * theoretically achieves optimal weighting for the VRFT criterion.
 *
 * @param theta0  Initial controller parameters [Kp, Ki, Kd]
 * @param Ts      Sampling time
 * @param tau_d   Desired closed-loop time constant
 * @param filter  [out] Resulting filter transfer function
 * @return 0 on success.
 */
int vrmft_filter_design_C(const double *theta0, double Ts, double tau_d,
                          VRMFTDiscreteTF *filter);

/*
 * Discretize a continuous-time transfer function via bilinear (Tustin) transform.
 *
 *   s = (2/Ts) * (z - 1) / (z + 1)
 *
 * Maps the entire left-half s-plane into the unit circle in the z-plane,
 * preserving stability and providing a good frequency-domain match
 * for frequencies well below the Nyquist frequency.
 *
 * @param ct      Continuous-time transfer function H(s)
 * @param Ts      Sampling time (s)
 * @param dt      [out] Discrete-time transfer function H(z)
 * @return 0 on success.
 *
 * Complexity: O(n^2) for order n
 */
int vrmft_filter_bilinear(const VRMFTContinuousTF *ct, double Ts,
                          VRMFTDiscreteTF *dt);

/*
 * Design a Butterworth low-pass filter of specified order.
 *
 * The Butterworth filter has maximally flat magnitude response in the
 * passband and monotonic roll-off in the stopband.
 *
 * |H(jω)|² = 1 / (1 + (ω/ω_c)^{2n})
 *
 * @param order  Filter order (1..8)
 * @param fc     Cutoff frequency (Hz)
 * @param Ts     Sampling time (s)
 * @param filter [out] Discretized Butterworth filter
 * @return 0 on success, -1 if order unsupported.
 *
 * The design uses the bilinear transform with pre-warping:
 *   ω_c = (2/Ts) * tan(π * fc * Ts)
 */
int vrmft_filter_butterworth(int order, double fc, double Ts,
                             VRMFTDiscreteTF *filter);

/* --------------------------------------------------------------------------
 * L5: Filter Application and Analysis
 * -------------------------------------------------------------------------- */

/*
 * Apply a discrete-time filter to a signal (zero initial conditions).
 *
 *   y(t) = (b0*u(t) + ... + bm*u(t-m) - a1*y(t-1) - ... - an*y(t-n)) / a0
 *
 * @param tf      Filter transfer function H(z) = B(z)/A(z), a0 must be 1
 * @param u       Input signal [N]
 * @param N       Signal length
 * @param y       [out] Filtered output [N], caller-allocated
 * @return 0 on success, -1 if a0 is not 1.
 */
int vrmft_filter_apply(const VRMFTDiscreteTF *tf,
                       const double *u, size_t N,
                       double *y);

/*
 * Apply a Butterworth filter to a signal using state-space form.
 *
 * State-space filtering is numerically more stable for higher-order filters.
 *
 * @param bw      Butterworth filter (pre-initialized)
 * @param u       Input signal [N]
 * @param N       Signal length
 * @param y       [out] Filtered output [N]
 */
void vrmft_filter_apply_butterworth(const VRMFTButterworth2 *bw,
                                    const double *u, size_t N,
                                    double *y);

/*
 * Initialize a state-space filter in controllable canonical form.
 *
 * The transfer function:
 *   H(z) = (b0 + b1*z^{-1} + ... + bn*z^{-n}) / (1 + a1*z^{-1} + ... + an*z^{-n})
 *
 * is converted to state-space:
 *   A = [[-a1, -a2, ..., -an], [1,0,...,0], [0,1,...,0], ...]
 *   B = [1, 0, ..., 0]^T
 *   C = [b1-a1*b0, b2-a2*b0, ..., bn-an*b0]
 *   D = b0
 *
 * @param tf      Transfer function (a0 must be 1)
 * @param ss      [out] Initialized state-space filter
 * @return 0 on success.
 */
int vrmft_filter_to_state_space(const VRMFTDiscreteTF *tf,
                                VRMFTStateSpaceFilter *ss);

/*
 * Single-step state-space filter update.
 *
 *   x(t+1) = A * x(t) + B * u(t)
 *   y(t)   = C * x(t) + D * u(t)
 *
 * @param ss   State-space filter (state updated in-place)
 * @param u    Current input sample
 * @return     Current filtered output
 *
 * Complexity: O(n^2) per call.
 */
double vrmft_filter_step_ss(VRMFTStateSpaceFilter *ss, double u);

/*
 * Identify a low-order model from I/O data using the instrumental variable
 * (IV) method and apply the associated optimal pre-filter.
 *
 * The pre-filter is computed as:
 *   L(z) = T_d(z) * (1 - T_d(z))
 *
 * which approximates the optimal VRFT weighting.
 *
 * @param data   I/O dataset
 * @param config VRFT configuration (for tau_d)
 * @param filter [out] Optimal pre-filter
 * @return 0 on success.
 */
int vrmft_filter_design_optimal(const VRMFTDataset *data,
                                const VRMFTConfig  *config,
                                VRMFTDiscreteTF *filter);

/*
 * Compute the frequency response of a discrete-time filter at a given
 * normalized frequency (radians/sample).
 *
 *   H(e^{jω}) = B(e^{jω}) / A(e^{jω})
 *
 * @param tf     Discrete-time transfer function
 * @param omega  Frequency in rad/sample (0 to π)
 * @param mag    [out] Magnitude |H(e^{jω})|
 * @param phase  [out] Phase angle in radians
 */
void vrmft_filter_freq_response(const VRMFTDiscreteTF *tf,
                                double omega,
                                double *mag, double *phase);

/*
 * Compute the group delay of a discrete-time filter at frequency omega.
 *
 * Group delay τ_g(ω) = -dφ(ω)/dω, approximated by central difference.
 *
 * @param tf     Discrete-time TF
 * @param omega  Frequency in rad/sample
 * @return Group delay in samples.
 */
double vrmft_filter_group_delay(const VRMFTDiscreteTF *tf, double omega);

/*
 * Free internal storage of a discrete-time transfer function.
 */
void vrmft_filter_tf_free(VRMFTDiscreteTF *tf);

/*
 * Free internal storage of a continuous-time transfer function.
 */
void vrmft_filter_ct_free(VRMFTContinuousTF *tf);

/*
 * Free internal storage of a state-space filter.
 */
void vrmft_filter_ss_free(VRMFTStateSpaceFilter *ss);

#ifdef __cplusplus
}
#endif

#endif /* VRMFT_FILTER_H */