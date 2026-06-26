/**
 * @file ift_experiment.h
 * @brief IFT Experiment Design — Signal Generation and Data Collection
 *
 * Module: mini-iterative-feedback-tuning
 * Knowledge Coverage: L2 Core Concepts, L3 Engineering Structures, L5 Algorithms
 *
 * The IFT gradient estimation requires two closed-loop experiments:
 *
 * Experiment 1 (Normal): Apply reference r(t) to the closed-loop system.
 *   → Record output y^(1)(t) and control input u^(1)(t)
 *
 * Experiment 2 (Gradient): Apply special reference r_g(t) for each parameter.
 *   r_g(t) = F_j(z) * y^(1)(t) where F_j(z) = (1/C(z,rho)) * (dC/drho_j)
 *
 * For the gradient experiment, the reference is the output of the first
 * experiment filtered through the inverse controller times sensitivity.
 *
 * For PID, the gradient references are:
 *   r_Kp(t) = (1/C) * y^(1)(t)     (from dC/dKp = 1)
 *   r_Ki(t) = (1/C * 1/s) * y^(1)(t)   (from dC/dKi = 1/s, high-pass filtered)
 *   r_Kd(t) = (1/C * s) * y^(1)(t) (from dC/dKd = s, low-pass filtered)
 *
 * The unbiased gradient estimate is then:
 *   est_grad_J_j = (1/N) * sum_t[ L_y * y^(1)(t) * y_j^(2)(t)
 *                                + lambda * L_u * u^(1)(t) * u_j^(2)(t) ]
 *
 * where y_j^(2) and u_j^(2) are from the gradient experiment for parameter j.
 *
 * Reference:
 *   Hjalmarsson, "Efficient tuning of linear controllers using iterative
 *   feedback tuning," Automatica, vol. 38, 2002.
 */

#ifndef IFT_EXPERIMENT_H
#define IFT_EXPERIMENT_H

#include "ift_core.h"
#include "ift_controller.h"
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L2: Experiment Data Structures
 * ------------------------------------------------------------------------- */

/**
 * Single experiment trial result — holds one run's signals.
 */
typedef struct {
    double *output;               /**< Plant output y(t) */
    double *input;                /**< Control signal u(t) */
    double *reference;            /**< Reference trajectory r(t) */
    double *error;                /**< Tracking error e(t) = r(t) - y(t) */
    uint32_t n_samples;           /**< Number of samples */
    double sample_time;           /**< Sampling time in seconds */
    double output_variance;       /**< Sample variance of output */
    double input_variance;        /**< Sample variance of control */
    double output_mean;           /**< DC component of output */
    double input_mean;            /**< DC component of control */
} ift_experiment_t;

/**
 * IFT experiment set: one normal + one gradient experiment per parameter.
 */
typedef struct {
    ift_experiment_t normal;      /**< Experiment 1: standard closed-loop */

    /* Gradient experiments: one per controller parameter */
    ift_experiment_t gradient[IFT_MAX_PARAMETERS];
    uint8_t num_gradient;         /**< = num_params in controller */

    /* Workspace for experiment processing */
    double *workspace;
    uint32_t workspace_size;
} ift_experiment_set_t;

/* ---------------------------------------------------------------------------
 * L2: Reference Signal Generators
 * ------------------------------------------------------------------------- */

/**
 * Pre-defined reference signal types for IFT experiments.
 *
 * The reference must be persistently exciting of sufficient order
 * to ensure the gradient estimate is informative.
 */
typedef enum {
    IFT_REF_STEP = 0,             /**< Step: 0→1 at t = T_start */
    IFT_REF_PRBS = 1,             /**< Pseudo-Random Binary Sequence */
    IFT_REF_SINE = 2,             /**< Sum of sinusoids (multi-sine) */
    IFT_REF_CHIRP = 3,            /**< Frequency sweep */
    IFT_REF_RAMP = 4,             /**< Ramp signal */
    IFT_REF_CUSTOM = 5            /**< User-provided reference */
} ift_reference_type_t;

/**
 * Reference signal configuration.
 */
typedef struct {
    ift_reference_type_t type;
    double amplitude;             /**< Signal amplitude */
    double offset;                /**< DC offset */
    double frequency_hz;          /**< For sine: fundamental frequency */
    uint8_t num_harmonics;        /**< For multi-sine: number of harmonics */
    double chirp_f0_hz;           /**< For chirp: start frequency */
    double chirp_f1_hz;           /**< For chirp: end frequency */
    uint32_t prbs_register_length;/**< For PRBS: shift register length */
    double prbs_clock_div;        /**< For PRBS: clock divider */
    double step_time;             /**< For step: transition time */
    uint32_t seed;                /**< For PRBS: random seed */
} ift_reference_config_t;

/* ---------------------------------------------------------------------------
 * L3: Experiment Design and Execution
 * ------------------------------------------------------------------------- */

/**
 * ift_reference_generate: Generate reference signal vector.
 *
 * Supports multiple signal types, each designed to provide
 * sufficiently rich excitation for gradient estimation:
 *
 * - PRBS: Pseudo-random binary sequence with flat spectrum
 *   up to ~0.44/clock_period Hz. Good for general identification.
 *   Shift register length N → period = 2^N - 1 samples.
 *
 * - Multi-sine: Sum of sinusoids at harmonic frequencies.
 *   r(t) = A * sum_{k=1}^{H} sin(2*pi*f0*k*t)
 *   Excellent for frequency-domain IFT (Schroeder phase).
 *
 * - Chirp: Linear frequency sweep for uniform spectrum.
 *   r(t) = A * sin(2*pi * (f0 + (f1-f0)*t/(2*T)) * t)
 */
int ift_reference_generate(double *reference, uint32_t n_samples,
                            double Ts, const ift_reference_config_t *config);

/**
 * ift_experiment_allocate: Allocate buffers for an experiment structure.
 *
 * @param exp      Experiment structure to allocate
 * @param n_samples Number of samples to allocate
 * @return 0 on success, -1 on failure
 */
int ift_experiment_allocate(ift_experiment_t *exp, uint32_t n_samples);

/**
 * ift_experiment_free: Free allocated experiment buffers.
 */
void ift_experiment_free(ift_experiment_t *exp);

/**
 * ift_experiment_set_allocate: Allocate a complete experiment set.
 *
 * Allocates normal experiment + num_params gradient experiments,
 * each with n_samples data points.
 */
int ift_experiment_set_allocate(ift_experiment_set_t *exp_set,
                                 uint32_t n_samples, uint8_t num_params);

/**
 * ift_experiment_set_free: Free all experiment buffers in a set.
 */
void ift_experiment_set_free(ift_experiment_set_t *exp_set);

/* ---------------------------------------------------------------------------
 * L5: Experiment Execution Functions
 * ------------------------------------------------------------------------- */

/**
 * ift_run_normal_experiment: Execute the normal closed-loop experiment.
 *
 * Procedure:
 *   1. Generate reference r(t) using the provided config
 *   2. For each time step t = 0..N-1:
 *      a. Compute control u(t) = C(z, rho) * (r(t) - y(t-1))
 *      b. Apply u(t) to plant → measure y(t) via callback
 *      c. Store u(t), y(t), e(t)
 *   3. Compute signal statistics
 *
 * This is the core of IFT experiment #1.
 */
int ift_run_normal_experiment(ift_experiment_t *exp,
                               const ift_reference_config_t *ref_config,
                               ift_pid_controller_t *controller,
                               ift_plant_callback_t plant_cb,
                               void *user_data);

/**
 * ift_run_gradient_experiment: Execute gradient experiment for one parameter.
 *
 * The gradient reference is:
 *   r_g(t) = filter * y_normal(t)
 *
 * where filter = (1/C(rho)) * (dC/drho_j) applied to the normal experiment's
 * output signal y^(1)(t).
 *
 * For the j-th PID parameter, the sensitivity filter F_j is:
 *   - F_Kp = 1/C          → r_Kp = C^{-1} * y^(1)
 *   - F_Ki = 1/(C*s)      → r_Ki ≈ C^{-1} * (Ts * cumsum(y^(1)))
 *   - F_Kd = s/C           → r_Kd ≈ C^{-1} * diff(y^(1))/Ts
 *
 * The gradient reference excites the closed-loop sensitivity function
 * to generate the signals needed for unbiased gradient estimation.
 */
int ift_run_gradient_experiment(ift_experiment_t *exp,
                                 const double *y_normal,
                                 ift_pid_controller_t *controller,
                                 uint8_t param_index,
                                 ift_plant_callback_t plant_cb,
                                 void *user_data);

/**
 * ift_compute_experiment_statistics: Compute signal statistics.
 *
 * Computes mean, variance, and min/max for experiment signals.
 */
void ift_compute_experiment_statistics(ift_experiment_t *exp);

/* ---------------------------------------------------------------------------
 * L5: Gradient Experiment Signal Generation
 * ------------------------------------------------------------------------- */

/**
 * ift_generate_gradient_reference: Create special reference for gradient exp.
 *
 * This implements the core IFT filtering operation:
 *   r_grad(t) = (1/C(z,rho)) * (dC/d(rho_j)) * y_normal(t)
 *
 * For PID with parallel form C = Kp + Ki/s + Kd*s:
 *
 *   dC/dKp = 1        → r_Kp = C^{-1} * y_normal
 *   dC/dKi = 1/s      → r_Ki = C^{-1} * (integrated y_normal)
 *   dC/dKd = s        → r_Kd = C^{-1} * (differentiated y_normal)
 *
 * The inverse controller C^{-1} is implemented as a filter applied
 * to the modified y^(1) signal. This avoids direct inverse dynamics
 * by using the fact that C^{-1} is applied to a signal already
 * filtered through the plant in closed loop.
 *
 * @param y_normal          [in]  Output from normal experiment y^(1)
 * @param gradient_ref      [out] Computed gradient reference r_g(t)
 * @param controller        [in]  Current controller C(z, rho)
 * @param param_index       [in]  Which parameter's sensitivity to use
 * @param n_samples         [in]  Number of samples
 * @return 0 on success, -1 on failure
 */
int ift_generate_gradient_reference(const double *y_normal,
                                     double *gradient_ref,
                                     ift_pid_controller_t *controller,
                                     uint8_t param_index,
                                     uint32_t n_samples);

/**
 * ift_generate_gradient_reference_extended: Extended gradient reference.
 *
 * For Hjalmarsson's extended IFT with user-specified filter L(z):
 *   r_grad(t) = F_j(z) * L(z) * y_normal(t)
 *
 * where L(z) is a user-chosen filter for variance reduction.
 * Typical choice: L(z) is a low-pass filter with cutoff near the
 * closed-loop bandwidth, reducing high-frequency noise amplification
 * in the gradient estimate.
 */
int ift_generate_gradient_reference_extended(
    const double *y_normal, double *gradient_ref,
    ift_pid_controller_t *controller, uint8_t param_index,
    const double *filter_L_num, const double *filter_L_den,
    uint32_t filter_order, uint32_t n_samples);

/* ---------------------------------------------------------------------------
 * L2: Experiment Validation
 * ------------------------------------------------------------------------- */

/**
 * ift_validate_experiment: Check experiment quality.
 *
 * Verifies:
 *   1. Signals are finite (no NaN or Inf)
 *   2. Output variance is sufficient for gradient estimation
 *   3. Control effort is within actuator limits
 *   4. No sustained saturation
 *
 * Returns 0 for valid experiment, error code otherwise.
 */
int ift_validate_experiment(const ift_experiment_t *exp,
                             double input_min, double input_max);

/**
 * ift_check_excitation: Verify reference signal is persistently exciting.
 *
 * Uses the sample autocorrelation function to verify sufficient
 * excitation for the given number of parameters.
 *
 * Persistence of excitation order must be ≥ num_params for
 * consistent gradient estimation.
 */
int ift_check_excitation(const double *reference, uint32_t n_samples,
                          uint8_t num_params, double *pe_threshold);

#ifdef __cplusplus
}
#endif

#endif /* IFT_EXPERIMENT_H */
