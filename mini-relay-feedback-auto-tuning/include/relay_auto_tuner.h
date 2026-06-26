#ifndef RELAY_AUTO_TUNER_H
#define RELAY_AUTO_TUNER_H

/**
 * @file    relay_auto_tuner.h
 * @brief   Complete Relay Auto-Tuner State Machine L3/L5/L6
 *
 * Implements the full auto-tuning procedure as a state machine.
 * Combines the relay feedback experiment, limit cycle detection,
 * parameter estimation, and PID switching into a single automated
 * sequence.
 *
 * Knowledge Mapping:
 *   L3 (Structures):  State machine design, discrete-time sequencing,
 *                      bumpless transfer, tracking mode
 *   L5 (Algorithms):  Auto-tuning procedure, sequential switching logic,
 *                      safety monitoring, abort conditions
 *   L6 (Problems):    PID auto-tuning for unknown processes,
 *                      noise-robust identification, constraint handling
 *
 * References:
 *   Astrom & Hagglund, "Automatic Tuning of PID Controllers", ISA, 1988.
 *   Hang, Astrom & Ho, " Relay auto-tuning in the presence of static
 *     load disturbance", Automatica, 1993.
 *   Yu, "Autotuning of PID Controllers", Springer, 2nd Ed., 2006.
 */

#include <stdbool.h>
#include <stddef.h>
#include "relay_feedback_core.h"
#include "relay_pid_tuning_rules.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L3  Auto-Tuner Configuration (Extended)
 * ========================================================================= */

typedef struct {
    relay_config_t relay_cfg;
    tuning_rule_t  pid_tuning_rule;
    pid_form_t     pid_form;
    double         setpoint;
    double         initial_manual_output;
    double         output_max;
    double         output_min;
    double         pv_high_limit;
    double         pv_low_limit;
    double         pv_rate_limit;
    bool           enable_bumpless_transfer;
    double         bumpless_transfer_time;
    double         noise_filter_alpha;
    bool           enable_noise_spike_filter;
    bool           enable_adaptive_amplitude;
    double         adaptive_target_amplitude;
    bool           log_data;
} autotuner_config_t;

/* =========================================================================
 * L3  Auto-Tuner Runtime Structure
 * ========================================================================= */

typedef struct {
    relay_autotuner_t relay;
    autotuner_config_t cfg;
    pid_params_t       pid_params;
    pid_params_t       pid_backup;
    bool               pid_params_valid;
    double             filtered_pv;
    double             current_setpoint;
    double             pv_rate;
    double             prev_pv_for_rate;
    uint32_t           step_counter;
    uint32_t           stable_counter;
    double             bumpless_progress;
    double             bumpless_alpha;
    bool               tuning_complete;
    uint32_t           abort_code;
    char               abort_message[256];
    double             start_wall_time;
} autotuner_full_t;

/* =========================================================================
 * L3  Core Auto-Tuner API
 * ========================================================================= */

void autotuner_init(autotuner_full_t *at, const char *tag);

bool autotuner_configure(autotuner_full_t *at,
                         const autotuner_config_t *cfg);

void autotuner_start(autotuner_full_t *at);

/**
 * Execute one step of the auto-tuning state machine.
 *
 * @param at            Auto-tuner state
 * @param pv            Current process variable
 * @param dt            Time step (seconds)
 * @param co            [out] Control output for the process
 * @param auto_mode     [out] true = PID in auto, false = relay/manual mode
 *
 * Returns: true if auto-tuning completed successfully, false if still running.
 * Complexity: O(1)
 */
bool autotuner_step(autotuner_full_t *at, double pv, double dt,
                    double *co, bool *auto_mode);

void autotuner_abort(autotuner_full_t *at);

bool autotuner_is_complete(const autotuner_full_t *at);

bool autotuner_is_aborted(const autotuner_full_t *at);

autotune_state_t autotuner_get_state(const autotuner_full_t *at);

void autotuner_get_pid_params(const autotuner_full_t *at,
                              pid_params_t *params, bool *valid);

double autotuner_get_progress(const autotuner_full_t *at);

/* =========================================================================
 * L5  Extended Algorithm: Noise-Robust Identification
 * ========================================================================= */

/**
 * Estimate Ku and Pu using a noise-robust method when the measurement
 * contains significant noise. Uses autocorrelation to identify the
 * dominant oscillation period and amplitude.
 *
 * This is important for industrial applications where sensor noise
 * (e.g., thermocouple noise, flow turbulence) can mask the limit cycle.
 *
 * Reference: Hang, Astrom & Ho, Automatica 1993
 * Complexity: O(N) where N = buffer_size
 */
bool autotuner_noise_robust_identify(const relay_data_point_t *data,
                                     uint32_t count,
                                     relay_result_t *results,
                                     double relay_amplitude,
                                     double hysteresis_band);

/**
 * Apply a spike filter to remove isolated noise spikes from PV signal.
 * A spike is detected when |PV[k] - PV[k-1]| > spike_threshold but
 * |PV[k] - PV[k+1]| < recovery_threshold (isolated, not sustained).
 *
 * Complexity: O(1) per call
 */
double autotuner_spike_filter(double pv_raw, double pv_prev,
                              double spike_threshold,
                              double recovery_threshold);

/**
 * Adaptive relay amplitude adjustment.
 *
 * Too small relay amplitude leads to noise-dominated oscillations;
 * too large may violate process constraints. This function adapts d
 * to achieve a target PV oscillation amplitude a_target:
 *   d_new = d_old * (a_target / a_measured)
 *
 * Reference: Astrom & Hagglund 1995, Section 2.6
 * Complexity: O(1)
 */
double autotuner_adapt_amplitude(double current_d, double measured_a,
                                 double target_a, double d_min, double d_max);

/* =========================================================================
 * L6  Process-Specific Tuning
 *
 * The relay auto-tuner can be configured for specific process types
 * by selecting appropriate relay parameters and tuning rules.
 * ========================================================================= */

/**
 * Configure auto-tuner for a typical temperature loop.
 *
 * Characteristics: Slow (T > 60s), noisy (sigma ~0.5C), typically
 * self-regulating FOPDT. Uses moderate relay amplitude, hysteresis
 * to reject noise, conservative Tyreus-Luyben tuning.
 *
 * Reference: Astrom & Hagglund 1995, Section 8.3 (Temperature Control)
 * Complexity: O(1)
 */
void autotuner_configure_for_temperature(autotuner_full_t *at);

/**
 * Configure auto-tuner for a typical flow control loop.
 *
 * Characteristics: Fast (T < 5s), noisy (sigma ~1-2%), little dead time.
 * Uses small relay amplitude, fast sampling, Z-N tuning.
 *
 * Reference: Blevins et al., "Advanced Control Unleashed", ISA 2003
 * Complexity: O(1)
 */
void autotuner_configure_for_flow(autotuner_full_t *at);

/**
 * Configure auto-tuner for a typical level control loop.
 *
 * Characteristics: Integrating process (no self-regulation),
 * surge tank dynamics. Uses asymmetric relay to identify both
 * integrating gain and dead time. SIMC tuning recommended.
 *
 * Reference: Skogestad, JPC 2003
 * Complexity: O(1)
 */
void autotuner_configure_for_level(autotuner_full_t *at);

/**
 * Configure auto-tuner for a pressure control loop.
 *
 * Characteristics: Fast to moderate dynamics, typically FOPDT with
 * moderate noise. Often interacting with flow loops.
 *
 * Complexity: O(1)
 */
void autotuner_configure_for_pressure(autotuner_full_t *at);

/**
 * Diagnose the auto-tuning experiment quality and provide recommendations.
 *
 * Checks:
 *   - Was the SNR adequate?
 *   - Were enough cycles detected?
 *   - Was the hysteresis appropriate?
 *   - Were constraints violated?
 *
 * Complexity: O(1)
 */
typedef struct {
    bool snr_adequate;
    bool enough_cycles;
    bool hysteresis_ok;
    bool amplitude_ok;
    bool symmetry_ok;
    bool constraints_ok;
    double overall_quality;
    char   recommendation[256];
} autotune_diagnosis_t;

void autotuner_diagnose(const autotuner_full_t *at,
                        autotune_diagnosis_t *diag);

#ifdef __cplusplus
}
#endif

#endif /* RELAY_AUTO_TUNER_H */