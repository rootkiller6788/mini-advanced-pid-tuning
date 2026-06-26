#ifndef RELAY_FEEDBACK_CORE_H
#define RELAY_FEEDBACK_CORE_H

/**
 * @file    relay_feedback_core.h
 * @brief   Relay Feedback Core Definitions L1/L2/L3
 *
 * Defines fundamental data structures for the relay feedback auto-tuning
 * method by Astrom and Hagglund (1984). The relay feedback experiment
 * replaces the PID controller with a relay element, inducing a stable
 * limit cycle oscillation from which ultimate gain Ku and ultimate
 * period Pu are estimated.
 *
 * Knowledge Mapping:
 *   L1 (Definitions):    Relay element, Ku, Pu, limit cycle, hysteresis
 *   L2 (Core Concepts):  Relay feedback loop, symmetric/asymmetric relay,
 *                         limit cycle detection
 *   L3 (Structures):     Discrete-time relay, zero-crossing, peak detection
 *   L4 (Standards):      Astrom-Hagglund 1984/1995, Ziegler-Nichols 1942
 *
 * References:
 *   Astrom & Hagglund, Automatica, 1984.
 *   Astrom & Hagglund, PID Controllers, 2nd Ed., ISA, 1995.
 *   Ziegler & Nichols, Trans. ASME, 1942.
 */

#include <stdint.h>
#include <stdbool.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1  Relay Element Types
 * ========================================================================= */

typedef enum {
    RELAY_TYPE_IDEAL_SYMMETRIC    = 0,
    RELAY_TYPE_HYSTERESIS_SYMM    = 1,
    RELAY_TYPE_IDEAL_ASYMMETRIC   = 2,
    RELAY_TYPE_HYSTERESIS_ASYMM   = 3,
    RELAY_TYPE_ADAPTIVE_GAIN      = 4,
    RELAY_TYPE_TIME_VARYING       = 5
} relay_type_t;

/* =========================================================================
 * L1  Auto-Tuning Experiment States
 * ========================================================================= */

typedef enum {
    AUTOTUNE_STATE_IDLE                = 0,
    AUTOTUNE_STATE_ARMED               = 1,
    AUTOTUNE_STATE_RELAY_ON            = 2,
    AUTOTUNE_STATE_OSCILLATION_DETECT  = 3,
    AUTOTUNE_STATE_PARAMETER_ESTIMATE  = 4,
    AUTOTUNE_STATE_PID_SWITCH          = 5,
    AUTOTUNE_STATE_BUMPLESS_TRANSFER   = 6,
    AUTOTUNE_STATE_COMPLETE            = 7,
    AUTOTUNE_STATE_ABORT_TIMEOUT       = 8,
    AUTOTUNE_STATE_ABORT_AMPLITUDE     = 9,
    AUTOTUNE_STATE_ABORT_NONLINEAR     = 10,
    AUTOTUNE_STATE_ABORT_NOISE         = 11
} autotune_state_t;

/* =========================================================================
 * L1  PID Controller Forms
 * ========================================================================= */

typedef enum {
    PID_FORM_IDEAL_PARALLEL    = 0,
    PID_FORM_IDEAL_SERIES      = 1,
    PID_FORM_ISA_STANDARD      = 2,
    PID_FORM_ACADEMIC_PARALLEL = 3
} pid_form_t;

/* =========================================================================
 * L1  Process Model Structures
 * ========================================================================= */

typedef struct {
    double K;
    double T;
    double L;
} fopdt_model_t;

typedef struct {
    double K;
    double T1;
    double T2;
    double L;
} sopdt_model_t;

typedef struct {
    double Kv;
    double L;
} ipdt_model_t;

/* =========================================================================
 * L2  Limit Cycle Detection Parameters
 * ========================================================================= */

typedef struct {
    uint32_t min_cycles;
    uint32_t max_cycles;
    double   period_tol;
    double   amplitude_tol;
    double   waveform_symmetry_min;
    double   waveform_symmetry_max;
} limit_cycle_config_t;

/* =========================================================================
 * L2  Relay Configuration
 * ========================================================================= */

typedef struct {
    relay_type_t  type;
    double        relay_amplitude;
    double        hysteresis_band;
    double        sample_period;
    double        max_duration;
    double        max_amplitude;
    double        min_amplitude;
    limit_cycle_config_t lc_config;
} relay_config_t;

/* =========================================================================
 * L1  Relay Experiment Results: Ku, Pu
 * ========================================================================= */

typedef struct {
    double   ultimate_gain;
    double   ultimate_period;
    double   oscillation_amplitude;
    double   oscillation_freq;
    uint32_t cycles_detected;
    double   cycle_period_std;
    double   cycle_amplitude_std;
    double   measurement_snr;
    bool     valid;
} relay_result_t;

/* =========================================================================
 * L1  Real-Time Data Buffer
 * ========================================================================= */

#define RELAY_BUFFER_SIZE 4096

typedef struct {
    double   timestamp;
    double   setpoint;
    double   process_variable;
    double   control_output;
    double   error;
} relay_data_point_t;

typedef struct {
    relay_data_point_t data[RELAY_BUFFER_SIZE];
    uint32_t           head;
    uint32_t           count;
    double             start_time;
    double             elapsed;
} relay_data_buffer_t;

/* =========================================================================
 * L2  The Core Relay Feedback Structure
 * ========================================================================= */

typedef struct {
    char       tag[32];
    char       description[128];

    relay_config_t    config;
    pid_form_t        pid_form;

    autotune_state_t  state;
    uint32_t          iteration;

    double   relay_output;
    double   relay_prev_output;
    double   prev_error;
    double   prev_pv;
    double   bias_pv;
    double   setpoint_ref;

    double   peak_high;
    double   peak_low;
    double   trough_high;
    double   trough_low;
    double   cycle_start_time;
    uint32_t cycle_count;
    double   last_period;
    double   last_amplitude;

    double   period_history[16];
    double   amplitude_history[16];
    uint32_t history_index;
    uint32_t history_count;
    double   period_mean;
    double   amplitude_mean;

    relay_data_buffer_t log;

    relay_result_t  results;

    bool     abort_flag;
    double   pv_min;
    double   pv_max;
    double   co_min;
    double   co_max;

    uint32_t diag_switch_count;
    uint32_t diag_peak_count;
    uint32_t diag_noise_spikes;
} relay_autotuner_t;

/* =========================================================================
 * L3  Core API Declarations
 * ========================================================================= */

void relay_autotuner_init(relay_autotuner_t *rt, const char *tag);

bool relay_autotuner_configure(relay_autotuner_t *rt,
                               relay_type_t type,
                               double relay_amplitude,
                               double hysteresis_band,
                               double sample_period,
                               double max_duration,
                               double max_amplitude,
                               double min_amplitude);

void relay_autotuner_start(relay_autotuner_t *rt, double setpoint);

void relay_autotuner_step(relay_autotuner_t *rt,
                          double pv,
                          double dt,
                          double *co,
                          bool *tuning_done);

void relay_autotuner_abort(relay_autotuner_t *rt);

autotune_state_t relay_autotuner_get_state(const relay_autotuner_t *rt);

void relay_autotuner_get_results(const relay_autotuner_t *rt,
                                 relay_result_t *results);

double relay_autotuner_get_progress(const relay_autotuner_t *rt);

void relay_autotuner_diagnostics(const relay_autotuner_t *rt,
                                 char *buffer, size_t bufsize);

double relay_output_compute(double error, double prev_error,
                            double prev_output, double amplitude,
                            double hysteresis, relay_type_t relay_type);

double relay_describing_function_gain(double relay_amplitude,
                                      double oscillation_amplitude,
                                      double hysteresis_band);

bool relay_is_valid_limit_cycle(const relay_autotuner_t *rt);

/* =========================================================================
 * L2  Process model simulation utilities
 * ========================================================================= */

/**
 * Simulate a FOPDT process response to a step input.
 * y(t) = K * (1 - exp(-(t-L)/T)) for t >= L, 0 otherwise.
 * Complexity: O(1)
 */
double fopdt_step_response(const fopdt_model_t *model, double t, double u);

/**
 * Compute FOPDT output using discrete-time difference equation.
 * Uses exact discretisation via zero-order hold: y(0) = 0:
 *   a = exp(-Ts/T), b = K*(1-a), y[k] = a*y[k-1] + b*u[k-L/Ts]
 * Complexity: O(1)
 */
double fopdt_discrete_step(fopdt_model_t *model, double *y_prev,
                           double u, double u_delayed, double Ts);

/**
 * Simulate a SOPDT process response to a step input.
 * Uses two cascaded first-order systems with dead time.
 * Complexity: O(1)
 */
double sopdt_step_response(const sopdt_model_t *model, double t, double u);

/**
 * Simulate an IPDT (integrating) process.
 * y(t) = Kv * integral(u(t-L) dt), i.e. dy/dt = Kv * u(t-L).
 * Complexity: O(1)
 */
double ipdt_step_response(const ipdt_model_t *model, double t,
                          double u, double y0);

/**
 * Estimate FOPDT parameters from step response data (area method).
 * Reference: Astrom & Hagglund 1995, Section 2.7
 * Complexity: O(n) where n = number of data points
 */
bool fopdt_estimate_from_step(const double *t, const double *y,
                              size_t n, double u_step, fopdt_model_t *model);

#ifdef __cplusplus
}
#endif

#endif /* RELAY_FEEDBACK_CORE_H */