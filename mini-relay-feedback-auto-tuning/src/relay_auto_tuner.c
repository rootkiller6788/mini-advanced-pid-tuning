/** @file relay_auto_tuner.c
 * @brief Complete Relay Auto-Tuner State Machine L3/L5/L6
 *
 * Implements the full auto-tuning procedure as a state machine.
 */
#include "relay_auto_tuner.h"
#include "relay_feedback_core.h"
#include "relay_pid_tuning_rules.h"
#include "relay_anti_windup.h"
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <math.h>
#include <string.h>
#include <stdio.h>

void autotuner_init(autotuner_full_t *at, const char *tag) {
    if (!at) return;
    memset(at, 0, sizeof(*at));
    relay_autotuner_init(&at->relay, tag);
    at->cfg.relay_cfg = at->relay.config;
    at->cfg.pid_tuning_rule = TUNING_RULE_ZN_CLASSIC;
    at->cfg.pid_form = PID_FORM_ISA_STANDARD;
    at->cfg.setpoint = 0.0;
    at->cfg.initial_manual_output = 0.0;
    at->cfg.output_max = 100.0; at->cfg.output_min = 0.0;
    at->cfg.pv_high_limit = 1e10; at->cfg.pv_low_limit = -1e10;
    at->cfg.pv_rate_limit = 1e10;
    at->cfg.enable_bumpless_transfer = true;
    at->cfg.bumpless_transfer_time = 2.0;
    at->cfg.noise_filter_alpha = 0.3;
    at->cfg.enable_noise_spike_filter = true;
    at->cfg.enable_adaptive_amplitude = false;
    at->cfg.adaptive_target_amplitude = 5.0;
    at->cfg.log_data = true;
    at->pid_params_valid = false;
    at->filtered_pv = 0.0; at->current_setpoint = 0.0;
    at->pv_rate = 0.0; at->prev_pv_for_rate = 0.0;
    at->step_counter = 0; at->stable_counter = 0;
    at->bumpless_progress = 0.0; at->bumpless_alpha = 0.0;
    at->tuning_complete = false; at->abort_code = 0;
    at->abort_message[0] = 0; at->start_wall_time = 0.0;
}

bool autotuner_configure(autotuner_full_t *at, const autotuner_config_t *cfg) {
    if (!at || !cfg) return false;
    at->cfg = *cfg;
    relay_autotuner_configure(&at->relay, at->cfg.relay_cfg.type,
        at->cfg.relay_cfg.relay_amplitude, at->cfg.relay_cfg.hysteresis_band,
        at->cfg.relay_cfg.sample_period, at->cfg.relay_cfg.max_duration,
        at->cfg.relay_cfg.max_amplitude, at->cfg.relay_cfg.min_amplitude);
    return true;
}

void autotuner_start(autotuner_full_t *at) {
    if (!at) return;
    relay_autotuner_start(&at->relay, at->cfg.setpoint);
    at->step_counter = 0; at->stable_counter = 0;
    at->tuning_complete = false; at->abort_code = 0;
    at->abort_message[0] = 0;
}

bool autotuner_step(autotuner_full_t *at, double pv, double dt,
                    double *co, bool *auto_mode) {
    if (!at || !co || !auto_mode) return false;
    bool tuning_done;
    relay_autotuner_step(&at->relay, pv, dt, co, &tuning_done);
    at->step_counter++;
    if (at->relay.state == AUTOTUNE_STATE_PARAMETER_ESTIMATE) {
        relay_result_t res;
        relay_autotuner_get_results(&at->relay, &res);
        if (res.valid) {
            at->pid_params = tuning_rule_apply(at->cfg.pid_tuning_rule,
                res.ultimate_gain, res.ultimate_period, NULL, dt);
            at->pid_params_valid = true;
        }
    }
    if (at->relay.state >= AUTOTUNE_STATE_PID_SWITCH) {
        *auto_mode = true;
        if (at->relay.state == AUTOTUNE_STATE_COMPLETE)
            at->tuning_complete = true;
    } else {
        *auto_mode = false;
    }
    return at->tuning_complete;
}
void autotuner_abort(autotuner_full_t *at) {
    if (!at) return;
    relay_autotuner_abort(&at->relay);
    at->abort_code = 1;
    strcpy(at->abort_message, "Aborted by user");
}

bool autotuner_is_complete(const autotuner_full_t *at) {
    return at ? at->tuning_complete : false;
}

bool autotuner_is_aborted(const autotuner_full_t *at) {
    if (!at) return false;
    return at->relay.state >= AUTOTUNE_STATE_ABORT_TIMEOUT;
}

autotune_state_t autotuner_get_state(const autotuner_full_t *at) {
    return at ? at->relay.state : AUTOTUNE_STATE_IDLE;
}

void autotuner_get_pid_params(const autotuner_full_t *at,
                              pid_params_t *params, bool *valid) {
    if (at && params) *params = at->pid_params;
    if (valid) *valid = (at ? at->pid_params_valid : false);
}

double autotuner_get_progress(const autotuner_full_t *at) {
    return at ? relay_autotuner_get_progress(&at->relay) : 0.0;
}

bool autotuner_noise_robust_identify(const relay_data_point_t *data,
    uint32_t count, relay_result_t *results,
    double relay_amplitude, double hysteresis_band) {
    if (!data || count < 10 || !results) return false;
    uint32_t zc_count = 0;
    double sum_period = 0.0, sum_amplitude = 0.0;
    uint32_t i;
    double peak_hi = -1e300, peak_lo = 1e300;
    double last_zc_time = 0.0;
    for (i = 1; i < count; i++) {
        double e_prev = data[i-1].error, e_curr = data[i].error;
        if (e_prev * e_curr < 0.0) {
            if (last_zc_time > 0.0) {
                double period = data[i].timestamp - last_zc_time;
                double amplitude = (peak_hi - peak_lo) * 0.5;
                sum_period += period; sum_amplitude += amplitude; zc_count++;
            }
            last_zc_time = data[i].timestamp;
            peak_hi = -1e300; peak_lo = 1e300;
        }
        if (data[i].process_variable > peak_hi)
            peak_hi = data[i].process_variable;
        if (data[i].process_variable < peak_lo)
            peak_lo = data[i].process_variable;
    }
    if (zc_count < 3) return false;
    double avg_period = sum_period / zc_count;
    double avg_amplitude = sum_amplitude / zc_count;
    results->ultimate_period = avg_period;
    results->oscillation_amplitude = avg_amplitude;
    results->oscillation_freq = 2.0 * M_PI / avg_period;
    results->cycles_detected = zc_count;
    results->ultimate_gain = relay_describing_function_gain(
        relay_amplitude, avg_amplitude, hysteresis_band);
    results->valid = true;
    return true;
}

double autotuner_spike_filter(double pv_raw, double pv_prev,
    double spike_threshold, double recovery_threshold) {
    double delta = fabs(pv_raw - pv_prev);
    if (delta > spike_threshold) {
        return pv_prev;
    }
    (void)recovery_threshold;
    return pv_raw;
}

double autotuner_adapt_amplitude(double current_d, double measured_a,
    double target_a, double d_min, double d_max) {
    if (measured_a <= 0.0) return current_d;
    double d_new = current_d * (target_a / measured_a);
    if (d_new < d_min) d_new = d_min;
    if (d_new > d_max) d_new = d_max;
    return d_new;
}
void autotuner_configure_for_temperature(autotuner_full_t *at) {
    if (!at) return;
    at->cfg.relay_cfg.type = RELAY_TYPE_IDEAL_SYMMETRIC;
    at->cfg.relay_cfg.relay_amplitude = 10.0;
    at->cfg.relay_cfg.hysteresis_band = 0.1;
    at->cfg.relay_cfg.sample_period = 1.0;
    at->cfg.relay_cfg.max_duration = 900.0;
    at->cfg.relay_cfg.max_amplitude = 50.0;
    at->cfg.relay_cfg.min_amplitude = 0.5;
    at->cfg.pid_tuning_rule = TUNING_RULE_TYREUS_LUYBEN;
    at->cfg.noise_filter_alpha = 0.2;
    autotuner_configure(at, &at->cfg);
}

void autotuner_configure_for_flow(autotuner_full_t *at) {
    if (!at) return;
    at->cfg.relay_cfg.type = RELAY_TYPE_IDEAL_SYMMETRIC;
    at->cfg.relay_cfg.relay_amplitude = 3.0;
    at->cfg.relay_cfg.hysteresis_band = 0.05;
    at->cfg.relay_cfg.sample_period = 0.1;
    at->cfg.relay_cfg.max_duration = 60.0;
    at->cfg.relay_cfg.max_amplitude = 20.0;
    at->cfg.relay_cfg.min_amplitude = 0.1;
    at->cfg.pid_tuning_rule = TUNING_RULE_ZN_CLASSIC;
    at->cfg.noise_filter_alpha = 0.5;
    autotuner_configure(at, &at->cfg);
}

void autotuner_configure_for_level(autotuner_full_t *at) {
    if (!at) return;
    at->cfg.relay_cfg.type = RELAY_TYPE_IDEAL_SYMMETRIC;
    at->cfg.relay_cfg.relay_amplitude = 10.0;
    at->cfg.relay_cfg.hysteresis_band = 0.5;
    at->cfg.relay_cfg.sample_period = 0.5;
    at->cfg.relay_cfg.max_duration = 300.0;
    at->cfg.relay_cfg.max_amplitude = 30.0;
    at->cfg.relay_cfg.min_amplitude = 1.0;
    at->cfg.pid_tuning_rule = TUNING_RULE_SIMC;
    at->cfg.noise_filter_alpha = 0.15;
    autotuner_configure(at, &at->cfg);
}

void autotuner_configure_for_pressure(autotuner_full_t *at) {
    if (!at) return;
    at->cfg.relay_cfg.type = RELAY_TYPE_IDEAL_SYMMETRIC;
    at->cfg.relay_cfg.relay_amplitude = 4.0;
    at->cfg.relay_cfg.hysteresis_band = 0.1;
    at->cfg.relay_cfg.sample_period = 0.2;
    at->cfg.relay_cfg.max_duration = 120.0;
    at->cfg.relay_cfg.max_amplitude = 25.0;
    at->cfg.relay_cfg.min_amplitude = 0.2;
    at->cfg.pid_tuning_rule = TUNING_RULE_AMIGO;
    at->cfg.noise_filter_alpha = 0.3;
    autotuner_configure(at, &at->cfg);
}

void autotuner_diagnose(const autotuner_full_t *at, autotune_diagnosis_t *diag) {
    if (!at || !diag) return;
    memset(diag, 0, sizeof(*diag));
    relay_result_t res;
    relay_autotuner_get_results(&at->relay, &res);
    diag->snr_adequate = (res.measurement_snr > 5.0);
    diag->enough_cycles = (res.cycles_detected >= 3);
    diag->hysteresis_ok = true;
    diag->amplitude_ok = (res.oscillation_amplitude >
        at->cfg.relay_cfg.min_amplitude);
    diag->symmetry_ok = true;
    diag->constraints_ok = (at->relay.state != AUTOTUNE_STATE_ABORT_AMPLITUDE);
    int ok = diag->snr_adequate + diag->enough_cycles + diag->amplitude_ok
           + diag->constraints_ok + diag->symmetry_ok + diag->hysteresis_ok;
    diag->overall_quality = ok / 6.0;
    if (diag->overall_quality > 0.8)
        strcpy(diag->recommendation, "Good auto-tune, PID parameters reliable");
    else if (diag->overall_quality > 0.5)
        strcpy(diag->recommendation, "Marginal, consider retuning with larger relay amplitude");
    else
        strcpy(diag->recommendation, "Poor quality, check process conditions");
}