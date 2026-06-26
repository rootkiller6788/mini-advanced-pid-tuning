/**
 * @file    relay_feedback_core.c
 * @brief   Core Relay Feedback Implementation L1/L2/L3
 */

#include "relay_feedback_core.h"
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_E
#define M_E 2.71828182845904523536
#endif

#define DEFAULT_RELAY_AMPLITUDE     10.0
#define DEFAULT_HYSTERESIS_BAND      0.5
#define DEFAULT_SAMPLE_PERIOD        0.1
#define DEFAULT_MAX_DURATION        300.0
#define DEFAULT_MAX_AMPLITUDE       100.0
#define DEFAULT_MIN_AMPLITUDE         0.1
#define DEFAULT_MIN_CYCLES             3
#define DEFAULT_PERIOD_TOL           0.05
#define DEFAULT_AMPLITUDE_TOL        0.05

static bool zc_rising(double ep, double ec, double h) {
    return (ep < -h && ec > h);
}

static bool zc_falling(double ep, double ec, double h) {
    return (ep > h && ec < -h);
}

static void buffer_init(relay_data_buffer_t *buf) {
    memset(buf, 0, sizeof(relay_data_buffer_t));
}

static void buffer_push(relay_data_buffer_t *buf, double t, double sp,
                         double pv, double co, double err) {
    relay_data_point_t *p = &buf->data[buf->head];
    p->timestamp = t; p->setpoint = sp;
    p->process_variable = pv; p->control_output = co; p->error = err;
    buf->head = (buf->head + 1) % RELAY_BUFFER_SIZE;
    if (buf->count < RELAY_BUFFER_SIZE) buf->count++;
    buf->elapsed = t;
}
void relay_autotuner_init(relay_autotuner_t *rt, const char *tag) {
    if (!rt) return;
    memset(rt, 0, sizeof(relay_autotuner_t));
    if (tag) {
        strncpy(rt->tag, tag, sizeof(rt->tag) - 1);
        rt->tag[sizeof(rt->tag) - 1] = 0;
    } else { strcpy(rt->tag, "TIC-000"); }
    strcpy(rt->description, "Relay Feedback Auto-Tuner");
    relay_autotuner_configure(rt, RELAY_TYPE_HYSTERESIS_SYMM,
        DEFAULT_RELAY_AMPLITUDE, DEFAULT_HYSTERESIS_BAND,
        DEFAULT_SAMPLE_PERIOD, DEFAULT_MAX_DURATION,
        DEFAULT_MAX_AMPLITUDE, DEFAULT_MIN_AMPLITUDE);
    rt->pid_form = PID_FORM_ISA_STANDARD;
    rt->state = AUTOTUNE_STATE_IDLE;
    rt->relay_output = 0.0; rt->relay_prev_output = 0.0;
    rt->prev_error = 0.0; rt->prev_pv = 0.0;
    rt->bias_pv = 0.0; rt->setpoint_ref = 0.0;
    buffer_init(&rt->log);
    rt->results.valid = false;
}

bool relay_autotuner_configure(relay_autotuner_t *rt, relay_type_t type,
    double relay_amplitude, double hysteresis_band, double sample_period,
    double max_duration, double max_amplitude, double min_amplitude) {
    if (!rt) return false;
    if (relay_amplitude <= 0.0 || hysteresis_band < 0.0 ||
        sample_period <= 0.0 || max_duration <= sample_period ||
        max_amplitude <= min_amplitude) return false;
    rt->config.type = type;
    rt->config.relay_amplitude = relay_amplitude;
    rt->config.hysteresis_band = hysteresis_band;
    rt->config.sample_period = sample_period;
    rt->config.max_duration = max_duration;
    rt->config.max_amplitude = max_amplitude;
    rt->config.min_amplitude = min_amplitude;
    rt->config.lc_config.min_cycles = DEFAULT_MIN_CYCLES;
    rt->config.lc_config.max_cycles = 50;
    rt->config.lc_config.period_tol = DEFAULT_PERIOD_TOL;
    rt->config.lc_config.amplitude_tol = DEFAULT_AMPLITUDE_TOL;
    rt->config.lc_config.waveform_symmetry_min = 0.80;
    rt->config.lc_config.waveform_symmetry_max = 1.20;
    return true;
}

void relay_autotuner_start(relay_autotuner_t *rt, double setpoint) {
    if (!rt) return;
    rt->setpoint_ref = setpoint;
    if (rt->state != AUTOTUNE_STATE_IDLE &&
        rt->state != AUTOTUNE_STATE_COMPLETE) return;
    rt->state = AUTOTUNE_STATE_ARMED; rt->iteration = 0;
    rt->relay_output = 0.0; rt->relay_prev_output = 0.0;
    rt->prev_error = 0.0; rt->prev_pv = 0.0;
    rt->bias_pv = 0.0; rt->setpoint_ref = 0.0;
    rt->peak_high = -1e300; rt->peak_low = 1e300;
    rt->cycle_count = 0; rt->cycle_start_time = 0.0;
    rt->last_period = 0.0; rt->last_amplitude = 0.0;
    rt->history_index = 0; rt->history_count = 0;
    rt->period_mean = 0.0; rt->amplitude_mean = 0.0;
    rt->abort_flag = false;
    rt->pv_min = 1e300; rt->pv_max = -1e300;
    rt->diag_switch_count = 0; rt->diag_peak_count = 0;
    rt->diag_noise_spikes = 0;
    buffer_init(&rt->log);
    rt->results.valid = false;
    rt->state = AUTOTUNE_STATE_RELAY_ON;
}

void relay_autotuner_abort(relay_autotuner_t *rt) {
    if (!rt) return;
    rt->abort_flag = true;
    rt->state = AUTOTUNE_STATE_ABORT_TIMEOUT;
}

autotune_state_t relay_autotuner_get_state(const relay_autotuner_t *rt) {
    return rt ? rt->state : AUTOTUNE_STATE_IDLE;
}

void relay_autotuner_get_results(const relay_autotuner_t *rt,
                                  relay_result_t *results) {
    if (rt && results) memcpy(results, &rt->results, sizeof(relay_result_t));
}

double relay_autotuner_get_progress(const relay_autotuner_t *rt) {
    if (!rt) return 0.0;
    if (rt->state == AUTOTUNE_STATE_COMPLETE) return 100.0;
    if (rt->state == AUTOTUNE_STATE_IDLE) return 0.0;
    if (rt->state >= AUTOTUNE_STATE_ABORT_TIMEOUT) return 0.0;
    double max_dur = rt->config.max_duration;
    if (max_dur <= 0.0) return 0.0;
    double p = 100.0 * rt->log.elapsed / max_dur;
    return (p > 99.0) ? 99.0 : p;
}

void relay_autotuner_diagnostics(const relay_autotuner_t *rt,
                                  char *buffer, size_t bufsize) {
    if (!rt || !buffer || bufsize == 0) return;
    snprintf(buffer, bufsize,
        "%s state=%d cycles=%u Ku=%.3f Pu=%.3f",
        rt->tag, (int)rt->state, (unsigned)rt->cycle_count,
        rt->results.ultimate_gain, rt->results.ultimate_period);
}
double relay_output_compute(double error, double prev_error,
    double prev_output, double amplitude,
    double hysteresis, relay_type_t relay_type) {
    (void)prev_error;
    switch (relay_type) {
    case RELAY_TYPE_IDEAL_SYMMETRIC:
        return (error > 0.0) ? amplitude : -amplitude;
    case RELAY_TYPE_HYSTERESIS_SYMM:
        if (error > hysteresis && prev_output <= 0.0) return amplitude;
        if (error < -hysteresis && prev_output >= 0.0) return -amplitude;
        return prev_output;
    case RELAY_TYPE_IDEAL_ASYMMETRIC:
        return (error > 0.0) ? amplitude : (-amplitude * 0.5);
    case RELAY_TYPE_HYSTERESIS_ASYMM:
        if (error > hysteresis && prev_output <= 0.0) return amplitude;
        if (error < -hysteresis && prev_output >= 0.0)
            return -amplitude * 0.5;
        return prev_output;
    case RELAY_TYPE_ADAPTIVE_GAIN:
    case RELAY_TYPE_TIME_VARYING:
    default:
        return (error > 0.0) ? amplitude : -amplitude;
    }
}

double relay_describing_function_gain(double relay_amplitude,
    double oscillation_amplitude, double hysteresis_band) {
    if (oscillation_amplitude <= 0.0) return 1e300;
    if (hysteresis_band <= 0.0)
        return (4.0 * relay_amplitude) / (M_PI * oscillation_amplitude);
    double a2 = oscillation_amplitude * oscillation_amplitude;
    double e2 = hysteresis_band * hysteresis_band;
    if (a2 <= e2) return 1e300;
    return (4.0 * relay_amplitude) / (M_PI * sqrt(a2 - e2));
}

bool relay_is_valid_limit_cycle(const relay_autotuner_t *rt) {
    if (!rt) return false;
    if (rt->cycle_count < rt->config.lc_config.min_cycles) return false;
    double a = rt->amplitude_mean;
    if (a < rt->config.min_amplitude || a > rt->config.max_amplitude)
        return false;
    if (rt->history_count < 3) return false;
    double p_std = 0.0, a_std = 0.0;
    uint32_t n = rt->history_count;
    uint32_t i;
    for (i = 0; i < n; i++) {
        double dp = rt->period_history[i] - rt->period_mean;
        double da = rt->amplitude_history[i] - rt->amplitude_mean;
        p_std += dp * dp; a_std += da * da;
    }
    p_std = sqrt(p_std / (double)n);
    a_std = sqrt(a_std / (double)n);
    if (rt->period_mean > 0.0 &&
        p_std / rt->period_mean > rt->config.lc_config.period_tol)
        return false;
    if (rt->amplitude_mean > 0.0 &&
        a_std / rt->amplitude_mean > rt->config.lc_config.amplitude_tol)
        return false;
    return true;
}
void relay_autotuner_step(relay_autotuner_t *rt, double pv, double dt,
                          double *co, bool *tuning_done) {
    if (!rt || !co || !tuning_done) return;
    *co = 0.0; *tuning_done = false;
    if (!isfinite(pv)) {
        rt->state = AUTOTUNE_STATE_ABORT_NOISE;
        *co = 0.0; *tuning_done = true; return;
    }
    if (pv < rt->pv_min) rt->pv_min = pv;
    if (pv > rt->pv_max) rt->pv_max = pv;
    if (rt->abort_flag) {
        rt->state = AUTOTUNE_STATE_ABORT_TIMEOUT;
        *co = 0.0; *tuning_done = true; return;
    }
    if (pv > rt->config.max_amplitude * 10.0 ||
        pv < -rt->config.max_amplitude * 10.0) {
        rt->state = AUTOTUNE_STATE_ABORT_AMPLITUDE;
        *co = 0.0; *tuning_done = true; return;
    }
    dt = fabs(dt);
    switch (rt->state) {
    case AUTOTUNE_STATE_RELAY_ON:
    case AUTOTUNE_STATE_OSCILLATION_DETECT: {
        double error;
        if (rt->iteration == 0) {
            rt->bias_pv = pv;
            rt->prev_pv = pv;
            rt->relay_output = -rt->config.relay_amplitude;
            rt->cycle_start_time = 0.0; error = 0.0;
        } else { error = rt->setpoint_ref - pv; }
        rt->relay_prev_output = rt->relay_output;
        rt->relay_output = relay_output_compute(error, rt->prev_error,
            rt->relay_prev_output, rt->config.relay_amplitude,
            rt->config.hysteresis_band, rt->config.type);
        double hs = rt->config.hysteresis_band * 0.1;
        bool rising  = zc_rising(rt->prev_error, error, hs);
        bool falling = zc_falling(rt->prev_error, error, hs);
        if (rt->iteration > 0 && !rising && !falling) {
            if (pv > rt->peak_high) rt->peak_high = pv;
            if (pv < rt->peak_low)  rt->peak_low  = pv;
        }
        if (rising || falling) {
            rt->diag_switch_count++;
            if (rt->cycle_start_time > 0.0) {
                double tp = rt->log.elapsed - rt->cycle_start_time;
                double ta = (rt->peak_high - rt->peak_low) * 0.5;
                if (tp > 0.0 && ta > 0.0) {
                    rt->last_period = tp; rt->last_amplitude = ta;
                    rt->cycle_count++;
                    uint32_t idx = rt->history_index;
                    rt->period_history[idx]    = tp;
                    rt->amplitude_history[idx] = ta;
                    rt->history_index = (idx + 1) % 16;
                    if (rt->history_count < 16) rt->history_count++;
                    double sps = 0.0, sas = 0.0;
                    uint32_t n = rt->history_count, j;
                    for (j = 0; j < n; j++) {
                        sps += rt->period_history[j];
                        sas += rt->amplitude_history[j];
                    }
                    rt->period_mean    = sps / (double)n;
                    rt->amplitude_mean = sas / (double)n;
                }
            }
            rt->cycle_start_time = rt->log.elapsed;
            rt->peak_high = -1e300; rt->peak_low = 1e300;
        }
        rt->prev_error = error; rt->prev_pv = pv;
        buffer_push(&rt->log, rt->log.elapsed, 0.0, pv,
                    rt->relay_output, error);
        rt->log.elapsed += dt;        if (rt->state == AUTOTUNE_STATE_RELAY_ON &&
            rt->cycle_count >= rt->config.lc_config.min_cycles)
            rt->state = AUTOTUNE_STATE_OSCILLATION_DETECT;
        if (rt->state == AUTOTUNE_STATE_OSCILLATION_DETECT) {
            if (relay_is_valid_limit_cycle(rt)) {
                rt->results.oscillation_amplitude = rt->amplitude_mean;
                rt->results.oscillation_freq = 2.0*M_PI/rt->period_mean;
                rt->results.ultimate_period = rt->period_mean;
                rt->results.ultimate_gain = relay_describing_function_gain(
                    rt->config.relay_amplitude,
                    rt->results.oscillation_amplitude,
                    rt->config.hysteresis_band);
                rt->results.cycles_detected = rt->cycle_count;
                rt->results.valid = true;
                double pv_ = 0.0, av_ = 0.0;
                uint32_t n = rt->history_count, k;
                for (k = 0; k < n; k++) {
                    double dp = rt->period_history[k] - rt->period_mean;
                    double da = rt->amplitude_history[k] - rt->amplitude_mean;
                    pv_ += dp * dp; av_ += da * da;
                }
                rt->results.cycle_period_std = sqrt(pv_ / (double)n);
                rt->results.cycle_amplitude_std = sqrt(av_ / (double)n);
                double ns = rt->results.cycle_amplitude_std;
                rt->results.measurement_snr =
                    (ns > 0.0) ? rt->results.oscillation_amplitude/ns : 100.0;
                rt->state = AUTOTUNE_STATE_PARAMETER_ESTIMATE;
            }
        }
        if (rt->log.elapsed > rt->config.max_duration) {
            rt->state = AUTOTUNE_STATE_ABORT_TIMEOUT; *tuning_done = true;
        }
        *co = rt->relay_output; break;
    }
    case AUTOTUNE_STATE_PARAMETER_ESTIMATE:
        rt->state = AUTOTUNE_STATE_PID_SWITCH; *co = rt->relay_output; break;
    case AUTOTUNE_STATE_PID_SWITCH:
        *co = rt->relay_output;
        rt->state = AUTOTUNE_STATE_BUMPLESS_TRANSFER; break;
    case AUTOTUNE_STATE_BUMPLESS_TRANSFER:
        *co = 0.0; rt->state = AUTOTUNE_STATE_COMPLETE;
        *tuning_done = true; break;
    case AUTOTUNE_STATE_COMPLETE:
        *co = 0.0; *tuning_done = true; break;
    default:
        *co = 0.0; *tuning_done = true; break;
    }
    rt->iteration++;
}
double fopdt_step_response(const fopdt_model_t *model, double t, double u) {
    if (!model) return 0.0;
    if (t < model->L) return 0.0;
    return model->K * (1.0 - exp(-(t - model->L) / model->T)) * u;
}

double fopdt_discrete_step(fopdt_model_t *model, double *y_prev,
    double u, double u_delayed, double Ts) {
    if (!model || !y_prev) return 0.0;
    if (model->T <= 0.0) return model->K * u_delayed;
    double a = exp(-Ts / model->T);
    double y = a * (*y_prev) + model->K * (1.0 - a) * u_delayed;
    *y_prev = y; (void)u; return y;
}

double sopdt_step_response(const sopdt_model_t *model, double t, double u) {
    if (!model) return 0.0;
    if (t < model->L) return 0.0;
    double tau = t - model->L, T1 = model->T1, T2 = model->T2;
    if (fabs(T1 - T2) < 1e-9) {
        double rt = tau / T1;
        return model->K * u * (1.0 - (1.0 + rt) * exp(-rt));
    }
    double a = T1 / (T1 - T2) * exp(-tau / T1);
    double b = T2 / (T1 - T2) * exp(-tau / T2);
    return model->K * u * (1.0 - a + b);
}

double ipdt_step_response(const ipdt_model_t *model, double t,
                           double u, double y0) {
    if (!model) return y0;
    if (t < model->L) return y0;
    return y0 + model->Kv * u * (t - model->L);
}

bool fopdt_estimate_from_step(const double *t, const double *y,
    size_t n, double u_step, fopdt_model_t *model) {
    if (!t || !y || !model || n < 5 || fabs(u_step) < 1e-10) return false;
    double y_inf = y[n-1];
    if (fabs(y_inf) < 1e-10) return false;
    double *yn = (double *)malloc(n * sizeof(double));
    if (!yn) return false;
    size_t i;
    for (i = 0; i < n; i++) yn[i] = y[i] / y_inf;
    double A0 = 0.0;
    for (i = 1; i < n; i++) {
        double f1 = 1.0 - yn[i-1], f2 = 1.0 - yn[i];
        if (f1 < 0.0) f1 = 0.0;
        if (f2 < 0.0) f2 = 0.0;
        A0 += 0.5 * (f1 + f2) * (t[i] - t[i-1]);
    }
    double A1 = 0.0, tc = 0.0;
    for (i = 1; i < n && tc < A0; i++) {
        double ds = t[i] - t[i-1];
        if (tc + ds > A0) ds = A0 - tc;
        if (ds <= 0.0) break;
        A1 += 0.5 * (yn[i-1] + yn[i]) * ds; tc += ds;
    }
    model->T = M_E * A1; model->L = A0 - model->T;
    if (model->L < 0.0) model->L = 0.0;
    model->K = y_inf / u_step;
    free(yn);
    return (model->T > 0.0 && model->K > 0.0);
}

bool fopdt_estimate_two_point(const double *t, const double *y,
    size_t n, double u_step, fopdt_model_t *model) {
    if (!t || !y || !model || n < 5 || fabs(u_step) < 1e-10) return false;
    double y_inf = y[n-1];
    if (fabs(y_inf) < 1e-10) return false;
    double y1t = 0.283 * y_inf, y2t = 0.632 * y_inf;
    double t1 = -1.0, t2 = -1.0;
    size_t i;
    for (i = 1; i < n; i++) {        if (t1 < 0.0 && y[i-1] <= y1t && y[i] >= y1t)
            t1 = t[i-1]+(y1t-y[i-1])/(y[i]-y[i-1])*(t[i]-t[i-1]);
        if (t2 < 0.0 && y[i-1] <= y2t && y[i] >= y2t)
            t2 = t[i-1]+(y2t-y[i-1])/(y[i]-y[i-1])*(t[i]-t[i-1]);
        if (t1 >= 0.0 && t2 >= 0.0) break;
    }
    if (t1 < 0.0 || t2 < 0.0 || t2 <= t1) return false;
    model->T = 1.5 * (t2 - t1); model->L = t2 - model->T;
    if (model->L < 0.0) model->L = 0.0;
    model->K = y_inf / u_step;
    return (model->T > 0.0 && model->K > 0.0);
}

bool fopdt_estimate_log_method(const double *t, const double *y,
    size_t n, double u_step, fopdt_model_t *model) {
    if (!t || !y || !model || n < 10 || fabs(u_step) < 1e-10) return false;
    double y_inf = y[n-1];
    if (fabs(y_inf) < 1e-10) return false;
    double st = 0.0, sl = 0.0, s2 = 0.0, stl = 0.0;
    size_t cnt = 0, i;
    for (i = 0; i < n; i++) {
        double yn = y[i] / y_inf;
        if (yn > 0.1 && yn < 0.9) {
            double lv = log(1.0 - yn);
            if (isfinite(lv)) {
                st += t[i]; sl += lv;
                s2 += t[i] * t[i]; stl += t[i] * lv; cnt++;
            }
        }
    }
    if (cnt < 5) return false;
    double den = cnt * s2 - st * st;
    if (fabs(den) < 1e-10) return false;
    double slope = (cnt * stl - st * sl) / den;
    if (slope >= 0.0) return false;
    double intercept = (s2 * sl - st * stl) / den;
    model->T = -1.0 / slope;
    model->L = -intercept / slope;
    if (model->L < 0.0) model->L = 0.0;
    model->K = y_inf / u_step;
    return (model->T > 0.0 && model->K > 0.0);
}