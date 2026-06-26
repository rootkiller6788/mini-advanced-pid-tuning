/**
 * @file simc_core.h
 * @brief Core SIMC method definitions
 *
 * Skogestad SIMC (Simple Internal Model Control) PID tuning method.
 * Reference: Skogestad, S. (2003). J. Process Control, 13(4), 291-309.
 *
 * Course: MIT 2.171, Stanford ENGR205, Purdue ME575, Tsinghua
 * Knowledge: L1 Definitions, L2 Core Concepts
 */

#ifndef SIMC_CORE_H
#define SIMC_CORE_H

#include <stddef.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    SIMC_MODEL_FOPDT = 0,
    SIMC_MODEL_SOPDT = 1,
    SIMC_MODEL_INTEG = 2,
    SIMC_MODEL_INTEG_LAG = 3,
    SIMC_MODEL_DELAY_ONLY = 4
} simc_model_type_t;

typedef struct {
    double k;
    double tau;
    double theta;
} simc_fopdt_t;

typedef struct {
    double k;
    double tau1;
    double tau2;
    double theta;
} simc_sopdt_t;

typedef struct {
    double k_prime;
    double theta;
} simc_integ_t;

typedef struct {
    double k_prime;
    double tau;
    double theta;
} simc_integ_lag_t;

typedef enum {
    SIMC_PID_IDEAL = 0,
    SIMC_PID_SERIES = 1
} simc_pid_form_t;

typedef struct {
    double kc;
    double ti;
    double td;
    double tf;
    double beta;
    double gamma;
    simc_pid_form_t form;
} simc_pid_params_t;

typedef struct {
    double tau_c;
    double ms_target;
    int    use_derivative;
    double n_filter;
} simc_tuning_spec_t;

typedef struct {
    double kc;
    double ti;
    double td;
    double tf;
    double beta;
    double gamma;
    double ts;
    simc_pid_form_t form;
    double u_min;
    double u_max;
    double kaw;
    double integral;
    double derivative;
    double prev_error;
    double prev_y;
    double prev_u;
} simc_pid_state_t;

typedef struct {
    double rise_time;
    double settling_time;
    double overshoot;
    double peak_time;
    double ise;
    double iae;
    double itae;
    double tv;
    double ms;
    double gm_db;
    double pm_deg;
} simc_perf_metrics_t;

int simc_fopdt_validate(const simc_fopdt_t *model);
int simc_is_lag_dominant(const simc_fopdt_t *model);
double simc_normalized_dead_time(const simc_fopdt_t *model);
double simc_process_pole(const simc_fopdt_t *model);
double simc_recommended_sampling_time(const simc_fopdt_t *model);
int simc_ideal_to_series(const simc_pid_params_t *ideal, simc_pid_params_t *series);
int simc_series_to_ideal(const simc_pid_params_t *series, simc_pid_params_t *ideal);

#ifdef __cplusplus
}
#endif

#endif /* SIMC_CORE_H */
