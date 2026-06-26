/**
 * @file lambda_industrial.c
 * @brief Industrial Implementation of Lambda-Tuned PID Controllers
 *
 * Maps lambda-tuned PID parameters to vendor-specific DCS/PLC
 * configurations. Provides loop performance monitoring, stiction
 * detection, and commissioning support.
 *
 * Knowledge Levels: L7 Industrial Applications, L8 Advanced Topics
 *
 * Reference: Honeywell (2019) "Experion PKS Control Builder"
 * Reference: Emerson (2020) "DeltaV Control Studio"
 * Reference: Siemens (2019) "SIMATIC PID Control"
 * Reference: Rockwell (2018) "Logix 5000 Process Control"
 */

#include "lambda_industrial.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/*===========================================================================
 * L7: Vendor-Specific PID Block Configuration
 *===========================================================================*/

int lambda_to_honeywell_pida(const pid_params_t *isa_params,
                              dcs_pid_config_t *config)
{
    /* L7 Application: Honeywell Experion PKS PIDA block.
     *
     * The PIDA block implements the ISA (non-interacting) form
     * directly. Key parameters:
     *
     * K    = controller gain (dimensionless)
     * T1   = integral time [seconds]
     * T2   = derivative time [seconds]
     * KD   = derivative filter (default 8)
     * OPTYPE = equation type (A=standard, B=PD on PV, etc.)
     *
     * Honeywell conventions:
     * - Gain can be PV/EU scaled or dimensionless
     * - Integral in seconds (unlike Rockwell which uses minutes!)
     * - PV tracking for cascade primary uses EQN_TYPE D or E
     */
    if (!isa_params || !config) return -1;

    memset(config, 0, sizeof(dcs_pid_config_t));
    config->vendor = DCS_HONEYWELL_EXPERION;
    strcpy(config->algorithm_type, "PIDA");
    config->gain  = isa_params->Kc_isa;
    config->reset = isa_params->Ti_isa;
    config->rate  = isa_params->Td_isa;
    config->filter = isa_params->Td_isa / isa_params->N_isa;
    strcpy(config->form, "ISA Standard");
    config->scan_period_ms = 500;
    config->direction = 1;  /* Reverse acting (increase OP decreases PV) */

    /* Default limits */
    config->sp_hi_limit = 100.0;
    config->sp_lo_limit = 0.0;
    config->op_hi_limit = 100.0;
    config->op_lo_limit = 0.0;
    config->pv_range_lo = 0.0;
    config->pv_range_hi = 100.0;

    return 0;
}

int lambda_to_emerson_deltav(const pid_params_t *isa_params,
                              dcs_pid_config_t *config)
{
    /* L7 Application: Emerson DeltaV PID block.
     *
     * DeltaV PID parameters:
     * GAIN  = proportional gain
     * RESET = integral time [seconds]
     * RATE  = derivative time [seconds]
     * STRUCTURE = PID form selection (Standard/Series/TwoWay)
     *
     * DeltaV conventions:
     * - RESET = 0 disables integral action
     * - RATE = 0 disables derivative action
     * - STRUCTURE: Standard = ISA, Series = interacting
     * - BETA = setpoint weight on P (0-1)
     * - GAMMA = setpoint weight on D (0-1)
     */
    if (!isa_params || !config) return -1;

    memset(config, 0, sizeof(dcs_pid_config_t));
    config->vendor = DCS_EMERSON_DELTAV;
    strcpy(config->algorithm_type, "PID");
    config->gain  = isa_params->Kc_isa;
    config->reset = isa_params->Ti_isa;
    config->rate  = isa_params->Td_isa;
    config->filter = isa_params->Td_isa / isa_params->N_isa;
    strcpy(config->form, "Standard (ISA)");
    config->scan_period_ms = 100;  /* DeltaV default 100ms */
    config->direction = 1;

    config->sp_hi_limit = 100.0;
    config->sp_lo_limit = 0.0;
    config->op_hi_limit = 100.0;
    config->op_lo_limit = 0.0;
    config->pv_range_lo = 0.0;
    config->pv_range_hi = 100.0;

    return 0;
}

int lambda_to_siemens_cont_c(const pid_params_t *isa_params,
                              dcs_pid_config_t *config)
{
    /* L7 Application: Siemens SIMATIC S7 CONT_C block.
     *
     * The CONT_C (FB41) block uses the parallel form:
     *
     * GAIN   = proportional gain (Kp)
     * TI     = integral time [seconds] = Kp/Ki
     * TD     = derivative time [seconds] = Kd/Kp
     * TM_LAG = derivative lag filter [seconds] = TD/N
     *
     * Siemens conventions:
     * - Output LMN in range [LMN_LLM, LMN_HLM] typically 0-100%
     * - Can also output LMN_PER for pulse-width modulation
     * - Deadband (DEADB_W) reduces valve wear
     * - P_SEL, I_SEL, D_SEL enable/disable individual actions
     */
    if (!isa_params || !config) return -1;

    memset(config, 0, sizeof(dcs_pid_config_t));
    config->vendor = DCS_SIEMENS_PCS7;
    strcpy(config->algorithm_type, "CONT_C (FB41)");

    /* Convert ISA to parallel form */
    double Kp, Ki, Kd;
    lambda_convert_isa_to_parallel(isa_params, &Kp, &Ki, &Kd);

    config->gain  = Kp;
    config->reset = (Ki > 0.0) ? Kp / Ki : 0.0;  /* TI = Kp/Ki */
    config->rate  = (Kp > 0.0) ? Kd / Kp : 0.0;  /* TD = Kd/Kp */
    config->filter = config->rate / isa_params->N_isa;
    strcpy(config->form, "Parallel");
    config->scan_period_ms = 10;  /* Cyclic interrupt OB */

    config->sp_hi_limit = 100.0;
    config->sp_lo_limit = 0.0;
    config->op_hi_limit = 100.0;
    config->op_lo_limit = 0.0;
    config->pv_range_lo = 0.0;
    config->pv_range_hi = 100.0;

    return 0;
}

int lambda_to_rockwell_pide(const pid_params_t *isa_params,
                             dcs_pid_config_t *config)
{
    /* L7 Application: Rockwell ControlLogix PIDE block.
     *
     * The PIDE (Enhanced PID) supports both independent (parallel)
     * and dependent (ISA) gain forms. CRITICAL: Rockwell uses
     * MINUTES for integral and derivative times, not seconds!
     *
     * Dependent mode (MA = Calculatetype):
     *   Kp = controller gain (ISA)
     *   Ti = integral time [minutes] = Ti_isa / 60
     *   Td = derivative time [minutes] = Td_isa / 60
     *
     * Independent mode:
     *   Kp = proportional gain
     *   Ki = integral gain [1/minutes] = Kp/(Ti_isa/60)
     *   Kd = derivative gain [minutes] = Kp*(Td_isa/60)
     *
     * IMPORTANT: The minutes-vs-seconds confusion is a common
     * source of commissioning errors with Rockwell PLCs.
     * Always double-check units!
     */
    if (!isa_params || !config) return -1;

    memset(config, 0, sizeof(dcs_pid_config_t));
    config->vendor = DCS_ROCKWELL_PLANT_PAX;
    strcpy(config->algorithm_type, "PIDE");

    /* Dependent (ISA) form with minutes conversion */
    config->gain  = isa_params->Kc_isa;
    config->reset = isa_params->Ti_isa / 60.0;  /* seconds -> minutes! */
    config->rate  = isa_params->Td_isa / 60.0;  /* seconds -> minutes! */
    config->filter = isa_params->Td_isa / (isa_params->N_isa * 60.0);
    strcpy(config->form, "Dependent (ISA)");
    config->scan_period_ms = 250;

    config->sp_hi_limit = 100.0;
    config->sp_lo_limit = 0.0;
    config->op_hi_limit = 100.0;
    config->op_lo_limit = 0.0;
    config->pv_range_lo = 0.0;
    config->pv_range_hi = 100.0;

    return 0;
}

/*===========================================================================
 * L7: Loop Performance Monitoring
 *===========================================================================*/

int lambda_loop_performance(const double *t,
                             const double *sp,
                             const double *pv,
                             const double *op,
                             int n,
                             loop_performance_t *perf)
{
    /* L7 Application: Loop performance from trend data.
     *
     * Computes key performance indicators from logged DCS/PLC data.
     * This is the input for control loop performance monitoring
     * (CLPM) systems.
     */
    if (!t || !sp || !pv || !op || !perf || n < 10) return -1;

    memset(perf, 0, sizeof(loop_performance_t));

    /* Mean error */
    double sum_e = 0.0, sum_e2 = 0.0, sum_iae = 0.0, sum_tv = 0.0;
    for (int i = 0; i < n; i++) {
        double e = sp[i] - pv[i];
        sum_e += e;
        sum_e2 += e * e;
        if (i > 0) {
            double dt = t[i] - t[i-1];
            if (dt > 0.0) {
                sum_iae += fabs(e) * dt;
            }
            sum_tv += fabs(op[i] - op[i-1]);
        }
    }

    perf->mean_error = sum_e / (double)n;
    perf->std_error = sqrt(sum_e2 / (double)n -
                            perf->mean_error * perf->mean_error);

    /* IAE per hour */
    if (t[n-1] > t[0]) {
        double duration_hours = (t[n-1] - t[0]) / 3600.0;
        perf->IAE_per_hour = (duration_hours > 0.0) ?
                              sum_iae / duration_hours : sum_iae;
    }

    /* Oscillation index via autocorrelation */
    lambda_detect_limit_cycle(pv, n,
                               (n > 1) ? t[1] - t[0] : 1.0,
                               &perf->oscillation_index, NULL);

    /* Valve travel */
    perf->valve_travel_pct = sum_tv;

    /* Stiction detection */
    lambda_detect_stiction(op, pv, n, &perf->stiction_index);

    /* Overall health */
    if (perf->std_error < 0.5 && perf->oscillation_index < 0.2 &&
        perf->stiction_index < 0.3) {
        perf->health = "HEALTHY";
    } else if (perf->oscillation_index > 0.7 || perf->stiction_index > 0.7) {
        perf->health = "POOR - Check valve and tuning";
    } else {
        perf->health = "FAIR - Optimization recommended";
    }

    return 0;
}

int lambda_detect_limit_cycle(const double *pv, int n, double dt,
                               double *osc_index, double *osc_period)
{
    /* L7 Application: Limit cycle detection via autocorrelation.
     *
     * A limit cycle produces a periodic signal. The autocorrelation
     * function R(tau) = E[y(t)*y(t+tau)] will have peaks at multiples
     * of the oscillation period.
     *
     * Algorithm:
     * 1. Remove mean from PV data
     * 2. Compute autocorrelation for lags 0 to n/2
     * 3. Find the first peak in autocorrelation (after lag=0)
     * 4. osc_index = magnitude of first peak / magnitude at lag=0
     * 5. osc_period = lag at first peak * dt
     */
    if (!pv || n < 20 || !osc_index) return -1;

    /* Remove mean */
    double mean = 0.0;
    for (int i = 0; i < n; i++) mean += pv[i];
    mean /= (double)n;

    double *x = (double *)malloc((size_t)n * sizeof(double));
    if (!x) return -1;
    for (int i = 0; i < n; i++) x[i] = pv[i] - mean;

    /* Autocorrelation */
    int max_lag = n / 2;
    double r0 = 0.0;
    for (int i = 0; i < n; i++) r0 += x[i] * x[i];
    if (r0 <= 0.0) { free(x); *osc_index = 0.0; return 0; }

    double max_r = 0.0;
    int peak_lag = 0;

    for (int lag = 1; lag < max_lag; lag++) {
        double r = 0.0;
        for (int i = 0; i < n - lag; i++) {
            r += x[i] * x[i + lag];
        }
        r /= (double)(n - lag);

        if (r > max_r) {
            max_r = r;
            peak_lag = lag;
        }
    }

    *osc_index = max_r / r0;  /* Normalized autocorrelation peak */
    if (*osc_index > 1.0) *osc_index = 1.0;
    if (*osc_index < 0.0) *osc_index = 0.0;

    if (osc_period && peak_lag > 0) {
        *osc_period = (double)peak_lag * dt;
    }

    free(x);
    return 0;
}

int lambda_detect_stiction(const double *op, const double *pv, int n,
                            double *stiction_index)
{
    /* L7 Application: Valve stiction detection.
     *
     * Stiction causes a characteristic pattern in the OP-PV
     * phase plot (controller output vs process variable).
     * A healthy valve produces an elliptical pattern;
     * a sticky valve produces a parallelogram or rectangular pattern.
     *
     * Detection method: Cross-correlation between |delta_OP| and
     * |delta_PV|. For a sticky valve, PV changes only when OP
     * changes significantly (after overcoming friction).
     *
     * Simplified algorithm:
     * 1. Compute delta_OP and delta_PV
     * 2. Compute ratio of PV movement to OP movement
     * 3. Stiction causes periods of zero PV movement despite
     *    non-zero OP changes.
     * 4. stiction_index = fraction of time where |delta_OP| > threshold
     *    but |delta_PV| < threshold.
     */
    if (!op || !pv || n < 20 || !stiction_index) return -1;

    double dOP_var = 0.0, dPV_var = 0.0;
    for (int i = 1; i < n; i++) {
        double dOP = op[i] - op[i-1];
        double dPV = pv[i] - pv[i-1];
        dOP_var += fabs(dOP);
        dPV_var += fabs(dPV);
    }
    dOP_var /= (double)(n - 1);
    dPV_var /= (double)(n - 1);

    if (dOP_var < 1e-12) {
        *stiction_index = 0.0;
        return 0;
    }

    /* Count periods of OP movement without PV response */
    int sticky_samples = 0;
    for (int i = 1; i < n; i++) {
        double dOP = fabs(op[i] - op[i-1]);
        double dPV = fabs(pv[i] - pv[i-1]);

        /* Threshold: OP moved more than 10% of average, PV less than 10% */
        if (dOP > 0.1 * dOP_var && dPV < 0.1 * dPV_var) {
            sticky_samples++;
        }
    }

    *stiction_index = (double)sticky_samples / (double)(n - 1);
    if (*stiction_index > 1.0) *stiction_index = 1.0;

    return 0;
}

double lambda_estimate_achieved(const double *t, const double *pv, int n,
                                 double sp_change_time, double sp_change_mag)
{
    /* L7 Application: Estimate actual lambda from closed-loop data.
     *
     * After a setpoint change, fit the PV response to:
     *   PV(t) = PV_init + sp_change_mag * (1 - exp(-(t - t0)/tau_cl))
     *
     * The time constant tau_cl is the achieved closed-loop lambda.
     *
     * Estimation: find t63 (time to 63.2% of setpoint change).
     * Then lambda_achieved = t63 - sp_change_time - L_eff.
     */
    if (!t || !pv || n < 10) return -1.0;
    if (fabs(sp_change_mag) < 1e-12) return -1.0;

    /* Find pre-change and post-change values */
    double pv_init = pv[0];
    double pv_final = pv[n - 1];

    /* Verify that data spans the setpoint change */
    double pv_target = pv_init + sp_change_mag;
    double pv_range = pv_final - pv_init;
    /* Check that response direction matches sp_change direction */
    if (pv_range * sp_change_mag <= 0.0) return -1.0;
    /* Check that final PV is within 50% of target (prevents stale data) */
    if (fabs(pv_final - pv_target) > fabs(sp_change_mag) * 0.5) return -1.0;
    double t63 = -1.0;

    /* Find t63: time when PV reaches 63.2% of change */
    for (int i = 0; i < n; i++) {
        double frac = (pv[i] - pv_init) / (pv_final - pv_init + 1e-12);
        if (frac >= 0.632 && t63 < 0.0) {
            /* Interpolate */
            if (i > 0) {
                double frac_prev = (pv[i-1] - pv_init) /
                                   (pv_final - pv_init + 1e-12);
                double alpha = (0.632 - frac_prev) / (frac - frac_prev + 1e-12);
                t63 = t[i-1] + alpha * (t[i] - t[i-1]);
            } else {
                t63 = t[i];
            }
            break;
        }
    }

    if (t63 < 0.0) return -1.0;

    double lambda_achieved = t63 - sp_change_time;
    if (lambda_achieved < 0.0) lambda_achieved = 0.0;
    return lambda_achieved;
}

/*===========================================================================
 * L7: Commissioning
 *===========================================================================*/

int lambda_commissioning_checklist(const lambda_tuning_result_t *setup)
{
    /* L7 Application: Pre-commissioning verification.
     *
     * Returns number of checks passed (out of 10).
     */
    if (!setup) return 0;
    int passed = 0;

    /* 1. PID parameters calculated */
    if (setup->pid.Kc_isa > 0.0) passed++;

    /* 2. Integral time positive */
    if (setup->pid.Ti_isa > 0.0) passed++;

    /* 3. lambda/L >= 1.5 (robustness) */
    if (setup->lambda_over_L >= 1.5) passed++;

    /* 4. Gain margin >= 2.0 */
    if (setup->gain_margin >= 2.0) passed++;

    /* 5. Phase margin >= 45 deg */
    if (setup->phase_margin >= 45.0) passed++;

    /* 6. Ms < 2.0 */
    if (setup->Ms < 2.0) passed++;

    /* 7. Mt < 1.5 */
    if (setup->Mt < 1.5) passed++;

    /* 8. Lambda positive */
    if (setup->closed_loop_T > 0.0) passed++;

    /* 9. Derivative time reasonable (if used) */
    if (setup->pid.Td_isa >= 0.0 && setup->pid.Td_isa < setup->pid.Ti_isa * 0.5) {
        passed++;
    }

    /* 10. Gain is finite */
    if (setup->pid.Kc_isa < 1000.0) passed++;

    return passed;
}

int lambda_commissioning_report(const lambda_tuning_result_t *setup,
                                 const dcs_pid_config_t *config)
{
    /* L7 Application: Generate a commissioning report.
     *
     * Combines lambda tuning results with DCS configuration
     * into a single deployment-ready document.
     */
    if (!setup || !config) return -1;

    printf("\n");
    printf("************************************************************\n");
    printf("*       LAMBDA-TUNED PID COMMISSIONING REPORT              *\n");
    printf("************************************************************\n\n");

    printf("TARGET DCS PLATFORM: ");
    switch (config->vendor) {
        case DCS_HONEYWELL_EXPERION: printf("Honeywell Experion PKS\n"); break;
        case DCS_EMERSON_DELTAV:     printf("Emerson DeltaV\n"); break;
        case DCS_YOKOGAWA_CENTUM:    printf("Yokogawa CENTUM VP\n"); break;
        case DCS_SIEMENS_PCS7:       printf("Siemens SIMATIC PCS7\n"); break;
        case DCS_ROCKWELL_PLANT_PAX: printf("Rockwell PlantPAx\n"); break;
        case DCS_ABB_800XA:          printf("ABB 800xA\n"); break;
        default: printf("Generic\n");
    }

    printf("\nPID BLOCK CONFIGURATION:\n");
    printf("  Algorithm:    %s\n", config->algorithm_type);
    printf("  Gain:         %.4f\n", config->gain);
    printf("  Reset:        %.2f sec (%.2f min)\n",
           setup->pid.Ti_isa, setup->pid.Ti_isa / 60.0);
    printf("  Rate:         %.3f sec\n", setup->pid.Td_isa);
    printf("  PV Filter:    %.2f sec\n", config->filter);
    printf("  Scan Period:  %d ms\n", config->scan_period_ms);
    printf("  Form:         %s\n", config->form);

    printf("\nROBUSTNESS VERIFICATION:\n");
    printf("  lambda/L:     %.2f %s\n",
           setup->lambda_over_L,
           setup->lambda_over_L >= 1.5 ? "(PASS)" : "(WARNING - may be too aggressive)");
    printf("  Gain Margin:  %.1f %s\n",
           setup->gain_margin,
           setup->gain_margin >= 2.0 ? "(PASS)" : "(FAIL)");
    printf("  Phase Margin: %.1f deg %s\n",
           setup->phase_margin,
           setup->phase_margin >= 45.0 ? "(PASS)" : "(FAIL)");
    printf("  Ms:           %.3f %s\n",
           setup->Ms,
           setup->Ms < 1.7 ? "(PASS)" : "(WARNING)");

    int checklist_score = lambda_commissioning_checklist(setup);
    printf("\nCOMMISSIONING CHECKLIST: %d/10 passed\n", checklist_score);
    if (checklist_score >= 9) {
        printf("  STATUS: READY FOR COMMISSIONING\n");
    } else if (checklist_score >= 7) {
        printf("  STATUS: REVIEW BEFORE COMMISSIONING\n");
    } else {
        printf("  STATUS: DO NOT COMMISSION - Address issues first\n");
    }

    printf("\n%s\n", setup->recommendation);
    printf("************************************************************\n");

    return 0;
}

/*===========================================================================
 * L8: Gain Scheduling
 *===========================================================================*/

int lambda_gain_schedule(const fopdt_model_t *base_model,
                          double op_point,
                          const double *K_schedule,
                          const double *T_schedule,
                          double base_lambda,
                          double *Kc, double *Ti, double *Td)
{
    /* L8 Advanced: Operating-point-based gain scheduling.
     *
     * Uses either explicit schedule tables or default
     * inverse-throughput scaling.
     */
    if (!base_model || !Kc || !Ti || !Td) return -1;
    if (op_point <= 0.0) op_point = 1.0;

    /* Determine scheduled model */
    fopdt_model_t scheduled = *base_model;

    if (K_schedule) {
        /* Interpolate from explicit schedule */
        /* Simplified: use value directly if op_point corresponds to index */
        int idx = (int)op_point;
        if (idx >= 0) scheduled.K = K_schedule[idx];
    } else {
        /* Default: inverse with throughput */
        scheduled.K = base_model->K / op_point;
    }

    if (T_schedule) {
        int idx = (int)op_point;
        if (idx >= 0) scheduled.T = T_schedule[idx];
    } else {
        scheduled.T = base_model->T / op_point;
    }

    scheduled.L = base_model->L / op_point;

    /* Maintain same lambda/L ratio */
    double lambda_ratio = base_lambda / base_model->L;
    double lambda_scheduled = lambda_ratio * scheduled.L;

    return lambda_tuning_pi(&scheduled, lambda_scheduled, Kc, Ti);
}
