/**
 * @file lambda_industrial.h
 * @brief Industrial Application of Lambda Tuning
 *
 * Provides industrial-grade implementations for DCS and PLC
 * platforms, including configuration of vendor-specific PID
 * blocks, loop performance monitoring, and practical guidelines
 * for commissioning lambda-tuned controllers.
 *
 * Knowledge Levels: L7 Industrial Applications, L8 Advanced Topics
 *
 * Reference: Honeywell (2019) "Experion PKS Control Builder
 *            Components Reference", Honeywell International.
 * Reference: Emerson (2020) "DeltaV Control Studio Online Help",
 *            Emerson Electric Co.
 * Reference: Siemens (2019) "SIMATIC S7-1500 PID Control",
 *            Siemens AG.
 * Reference: Rockwell (2018) "Logix 5000 Controllers Process
 *            Control Instructions", Rockwell Automation.
 */

#ifndef LAMBDA_INDUSTRIAL_H
#define LAMBDA_INDUSTRIAL_H

#include "lambda_tuning.h"
#include "lambda_pid.h"

#ifdef __cplusplus
extern "C" {
#endif

/*===========================================================================
 * L7: DCS Vendor-Specific PID Block Configuration
 *===========================================================================*/

/**
 * DCS vendor enumeration
 *
 * L7 Industrial Application: Different DCS platforms use different
 * PID algorithms with vendor-specific parameter names and forms.
 */
typedef enum {
    DCS_HONEYWELL_EXPERION = 0,
    DCS_EMERSON_DELTAV     = 1,
    DCS_YOKOGAWA_CENTUM    = 2,
    DCS_SIEMENS_PCS7       = 3,
    DCS_ROCKWELL_PLANT_PAX = 4,
    DCS_ABB_800XA          = 5
} dcs_vendor_t;

/**
 * DCS PID block configuration
 *
 * L7 Industrial Application: Maps lambda-tuned PID parameters
 * to vendor-specific block configurations. Each vendor has
 * unique parameter names, scaling conventions, and algorithm types.
 */
typedef struct {
    dcs_vendor_t vendor;
    char algorithm_type[32];    /**< Vendor algorithm name (e.g., "PIDA", "PID1") */
    double gain;                /**< Primary gain (Kc for ISA, Kp for others) */
    double reset;               /**< Reset/Integral (seconds/repeat or repeats/min) */
    double rate;                /**< Rate/Derivative [seconds]              */
    double filter;              /**< PV filter time constant [seconds]      */
    char   form[16];            /**< Form description                       */
    int    scan_period_ms;      /**< Block execution period [milliseconds]  */
    int    direction;           /**< 0=direct acting, 1=reverse acting      */
    double sp_hi_limit;         /**< Setpoint high limit                   */
    double sp_lo_limit;         /**< Setpoint low limit                    */
    double op_hi_limit;         /**< Output high limit [%]                  */
    double op_lo_limit;         /**< Output low limit [%]                   */
    double pv_range_lo;         /**< PV engineering units low              */
    double pv_range_hi;         /**< PV engineering units high             */
} dcs_pid_config_t;

/**
 * Convert lambda-tuned ISA PID to Honeywell Experion PIDA block
 *
 * L7 Application: Honeywell Experion uses the PIDA (PID Algorithm A)
 * block which implements the ISA (non-interacting) form directly.
 *
 * PIDA parameters:
 *   K = Kc_isa  (gain)
 *   T1 = Ti_isa  (integral time, seconds)
 *   T2 = Td_isa  (derivative time, seconds)
 *   KD = N_isa   (derivative filter, default 8)
 *
 * Honeywell-specific features:
 * - PV tracking mode for cascade primary
 * - Equation types A through E for different PV tracking behaviors
 * - Gap action for nonlinear processes
 *
 * Reference: Honeywell Experion PKS C300 Controller Manual, Section 4.
 *
 * @param isa_params  ISA-form PID parameters
 * @param config      Output: Honeywell PIDA block configuration
 * @return 0 on success, -1 on error
 */
int lambda_to_honeywell_pida(const pid_params_t *isa_params,
                              dcs_pid_config_t *config);

/**
 * Convert lambda-tuned ISA PID to Emerson DeltaV PID block
 *
 * L7 Application: Emerson DeltaV uses the PID block with
 * configurable form (Series or Standard/ISA).
 *
 * Standard PID parameters:
 *   GAIN = Kc_isa  (proportional gain)
 *   RESET = Ti_isa  (integral time, seconds)
 *   RATE = Td_isa   (derivative time, seconds)
 *
 * DeltaV-specific features:
 * - STRUCTURE parameter selects PID form
 * - BETA (setpoint weight on P) and GAMMA (weight on D)
 * - Non-linear gains and adaptive options
 *
 * Reference: Emerson DeltaV Books Online, PID Function Block.
 *
 * @param isa_params  ISA-form PID parameters
 * @param config      Output: DeltaV PID block configuration
 * @return 0 on success, -1 on error
 */
int lambda_to_emerson_deltav(const pid_params_t *isa_params,
                              dcs_pid_config_t *config);

/**
 * Convert lambda-tuned PID to Siemens SIMATIC S7 CONT_C block
 *
 * L7 Application: Siemens S7-300/400/1200/1500 uses the CONT_C
 * (Continuous Control) block which uses the parallel form.
 *
 * CONT_C parameters:
 *   GAIN = Kp  (proportional gain)
 *   TI = Ti_isa = Kp/Ki  (integral time, seconds)
 *   TD = Td_isa = Kd/Kp  (derivative time, seconds)
 *   TM_LAG = Tf  (derivative lag, typically TD/5)
 *
 * Siemens-specific features:
 * - Deadband (DEADB_W) for reducing valve wear
 * - LMN_HLM / LMN_LLM output limits (0-100% or -100 to 100%)
 * - Pulse-width modulation output for on/off actuators
 *
 * Reference: Siemens SIMATIC Standard PID Control Manual.
 *
 * @param isa_params  ISA-form PID parameters
 * @param config      Output: Siemens CONT_C block configuration
 * @return 0 on success, -1 on error
 */
int lambda_to_siemens_cont_c(const pid_params_t *isa_params,
                              dcs_pid_config_t *config);

/**
 * Convert lambda-tuned PID to Rockwell ControlLogix PIDE block
 *
 * L7 Application: Rockwell PlantPAx uses the PIDE (Enhanced PID)
 * block. The PIDE supports both independent (parallel) and dependent
 * (ISA) gain forms, selectable via the MA calculatetype parameter.
 *
 * Dependent (ISA) mode parameters:
 *   Kp = Kc_isa
 *   Ti = Ti_isa  (minutes!)
 *   Td = Td_isa  (minutes!)
 *
 * Note: Rockwell uses minutes for Ti and Td, unlike most vendors
 * who use seconds. This is a common source of configuration errors.
 *
 * Reference: Rockwell Automation Logix 5000 Controllers Process
 * Control Instructions, Publication 1756-RM006.
 *
 * @param isa_params  ISA-form PID parameters
 * @param config      Output: Rockwell PIDE block configuration
 * @return 0 on success, -1 on error
 */
int lambda_to_rockwell_pide(const pid_params_t *isa_params,
                             dcs_pid_config_t *config);

/*===========================================================================
 * L7: Loop Performance Monitoring
 *===========================================================================*/

/**
 * Loop performance statistics for a running loop
 *
 * L7 Application: Loop performance monitoring is essential for
 * maintaining control quality in industrial plants. Poorly
 * performing loops waste energy, reduce product quality, and
 * increase equipment wear.
 */
typedef struct {
    double mean_error;          /**< Mean of SP-PV (bias indicator)        */
    double std_error;           /**< Standard deviation of error           */
    double IAE_per_hour;        /**< IAE accumulated per hour             */
    double oscillation_index;   /**< 0=no oscillation, 1=limit cycle       */
    double valve_travel_pct;    /**< Valve travel per hour [%]            */
    double stiction_index;      /**< 0=healthy valve, 1=severely stuck     */
    double settling_IAE;        /**< IAE to settle after latest SP change  */
    double lambda_achieved;     /**< Actual closed-loop time constant [s]  */
    double Ms_estimated;        /**< Estimated Ms from routine data       */
    const char *health;         /**< Overall health assessment             */
} loop_performance_t;

/**
 * Compute loop performance metrics from trend data
 *
 * L7 Application: Analyzes logged trend data to compute key
 * performance indices. Input data is typically from a plant
 * historian (OSIsoft PI, Honeywell PHD, etc.).
 *
 * @param t        Time vector [seconds]
 * @param sp       Setpoint vector
 * @param pv       Process variable vector
 * @param op       Controller output vector
 * @param n        Number of data points
 * @param perf     Output: performance metrics
 * @return 0 on success, -1 on error
 */
int lambda_loop_performance(const double *t,
                             const double *sp,
                             const double *pv,
                             const double *op,
                             int n,
                             loop_performance_t *perf);

/**
 * Detect limit cycling in a control loop
 *
 * L7 Application: Limit cycling (sustained oscillation) is often
 * caused by valve stiction combined with integral action. The
 * oscillation index detects the presence and severity of limit
 * cycles in trend data.
 *
 * Detection method: Autocorrelation analysis. A strong periodic
 * component in the autocorrelation function indicates limit cycling.
 *
 * @param pv    Process variable data
 * @param n     Number of data points
 * @param dt    Sampling interval [seconds]
 * @param osc_index  Output: oscillation index (0 to 1)
 * @param osc_period Output: dominant oscillation period [seconds]
 * @return 0 on success, -1 on error
 */
int lambda_detect_limit_cycle(const double *pv, int n, double dt,
                               double *osc_index, double *osc_period);

/**
 * Estimate actual lambda from closed-loop data
 *
 * L7 Application: After commissioning, the actual closed-loop
 * time constant may differ from the design lambda due to model
 * mismatch. This function estimates the achieved lambda from
 * closed-loop step response data.
 *
 * Method: Fit first-order response to setpoint change data.
 * The time to reach 63.2% of the setpoint change gives the
 * achieved closed-loop time constant.
 *
 * @param t        Time vector
 * @param pv       Process variable (response to SP change)
 * @param n        Number of points
 * @param sp_change_time  Time of setpoint change
 * @param sp_change_mag   Magnitude of setpoint change
 * @return Estimated lambda [seconds], or -1 on error
 */
double lambda_estimate_achieved(const double *t, const double *pv, int n,
                                 double sp_change_time, double sp_change_mag);

/**
 * Valve stiction detection
 *
 * L7 Application: Valve stiction (static friction causing stick-slip
 * motion) is the most common cause of poor loop performance in process
 * plants. It accounts for ~30% of all control loop problems.
 *
 * Stiction detection uses the cross-correlation between PV and OP:
 * a stiction signature shows a characteristic parallelogram pattern
 * in the PV-OP phase plot.
 *
 * @param op      Controller output data [%]
 * @param pv      Process variable data
 * @param n       Number of data points
 * @param stiction_index  Output: 0=healthy, 1=severe stiction
 * @return 0 on success, -1 on error
 */
int lambda_detect_stiction(const double *op, const double *pv, int n,
                            double *stiction_index);

/*===========================================================================
 * L7: Commissioning and Deployment Guidelines
 *===========================================================================*/

/**
 * Pre-commissioning checklist for lambda-tuned controller
 *
 * L7 Application: Systematically verifies that all prerequisites
 * for deploying a lambda-tuned controller are met.
 *
 * Checks:
 * 1. Process model validated (R-squared > 0.9)
 * 2. lambda selection appropriate (lambda/L >= 1.5)
 * 3. Controller gain positive for direct-acting, negative for reverse
 * 4. Integral time > 0 (not integral-only)
 * 5. Derivative time reasonable (not causing excessive noise amplification)
 * 6. Output limits configured (matching actuator range)
 * 7. Anti-windup configured
 * 8. Scan time <= 0.1 * min(lambda, Ti) (Nyquist for control)
 * 9. Alarm limits configured for PV, SP, OP
 * 10. Trend/historian logging enabled for post-commissioning analysis
 *
 * @param setup  Lambda tuning parameters and configuration
 * @return Number of checklist items passed (10 = all passed)
 */
int lambda_commissioning_checklist(const lambda_tuning_result_t *setup);

/**
 * Generate commissioning report with step-by-step procedure
 *
 * L7 Application: Produces a formatted report for the control
 * engineer to follow during commissioning.
 *
 * @param setup   Lambda tuning result
 * @param config  DCS PID block configuration
 * @return 0 on success, -1 on error
 */
int lambda_commissioning_report(const lambda_tuning_result_t *setup,
                                 const dcs_pid_config_t *config);

/*===========================================================================
 * L8: Advanced Industrial Topics
 *===========================================================================*/

/**
 * Adaptive lambda scheduling based on operating point
 *
 * L8 Advanced: Process dynamics often vary with operating point.
 * Gain scheduling adjusts lambda or PID parameters based on a
 * measured scheduling variable (e.g., production rate, plant load).
 *
 * This function determines the appropriate PID parameters for a
 * given operating point using pre-computed lambda schedules.
 *
 * @param base_model     FOPDT model at base operating point
 * @param op_point       Current operating point (fraction of design, 0-2)
 * @param K_schedule     Scheduled K (if known, NULL to estimate)
 * @param T_schedule     Scheduled T (if known, NULL to estimate)
 * @param base_lambda    Lambda at base operating point
 * @param Kc, Ti, Td     Output: scheduled PID parameters
 * @return 0 on success, -1 on error
 */
int lambda_gain_schedule(const fopdt_model_t *base_model,
                          double op_point,
                          const double *K_schedule,
                          const double *T_schedule,
                          double base_lambda,
                          double *Kc, double *Ti, double *Td);

#ifdef __cplusplus
}
#endif

#endif /* LAMBDA_INDUSTRIAL_H */
