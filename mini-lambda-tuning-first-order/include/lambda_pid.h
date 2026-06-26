/**
 * @file lambda_pid.h
 * @brief Lambda-tuned PID Controller Implementation
 *
 * Implements the PID controller with lambda-tuned parameters in
 * all three standard forms (ISA, Parallel, Series). Includes
 * anti-windup, bumpless transfer, setpoint weighting (2DOF),
 * and derivative filtering.
 *
 * Knowledge Levels: L2 Core Concepts, L3 Engineering Structures,
 *                   L5 Algorithms
 *
 * Reference: Astrom, K.J. and Hagglund, T. (1995) "PID Controllers:
 *            Theory, Design, and Tuning", ISA, Chapters 3-4.
 * Reference: Peng, Y., Vrancic, D., and Hanus, R. (1996) "Anti-windup,
 *            bumpless, and conditioned transfer techniques for PID
 *            controllers", IEEE Control Systems, 16(4), pp. 48-57.
 */

#ifndef LAMBDA_PID_H
#define LAMBDA_PID_H

#include "lambda_tuning.h"

#ifdef __cplusplus
extern "C" {
#endif

/*===========================================================================
 * L2: PID Controller State and Configuration
 *===========================================================================*/

/**
 * Anti-windup method enumeration
 *
 * L2 Core Concept: When the controller output saturates (hits u_min or
 * u_max), the integrator continues to accumulate error, causing "windup"
 * - large overshoot and slow recovery when the output comes out of
 * saturation. Anti-windup techniques prevent this.
 *
 * AW_CLAMPING: Stop integration when output is saturated and error
 *   has the same sign as the saturation direction (conditional integration).
 * AW_BACK_CALCULATION: Feed back the difference between saturated and
 *   unsaturated output to the integrator, with tracking time constant Tt.
 *   This is the most common method in DCS (Honeywell, Emerson, Yokogawa).
 * AW_EXTERNAL_RESET: Use an external signal (e.g., downstream controller
 *   output) to reset the integrator. Used in cascade control.
 */
typedef enum {
    AW_CLAMPING          = 0,
    AW_BACK_CALCULATION  = 1,
    AW_EXTERNAL_RESET    = 2
} anti_windup_method_t;

/**
 * PID controller operational mode
 *
 * L2 Core Concept: PID controllers in industrial settings have multiple
 * operating modes that must be managed for safe operation.
 *
 * MODE_AUTO: Normal closed-loop control (SP -> PID -> OP)
 * MODE_MANUAL: Operator directly sets output (PID bypassed)
 * MODE_TRACKING: Output tracks an external signal (used in cascade,
 *                override, and ratio control)
 * MODE_INITIALIZE: Controller initializes, integral term set to
 *                  current output for bumpless transfer.
 */
typedef enum {
    MODE_AUTO        = 0,
    MODE_MANUAL      = 1,
    MODE_TRACKING    = 2,
    MODE_INITIALIZE  = 3
} pid_mode_t;

/**
 * PID Controller State Structure
 *
 * L3 Engineering Structure: Complete state for a digital PID controller.
 * Maintains all internal variables needed for correct operation across
 * sample periods and mode transitions.
 *
 * Key features:
 * - Three PID form support (ISA, parallel, series)
 * - Anti-windup with configurable tracking time constant
 * - Bumpless transfer between modes
 * - Derivative filtering to reduce high-frequency noise amplification
 * - Setpoint weighting for 2DOF control
 * - Output rate limiting
 */
typedef struct {
    /* Controller parameters */
    double Kc;              /**< Controller gain (ISA form)                */
    double Ti;              /**< Integral time [seconds]                   */
    double Td;              /**< Derivative time [seconds]                 */
    double Tf;              /**< Derivative filter time constant [seconds] */
    double N;               /**< Derivative filter coefficient (Tf=Td/N)   */
    double b;               /**< Setpoint weight on proportional [0,1]     */
    double c;               /**< Setpoint weight on derivative [0,1]       */
    double Tt;              /**< Tracking time constant for anti-windup [s]*/

    /* Sampling */
    double Ts;              /**< Sampling period [seconds]                 */
    double Ts_recip;        /**< 1/Ts for efficiency                      */

    /* Controller internals (state variables) */
    double I;               /**< Integral accumulator                     */
    double D;               /**< Filtered derivative value                */
    double y_prev;          /**< Previous process value (for derivative)  */
    double u_prev;          /**< Previous controller output               */
    double v;               /**< Unsaturated output before limits         */
    double u_sat;           /**< Actual (saturated) output                */

    /* Anti-windup state */
    anti_windup_method_t aw_method; /**< Anti-windup method               */
    double tracking_input;  /**< External tracking signal (AW_EXTERNAL)   */

    /* Operational state */
    pid_mode_t mode;        /**< Current operating mode                   */
    int    initialized;     /**< Flag: has controller been initialized?   */

    /* Output limits */
    double u_max;           /**< Maximum output                           */
    double u_min;           /**< Minimum output                           */
    double rate_limit;      /**< Maximum rate of change [output/s] (0=off)*/
    double u_prev_final;    /**< Previous final output (rate limiting)    */
} pid_state_t;

/*===========================================================================
 * L2/L3: PID Controller Core Functions
 *===========================================================================*/

/**
 * Initialize a PID controller state structure
 *
 * L3 Engineering Structure: Proper initialization is critical for
 * bumpless transfer. The integral term is set so that the initial
 * controller output equals the specified manual output.
 *
 * Initialization steps:
 * 1. Validate all parameters (Kc>=0, Ti>0, Td>=0, Ts>0)
 * 2. Set internal states: y_prev = current PV, u_prev = manual_output
 * 3. Set I = manual_output (so P + I + D = manual_output at t=0)
 *    Since P = Kc*(b*SP - PV) and D = 0 (steady state),
 *    I = manual_output - Kc*(b*SP - PV)
 * 4. Set mode to AUTO or MANUAL as specified
 * 5. Configure anti-windup
 *
 * @param state         Output: initialized controller state
 * @param Kc            Controller gain
 * @param Ti            Integral time [seconds]
 * @param Td            Derivative time [seconds]
 * @param Ts            Sampling period [seconds]
 * @param manual_output Initial controller output value
 * @param sp            Initial setpoint
 * @param pv            Initial process value
 * @return 0 on success, -1 on invalid parameters
 */
int lambda_pid_init(pid_state_t *state,
                    double Kc, double Ti, double Td, double Ts,
                    double manual_output, double sp, double pv);

/**
 * Set PID parameters after initialization
 *
 * L3 Engineering Structure: Changing PID parameters online requires
 * careful handling to avoid bumps. When Kc changes, the integral
 * term must be adjusted to keep the controller output continuous.
 *
 * @param state  Controller state to modify
 * @param Kc, Ti, Td  New PID parameters
 * @return 0 on success, -1 on invalid parameters
 */
int lambda_pid_set_params(pid_state_t *state,
                           double Kc, double Ti, double Td);

/**
 * Configure anti-windup
 *
 * L2 Core Concept: Anti-windup configuration is essential for any PID
 * controller operating near saturation limits.
 *
 * Back-calculation tracking time constant Tt:
 *   Tt = sqrt(Ti * Td) is the theoretical optimum (Astrom & Hagglund 1995)
 *   Tt = Ti is commonly used in practice (simpler, more conservative)
 *   Tt = Ti/2 gives faster anti-windup recovery
 *
 * @param state     Controller state
 * @param method    Anti-windup method
 * @param Tt        Tracking time constant [seconds] (for back-calculation)
 */
void lambda_pid_set_anti_windup(pid_state_t *state,
                                 anti_windup_method_t method, double Tt);

/**
 * Set output limits
 *
 * L3 Engineering Structure: Output limits correspond to the physical
 * range of the actuator (e.g., 4-20 mA signal to a control valve, or
 * 0-100% for a VFD speed reference).
 */
void lambda_pid_set_limits(pid_state_t *state,
                            double u_min, double u_max,
                            double rate_limit);

/**
 * Set setpoint weights for 2DOF control
 *
 * L2 Core Concept: Two-degree-of-freedom (2DOF) PID separates the
 * setpoint response from the disturbance response.
 *
 * Control law:
 *   u = Kc * (b*SP - PV) + Kc/Ti * integral(SP-PV) + Kc*Td * d(c*SP - PV)/dt
 *
 * b < 1 reduces overshoot to setpoint changes without affecting
 * disturbance rejection. Typical values: b = 0.3-0.5 for temperature
 * loops, b = 1.0 for flow loops.
 *
 * c = 0 prevents derivative kick on setpoint changes (most common).
 *
 * @param state  Controller state
 * @param b      Setpoint weight on proportional term [0,1]
 * @param c      Setpoint weight on derivative term [0,1]
 */
void lambda_pid_set_setpoint_weights(pid_state_t *state, double b, double c);

/**
 * Compute one PID iteration (ISA form)
 *
 * L5 Algorithm: Discrete-time PID computation using the incremental
 * (velocity) form for the derivative and position form for the integral.
 *
 * ISA form algorithm:
 *   e  = SP - PV
 *   P  = Kc * (b*SP - PV)          [proportional with setpoint weight]
 *   Df = Td/(Td + N*Ts) * D_prev + Kc*Td*N/(Td + N*Ts) * (c*SP - PV - y_prev)
 *        [filtered derivative on measurement to avoid derivative kick]
 *   v  = P + I + Df
 *   u  = saturate(v, u_min, u_max)
 *   I  = I + Kc*Ts/Ti * e + Ts/Tt * (u - v)  [integral with back-calc AW]
 *
 * Complexity: O(1) per call
 *
 * @param state  PID controller state (updated in place)
 * @param sp     Setpoint (desired value)
 * @param pv     Process variable (measured value)
 * @param dt_actual  Actual time since last call [seconds] (or 0 to use Ts)
 * @return Controller output (after saturation and rate limiting)
 */
double lambda_pid_compute_isa(pid_state_t *state, double sp, double pv,
                               double dt_actual);

/**
 * Compute one PID iteration (Parallel form)
 *
 * L5 Algorithm: Direct computation using independent gains.
 *   u = Kp*(b*SP - PV) + I_parallel + Kd * filtered_derivative
 * where I_parallel accumulates Ki*Ts*e.
 *
 * @return Controller output
 */
double lambda_pid_compute_parallel(pid_state_t *state, double sp, double pv,
                                    double dt_actual);

/**
 * Compute one PID iteration (Series form)
 *
 * L5 Algorithm: Series form is implemented by cascading a PI and
 * a PD controller. The PI part:
 *   u_pi = Kc' * (e + 1/Ti' * integral(e))
 * The PD part acts on u_pi (historically) or PV (modern implementations).
 *
 * @return Controller output
 */
double lambda_pid_compute_series(pid_state_t *state, double sp, double pv,
                                  double dt_actual);

/**
 * Change controller mode
 *
 * L3 Engineering Structure: Mode transitions must be bumpless.
 * MODE_AUTO <-> MODE_MANUAL: track manual output in integral term
 * MODE_TRACKING: integral tracks external signal
 *
 * @param state   Controller state
 * @param mode    New operating mode
 * @param track_val  External tracking value (only used for MODE_TRACKING)
 */
void lambda_pid_set_mode(pid_state_t *state, pid_mode_t mode,
                          double track_val);

/**
 * Reset the controller integrator
 *
 * L2 Core Concept: Manual reset of the integral accumulator.
 * Used when the controller has been in MANUAL mode and needs
 * to resume AUTO control from a known state.
 *
 * @param state       Controller state
 * @param bias_value  Value to set the integral term to
 */
void lambda_pid_reset_integrator(pid_state_t *state, double bias_value);

/**
 * Get the current integral term value (for diagnostics)
 */
double lambda_pid_get_integral(const pid_state_t *state);

/**
 * Get the current derivative term value (for diagnostics)
 */
double lambda_pid_get_derivative(const pid_state_t *state);

#ifdef __cplusplus
}
#endif

#endif /* LAMBDA_PID_H */
