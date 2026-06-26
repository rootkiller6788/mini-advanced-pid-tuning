/**
 * @file lambda_discrete.h
 * @brief Discrete-Time Lambda Tuning and PID Implementation
 *
 * Provides discrete-time (z-domain) PID formulations derived from
 * lambda tuning principles. Covers position form, incremental
 * (velocity) form, and sampling time selection guidelines.
 *
 * Knowledge Levels: L3 Engineering Structures, L5 Algorithms
 *
 * Reference: Astrom, K.J. and Wittenmark, B. (1997)
 *            "Computer-Controlled Systems", 3rd ed., Prentice Hall.
 * Reference: Isermann, R. (1989) "Digital Control Systems",
 *            2nd ed., Springer-Verlag.
 * Reference: Dahlin, E.B. (1968) "Designing and Tuning Digital
 *            Controllers", Instruments and Control Systems.
 */

#ifndef LAMBDA_DISCRETE_H
#define LAMBDA_DISCRETE_H

#include "lambda_tuning.h"

#ifdef __cplusplus
extern "C" {
#endif

/*===========================================================================
 * L3: Discrete-Time PID Controller Structures
 *===========================================================================*/

/**
 * Discrete PID form enumeration
 *
 * L3 Engineering Structure: Digital PID can be implemented in
 * several mathematically equivalent but numerically different forms.
 *
 * FORM_POSITION: Output = P + I + D (absolute value)
 *   u(k) = Kc*e(k) + Kc*Ts/Ti * sum(e(i)) + Kc*Td/Ts * (e(k)-e(k-1))
 *   Used when output directly drives actuator (valve positioner).
 *
 * FORM_INCREMENTAL: Output = delta_u (velocity form)
 *   delta_u(k) = Kc*(e(k)-e(k-1)) + Kc*Ts/Ti*e(k)
 *              + Kc*Td/Ts*(e(k)-2*e(k-1)+e(k-2))
 *   u(k) = u(k-1) + delta_u(k)
 *   Advantage: no integral windup accumulator, natural bumpless transfer,
 *   used in most PLC implementations.
 *
 * FORM_DERIVATIVE_ON_MEASUREMENT: Derivative acts on -y, not e.
 *   Avoids derivative kick on setpoint changes.
 *   u(k) = Kc*(b*SP-y(k)) + I(k) - Kc*Td/Ts*(y(k)-y(k-1))
 *   Honeywell Experion, Emerson DeltaV default implementation.
 */
typedef enum {
    FORM_POSITION               = 0,
    FORM_INCREMENTAL            = 1,
    FORM_DERIVATIVE_ON_MEASURE  = 2
} discrete_pid_form_t;

/**
 * Discrete-time PID state
 *
 * L3 Engineering Structure: Complete state for a digital PID
 * controller designed for PLC/DCS implementation with fixed
 * scan time.
 */
typedef struct {
    /* Tuning parameters */
    double Kc;
    double Ti;
    double Td;
    double Tf;          /**< Derivative filter time constant */
    double Ts;          /**< Sampling period (scan time) [seconds] */
    double N;           /**< Derivative filter coefficient */

    /* Coefficients (pre-computed for efficiency) */
    double a0;          /**< Proportional coefficient             */
    double a1;          /**< Integral coefficient                */
    double a2;          /**< Derivative coefficient              */
    double b1;          /**< Filter coefficient for derivative   */
    double aw_coeff;    /**< Anti-windup back-calculation coeff  */

    /* State variables */
    double e_prev;      /**< Previous error [k-1]                */
    double e_prev2;     /**< Error [k-2] (for incremental form)  */
    double y_prev;      /**< Previous PV for derivative on meas  */
    double u_prev;      /**< Previous output                     */
    double I;           /**< Integral accumulator                */
    double D_filt;      /**< Filtered derivative value           */
    double u_sat_prev;  /**< Previous saturated output           */

    /* Configuration */
    discrete_pid_form_t form;
    double u_min;
    double u_max;
    int    aw_enabled;
    double Tt;          /**< Tracking time constant for anti-windup */
    double b;           /**< Setpoint weight proportional         */
    double c;           /**< Setpoint weight derivative           */

    /* Diagnostics */
    int    saturated_hi;
    int    saturated_lo;
    int    saturated_count;
} discrete_pid_t;

/*===========================================================================
 * L5: Discrete PID Computation
 *===========================================================================*/

/**
 * Initialize discrete PID controller
 *
 * L3/L5: Pre-computes coefficients for efficient real-time execution.
 * The coefficient form reduces the per-sample computation to a few
 * multiplications and additions.
 *
 * Position form coefficients:
 *   a0 = Kc                       (P gain)
 *   a1 = Kc * Ts / Ti             (I gain)
 *   a2 = Kc * Td / Ts             (D gain)
 *   b1 = Tf / (Tf + Ts)           (derivative filter)
 *
 * Incremental form coefficients:
 *   a0 = Kc * (1 + Ts/Ti + Td/Ts)
 *   a1 = -Kc * (1 + 2*Td/Ts)
 *   a2 = Kc * Td/Ts
 *
 * Anti-windup back-calculation coefficient:
 *   aw_coeff = Ts / Tt
 *
 * @param dp    Output: initialized discrete PID structure
 * @param Kc, Ti, Td, Ts  PID tuning and sampling
 * @param form  Discrete implementation form
 * @return 0 on success, -1 on error
 */
int lambda_discrete_pid_init(discrete_pid_t *dp,
                              double Kc, double Ti, double Td,
                              double Ts, discrete_pid_form_t form);

/**
 * Configure discrete PID limits and anti-windup
 *
 * @param dp       Discrete PID state
 * @param u_min    Minimum output
 * @param u_max    Maximum output
 * @param Tt       Tracking time constant for back-calculation
 */
void lambda_discrete_pid_config(discrete_pid_t *dp,
                                 double u_min, double u_max, double Tt);

/**
 * Compute one discrete PID iteration (position form)
 *
 * L5 Algorithm:
 *   e = SP - PV
 *   P = Kc * (b*SP - PV)      [with setpoint weight]
 *   D_raw = (Td*(PV_prev - PV) + Tf*D_prev) / (Tf + Ts)  [filtered deriv on meas]
 *   v = P + I + D_raw
 *   u = clamp(v, u_min, u_max)
 *
 *   if aw_enabled:
 *     I += a1*e + aw_coeff*(u - v)   [back-calculation AW]
 *   else:
 *     I += a1*e
 *
 * @param dp   Discrete PID state (updated in place)
 * @param sp   Setpoint
 * @param pv   Process variable (measurement)
 * @return Controller output u(k)
 */
double lambda_discrete_pid_position(discrete_pid_t *dp, double sp, double pv);

/**
 * Compute one discrete PID iteration (incremental/velocity form)
 *
 * L5 Algorithm:
 *   e = SP - PV
 *   delta_u = Kc*(e - e_prev) + Kc*Ts/Ti*e
 *           + Kc*Td/Ts*(e - 2*e_prev + e_prev2)
 *   u = u_prev + delta_u
 *   u = clamp(u, u_min, u_max)
 *
 * The incremental form inherently provides bumpless transfer:
 * switching from MANUAL to AUTO simply continues from the current
 * output, since only delta_u is computed.
 *
 * Anti-windup: In the incremental form, saturation is handled by
 * simply not integrating further. If u saturates, delta_u cannot
 * push it further.
 *
 * @param dp   Discrete PID state
 * @param sp   Setpoint
 * @param pv   Process variable
 * @return Controller output u(k)
 */
double lambda_discrete_pid_incremental(discrete_pid_t *dp,
                                        double sp, double pv);

/**
 * Compute the desired closed-loop pole for deadbeat-like control
 *
 * L5: The discrete-time equivalent of lambda tuning places the
 * dominant closed-loop pole at z = exp(-Ts/lambda).
 *
 * For Dahlin's controller:
 *   z_desired = exp(-Ts / lambda)
 *
 * The discrete PID parameters can be derived to achieve this
 * closed-loop pole location for a FOPDT process with known Ts.
 *
 * @param lambda  Desired continuous-time closed-loop time constant [s]
 * @param Ts      Sampling period [s]
 * @return Closed-loop pole location in z-plane
 */
double lambda_discrete_cl_pole(double lambda, double Ts);

/**
 * Design discrete lambda-tuned PID using Dahlin's method
 *
 * L5 Algorithm: Dahlin's (1968) method is the original discrete-time
 * lambda tuning approach. For a FOPDT process with sampling time Ts:
 *
 * Process pulse transfer function (with ZOH):
 *   G(z) = K * (1 - exp(-Ts/T)) * z^(-d-1) / (1 - exp(-Ts/T)*z^(-1))
 *   where d = floor(L/Ts) is the discrete dead time
 *
 * Desired closed-loop pulse transfer function:
 *   H(z) = (1 - exp(-Ts/lambda)) * z^(-d-1) / (1 - exp(-Ts/lambda)*z^(-1))
 *
 * Controller: C(z) = (1/G(z)) * H(z) / (1 - H(z))
 *
 * This yields a digital PID structure whose parameters depend on
 * K, T, L, lambda, and Ts.
 *
 * @param model   FOPDT process model
 * @param lambda  Desired closed-loop time constant [s]
 * @param Ts      Sampling period [s]
 * @param dp      Output: initialized discrete PID with Dahlin parameters
 * @return 0 on success, -1 on error
 */
int lambda_dahlin_discrete_design(const fopdt_model_t *model,
                                   double lambda, double Ts,
                                   discrete_pid_t *dp);

/**
 * Sampling time selection guidelines
 *
 * L3 Engineering Rule: The sampling period Ts must be chosen
 * to balance control performance against computational load.
 *
 * For PID control:
 *   Ts <= Td / 10          (Nyquist for derivative action)
 *   Ts <= L / 3            (capture dead time dynamics)
 *   Ts <= T_cl / 10        (10 samples per closed-loop time constant)
 *
 * Typical industrial practice:
 *   Flow loops:     Ts = 0.1 - 0.5 s
 *   Pressure loops: Ts = 0.2 - 1.0 s
 *   Level loops:    Ts = 1   - 5   s
 *   Temperature:    Ts = 1   - 10  s
 *   Composition:    Ts = 10  - 60  s
 *
 * @param model       FOPDT model
 * @param lambda      Desired closed-loop time constant [s]
 * @return Recommended sampling period [s], or -1 on error
 */
double lambda_recommend_sampling(const fopdt_model_t *model,
                                  double lambda);

/**
 * Convert continuous-time lambda-tuned PID to discrete coefficients
 *
 * L5: Discretization using Tustin's (bilinear) transform:
 *   s = (2/Ts) * (z-1)/(z+1)
 *
 * Applied to C(s) = Kc*(1 + 1/(Ti*s) + Td*s):
 *   P term: unchanged
 *   I term: Kc*Ts/(2*Ti) * (z+1)/(z-1)  [Tustin integration]
 *   D term: 2*Kc*Td/Ts * (z-1)/(z+1)    [Tustin differentiation]
 *
 * Resulting difference equation:
 *   u(k) = u(k-1) + a0*e(k) + a1*e(k-1) + a2*e(k-2)
 *
 * With coefficients:
 *   a0 = Kc * (1 + Ts/(2*Ti) + 2*Td/Ts)
 *   a1 = Kc * (-1 + Ts/(2*Ti) - 4*Td/Ts)
 *   a2 = Kc * (2*Td/Ts)
 *
 * @param Kc, Ti, Td  Continuous-time PID parameters
 * @param Ts          Sampling period [s]
 * @param a0, a1, a2  Output: discrete difference equation coefficients
 */
void lambda_tustin_discretize(double Kc, double Ti, double Td, double Ts,
                               double *a0, double *a1, double *a2);

/**
 * Run closed-loop simulation with discrete PID
 *
 * L6: Simulates the discrete-time PID controller with the FOPDT
 * process. The discrete controller runs at fixed sampling period Ts,
 * while the process is simulated with higher temporal resolution
 * using Euler integration.
 *
 * @param config  Simulation configuration
 * @param dp      Discrete PID controller state
 * @param result  Output: simulation result
 * @return 0 on success, -1 on error
 */
int lambda_simulate_discrete_closed_loop(const sim_config_t *config,
                                          discrete_pid_t *dp,
                                          sim_result_t *result);

#ifdef __cplusplus
}
#endif

#endif /* LAMBDA_DISCRETE_H */
