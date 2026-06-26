/**
 * @file ift_controller.h
 * @brief IFT Controller Parameterization — PID and General Controller Structures
 *
 * Module: mini-iterative-feedback-tuning
 * Knowledge Coverage: L1 Definitions, L2 Core Concepts, L3 Engineering Structures
 *
 * In IFT, the controller is a parameterized transfer function C(s, rho) or
 * C(z, rho). The gradient experiments require computing the sensitivity of
 * closed-loop signals to parameter changes, which involves dC/d(rho_j).
 *
 * For a PID controller:
 *   C(s, rho) = Kp * (1 + 1/(Ti*s) + Td*s/(1 + Td/N * s))
 *   rho = [Kp, Ki, Kd]  where Ki = Kp/Ti, Kd = Kp*Td
 *
 * Sensitivity functions (for gradient experiment signal generation):
 *   dC/dKp = 1
 *   dC/dKi = 1/s        (integral channel)
 *   dC/dKd = s/(1+Td*s/N) (derivative channel with filter)
 *
 * For discrete-time IFT with sampling time Ts:
 *   The controller is discretized using Tustin (bilinear) or forward Euler.
 *
 * Reference:
 *   Hjalmarsson et al., "Iterative feedback tuning," Control Systems, 1998.
 *   Astrom & Hagglund, "PID Controllers: Theory, Design, and Tuning," 1995.
 */

#ifndef IFT_CONTROLLER_H
#define IFT_CONTROLLER_H

#include "ift_core.h"
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L1: Controller Type Definitions
 * ------------------------------------------------------------------------- */

/** Controller structure types for IFT parameterization */
typedef enum {
    IFT_CTRL_PID_PARALLEL = 0,   /**< C(s)=Kp + Ki/s + Kd*s */
    IFT_CTRL_PID_SERIES = 1,     /**< C(s)=Kc*(1+1/(Ti*s))*(1+Td*s) */
    IFT_CTRL_PID_IDEAL = 2,      /**< C(s)=Kp*(1+1/(Ti*s)+Td*s) */
    IFT_CTRL_PI_ONLY = 3,        /**< C(s)=Kp + Ki/s */
    IFT_CTRL_PD_ONLY = 4,        /**< C(s)=Kp + Kd*s */
    IFT_CTRL_LEAD_LAG = 5,       /**< C(s)=K*(1+T1*s)/(1+T2*s) */
    IFT_CTRL_GENERIC = 6,        /**< User-defined parameterization */
    IFT_CTRL_FIR = 7             /**< FIR-based controller C(q)=sum(b_i*q^{-i}) */
} ift_controller_type_t;

/** PID discretization method */
typedef enum {
    IFT_DISC_EULER_FORWARD = 0,  /**< Forward Euler: s → (z-1)/Ts */
    IFT_DISC_EULER_BACKWARD = 1, /**< Backward Euler: s → (z-1)/(z*Ts) */
    IFT_DISC_TUSTIN = 2,         /**< Tustin/Bilinear: s → 2/Ts*(z-1)/(z+1) */
    IFT_DISC_ZOH = 3,            /**< Zero-Order Hold (exact step-invariant) */
    IFT_DISC_MPZ = 4             /**< Matched Pole-Zero mapping */
} ift_discretization_t;

/* ---------------------------------------------------------------------------
 * L1: PID Parameter Limits
 * ------------------------------------------------------------------------- */

/** Physically reasonable PID parameter bounds */
#define IFT_KP_MAX              1e6
#define IFT_KP_MIN              0.0
#define IFT_KI_MAX              1e8
#define IFT_KI_MIN              0.0
#define IFT_KD_MAX              1e6
#define IFT_KD_MIN              0.0
#define IFT_TI_MAX              1e6
#define IFT_TI_MIN              1e-6
#define IFT_TD_MAX              1e6
#define IFT_TD_MIN              0.0
#define IFT_N_MAX               50.0  /**< Derivative filter coefficient */

/* ---------------------------------------------------------------------------
 * L2: Controller State for Discrete-Time Simulation
 * ------------------------------------------------------------------------- */

/**
 * PID controller internal state for discrete-time execution.
 *
 * Stores past error and output values needed for incremental computation.
 */
typedef struct {
    double e_k;                   /**< Current error */
    double e_k1;                  /**< Previous error (k-1) */
    double e_k2;                  /**< Error from k-2 (for derivative) */
    double u_k;                   /**< Current control output */
    double u_k1;                  /**< Previous control output (for anti-windup) */
    double i_k;                   /**< Integral accumulator */
    double d_k;                   /**< Derivative term */

    /* Anti-windup tracking */
    double u_sat;                 /**< Saturated output */
    double u_min;                 /**< Lower saturation limit */
    double u_max;                 /**< Upper saturation limit */
    double tracking_gain;         /**< Back-calculation gain Kb */
    int windup_active;            /**< 1 if integrator is being clamped */
} ift_pid_state_t;

/* ---------------------------------------------------------------------------
 * L2: Discrete-Time PID Controller Structure
 * ------------------------------------------------------------------------- */

/**
 * Discrete-time PID controller definition for IFT.
 *
 * The parallel form is:
 *   U(z) = [Kp + Ki*Ts/(z-1) + Kd*(z-1)/(Ts*z)] * E(z)
 *
 * Using Tustin approximation for integration and Euler for derivative.
 */
typedef struct {
    ift_controller_type_t type;
    ift_discretization_t discretization;
    double Kp;                    /**< Proportional gain */
    double Ki;                    /**< Integral gain (inverse time) */
    double Kd;                    /**< Derivative gain (time) */
    double Ti;                    /**< Integral time constant */
    double Td;                    /**< Derivative time constant */
    double N;                     /**< Derivative filter coefficient (D-term lag) */
    double Ts;                    /**< Sampling time */
    double b;                     /**< Setpoint weight on proportional term */
    double c;                     /**< Setpoint weight on derivative term */

    /* Pre-computed coefficients for efficient evaluation */
    double a0;                    /**< Output coefficient for e(k) */
    double a1;                    /**< Output coefficient for e(k-1) */
    double a2;                    /**< Output coefficient for e(k-2) */
    double b1;                    /**< Output coefficient for u(k-1) */
} ift_pid_controller_t;

/* ---------------------------------------------------------------------------
 * L2: Generic Parameterized Controller
 * ------------------------------------------------------------------------- */

/**
 * Generic controller structure for arbitrary linear parameterizations.
 *
 * C(z, rho) = sum_{j=1}^{n} rho_j * F_j(z)
 *
 * where F_j(z) are basis transfer functions (e.g., 1, 1/s, s for PID).
 *
 * The sensitivity function for parameter rho_j is simply F_j(z).
 */
typedef struct {
    uint8_t num_params;
    double Ts;

    /* For each basis function F_j(z), store numerator and denominator
     * coefficients of a 2nd-order discrete transfer function:
     * F_j(z) = (b0_j + b1_j*z^{-1} + b2_j*z^{-2}) /
     *          (1 + a1_j*z^{-1} + a2_j*z^{-2})
     *
     * The parameter vector rho multiplies these basis functions.
     */
    double num_coeffs[IFT_MAX_PARAMETERS][3];  /**< b0, b1, b2 per param */
    double den_coeffs[IFT_MAX_PARAMETERS][2];  /**< a1, a2 per param */

    /* Controller interconnection: parallel sum of weighted basis functions */
    double control_output;
} ift_generic_controller_t;

/* ---------------------------------------------------------------------------
 * L3: Controller API — PID
 * ------------------------------------------------------------------------- */

/**
 * ift_pid_init: Initialize discrete PID controller from parameters.
 *
 * Converts continuous-time PID to difference equation form:
 *   u(k) = a0*e(k) + a1*e(k-1) + a2*e(k-2) + b1*u(k-1)
 *
 * With Tustin discretization:
 *   Ki_Ts = Kp*Ts/(2*Ti)
 *   Kd_Ts = Kp*2*Td/(2*Td + N*Ts)
 *
 * The pre-computed coefficients enable efficient per-sample execution
 * with only 4 multiplications and 3 additions.
 */
int ift_pid_init(ift_pid_controller_t *pid, ift_controller_type_t type,
                  double Kp, double Ki, double Kd, double Ts, double N);

/**
 * ift_pid_compute: Evaluate one step of discrete PID control.
 *
 * Implements the incremental PID form with anti-windup and derivative
 * filtering for robust numerical behavior.
 *
 * Algorithm:
 *   1. Compute error e(k) = r - y (with setpoint weighting if configured)
 *   2. Update proportional, integral, derivative terms
 *   3. Apply anti-windup via back-calculation
 *   4. Apply output saturation
 *   5. Update state for next step
 */
double ift_pid_compute(ift_pid_controller_t *pid, ift_pid_state_t *state,
                        double setpoint, double measurement);

/**
 * ift_pid_compute_batch: Evaluate PID on entire signal vectors.
 *
 * Convenience function to run PID over arrays of setpoints and
 * measurements, producing full control signal vector.
 *
 * @return 0 on success, -1 if output pointer is NULL
 */
int ift_pid_compute_batch(ift_pid_controller_t *pid,
                           const double *setpoint,
                           const double *measurement,
                           double *control_output,
                           uint32_t n_samples);

/**
 * ift_pid_params_to_vector: Extract PID params into IFT parameter vector.
 *
 * Maps controller gains to rho = [Kp, Ki, Kd] for optimization.
 */
void ift_pid_params_to_vector(const ift_pid_controller_t *pid,
                               ift_param_vector_t *rho);

/**
 * ift_pid_vector_to_params: Update PID from IFT parameter vector.
 *
 * Inverse mapping: rho = [Kp, Ki, Kd] → pid->Kp, pid->Ki, pid->Kd
 */
int ift_pid_vector_to_params(ift_pid_controller_t *pid,
                              const ift_param_vector_t *rho);

/* ---------------------------------------------------------------------------
 * L3: Controller Basis Function Evaluation
 * ------------------------------------------------------------------------- */

/**
 * ift_controller_sensitivity: Evaluate controller sensitivity dC/drho_j.
 *
 * For the j-th parameter, computes the signal:
 *   s_j(t) = (dC/drho_j) * e(t)
 *
 * where e(t) is the error signal from the normal experiment.
 * This is used to generate the special reference for gradient experiments.
 *
 * For PID:
 *   dC/dKp * e = e(t)
 *   dC/dKi * e = Ts * sum_{k=0}^{t} e(k)
 *   dC/dKd * e = (e(t) - e(t-1)) / Ts
 */
int ift_controller_sensitivity(const ift_pid_controller_t *pid,
                                const double *error,
                                double *sensitivity[IFT_MAX_PARAMETERS],
                                uint32_t n_samples,
                                uint8_t num_params);

/**
 * ift_controller_sensitivity_filtered: Apply user filter to sensitivity signals.
 *
 * Optional L(z) pre-filter on sensitivity signals for variance reduction.
 * L(z) is typically a low-pass filter with cutoff near the closed-loop
 * bandwidth to suppress high-frequency noise in gradient estimates.
 */
int ift_controller_sensitivity_filtered(const ift_pid_controller_t *pid,
                                         const double *error,
                                         double *sensitivity[IFT_MAX_PARAMETERS],
                                         const double *filter_num,
                                         const double *filter_den,
                                         uint32_t filter_order,
                                         uint32_t n_samples,
                                         uint8_t num_params);

/**
 * ift_pid_reset_state: Reset PID internal state to zero initial conditions.
 */
void ift_pid_reset_state(ift_pid_state_t *state);

/**
 * ift_pid_state_init: Initialize PID state with default values.
 */
void ift_pid_state_init(ift_pid_state_t *state, double u_min, double u_max);

/**
 * ift_generic_controller_init: Initialize a generic parameterized controller.
 *
 * Sets up basis functions F_j(z) for arbitrary linear parameterizations.
 * Each F_j is a 2nd-order discrete transfer function.
 */
int ift_generic_controller_init(ift_generic_controller_t *gc,
                                 const double (*basis_num)[3],
                                 const double (*basis_den)[2],
                                 uint8_t num_params, double Ts);

#ifdef __cplusplus
}
#endif

#endif /* IFT_CONTROLLER_H */
