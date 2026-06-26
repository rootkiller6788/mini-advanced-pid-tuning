/**
 * @file lambda_tuning.h
 * @brief Core Lambda Tuning definitions for first-order processes
 *
 * Lambda tuning (Dahlin, 1968) is a model-based PID tuning method that
 * specifies the desired closed-loop time constant lambda. For a
 * first-order-plus-dead-time (FOPDT) process, the controller parameters
 * are derived by pole-placement or IMC (Internal Model Control) principles.
 *
 * Reference: Dahlin, E.B. (1968) "Designing and Tuning Digital Controllers"
 *            Instruments and Control Systems, 41(6), pp. 77-83.
 * Reference: Skogestad, S. (2003) "Simple Analytic Rules for Model
 *            Reduction and PID Controller Tuning", JPC, 13(4), pp. 291-309.
 * Reference: Astrom, K.J. and Hagglund, T. (1995) "PID Controllers:
 *            Theory, Design, and Tuning", ISA.
 *
 * Knowledge Levels: L1 Definitions, L2 Core Concepts,
 *                   L3 Engineering Structures, L4 Engineering Laws,
 *                   L5 Algorithms/Methods
 */

#ifndef LAMBDA_TUNING_H
#define LAMBDA_TUNING_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*===========================================================================
 * L1: Core Definitions - Process Types and FOPDT Model
 *===========================================================================*/

/**
 * Process type classification for tuning strategy selection.
 *
 * L1 Definition: Process dynamics fundamentally determine which tuning
 * rules apply. Self-regulating processes (most flow, temperature loops)
 * reach steady state after a step. Integrating processes (level with pump
 * discharge) ramp indefinitely. Unstable processes (exothermic reactors
 * with positive feedback) require stabilization before tuning.
 * Inverse response processes (boiler drum level with shrink/swell) have
 * initial dynamics opposite to final direction.
 */
typedef enum {
    PROCESS_SELF_REGULATING  = 0,
    PROCESS_INTEGRATING      = 1,
    PROCESS_UNSTABLE         = 2,
    PROCESS_INVERSE_RESPONSE = 3
} process_type_t;

/**
 * First-Order Plus Dead Time (FOPDT) Model
 *
 * L1 Definition: The FOPDT model is the industry-standard process model
 * for PID tuning, capturing ~80% of industrial process dynamics.
 *
 * Transfer function: G(s) = K * exp(-L*s) / (T*s + 1)
 *
 * K = static gain: delta_y_ss / delta_u (change in PV per change in OP)
 * T = time constant: time to reach 63.2% of final value (after dead time)
 * L = apparent dead time: transport delay + higher-order lag approximation
 *
 * The FOPDT model underlies Lambda, IMC, SIMC, Ziegler-Nichols,
 * Cohen-Coon, and CHR tuning rules. It is the single most important
 * model in industrial process control.
 *
 * Reference: Seborg, Edgar, Mellichamp (2016) "Process Dynamics
 * and Control", 4th ed., Chapter 6.
 */
typedef struct {
    double K;       /**< Static process gain [PV units / OP units]         */
    double T;       /**< Time constant [seconds]                            */
    double L;       /**< Apparent dead time [seconds]                       */
    double bias;    /**< Steady-state operating bias [PV units]            */
    double y0;      /**< Initial output value before step test [PV units]  */
    double u0;      /**< Initial input value before step test [OP units]   */
} fopdt_model_t;

/**
 * Lambda Tuning Design Specification
 *
 * L1 Definition: lambda (desired closed-loop time constant) is the
 * primary design parameter in lambda tuning. It directly controls
 * the speed-robustness trade-off.
 *
 * lambda_ratio = lambda / L is the key robustness indicator:
 *   lambda/L = 1.0  => aggressive servo control (GM ~2.0, Ms ~1.7-2.0)
 *   lambda/L = 2.0  => moderate, recommended default (GM ~3.0, Ms ~1.4-1.6)
 *   lambda/L = 3.0  => robust regulatory (GM ~4.0, Ms ~1.3-1.5)
 *
 * Setpoint weights (b, c) implement 2-degree-of-freedom (2DOF) control:
 *   u = Kc * (b*r - y) + Kc/Ti * integral(e) + Kc*Td * (c*r - y)/dt
 *   b,c in [0,1]; b=1,c=0 gives standard 1DOF; b<1 reduces overshoot
 */
typedef struct {
    double lambda;              /**< Desired closed-loop time constant [s]  */
    double lambda_ratio;        /**< lambda/L robustness ratio             */
    int    use_derivative;      /**< Flag: 0 = PI, 1 = PID                 */
    double derivative_alpha;    /**< Derivative filter factor (typ. 0.1)   */
    double setpoint_weight_b;   /**< Setpoint weight on proportional [0,1] */
    double setpoint_weight_c;   /**< Setpoint weight on derivative [0,1]   */
} lambda_design_t;

/**
 * PID Controller Parameters in Three Standard Forms
 *
 * L3 Engineering Structure: Three PID forms are used across industry.
 * Conversion between them is essential for DCS/PLC portability.
 *
 * ISA (Standard / Non-interacting / Ideal) form:
 *   C(s) = Kc * (1 + 1/(Ti*s) + Td*s)
 *   Honeywell Experion, Yokogawa CENTUM, Emerson DeltaV
 *
 * Parallel (Independent gains) form:
 *   C(s) = Kp + Ki/s + Kd*s
 *   Siemens SIMATIC S7, DeltaV (selectable), some PLCs
 *
 * Series (Interacting / Classical) form:
 *   C(s) = Kc' * (1 + 1/(Ti'*s)) * (1 + Td'*s)
 *   Rockwell ControlLogix PIDE, legacy Foxboro, pneumatic controllers
 *
 * Reference: Astrom & Hagglund (1995), Chapter 3.
 */
typedef struct {
    /* ISA form */
    double Kc_isa;      /**< Controller gain (dimensionless or PV/OP)       */
    double Ti_isa;      /**< Integral/Reset time [seconds]                  */
    double Td_isa;      /**< Derivative/Rate time [seconds]                 */
    double N_isa;       /**< Derivative filter: Tf = Td/N (N typically 8-20)*/

    /* Parallel form */
    double Kp;          /**< Proportional gain                              */
    double Ki;          /**< Integral gain [1/seconds]                      */
    double Kd;          /**< Derivative gain [seconds]                      */

    /* Series form */
    double Kc_series;   /**< Controller gain (series)                       */
    double Ti_series;   /**< Integral time (series) [seconds]               */
    double Td_series;   /**< Derivative time (series) [seconds]             */
} pid_params_t;

/**
 * Lambda Tuning Result with Quality Assessment
 *
 * L2 Concept: Every control design must be assessed for robustness.
 * Key metrics:
 *   - Gain margin > 6 dB (factor 2): absolute minimum
 *   - Phase margin > 45 degrees
 *   - Ms (max sensitivity) < 1.7: robust (Astrom criterion)
 *   - Mt (max complementary sensitivity) < 1.3
 *   - lambda/L >= 1.5: meets lambda tuning guideline
 */
typedef struct {
    pid_params_t    pid;            /**< Computed PID parameters            */
    double          gain_margin;    /**< Gain margin [dB]                   */
    double          phase_margin;   /**< Phase margin [degrees]             */
    double          lambda_over_L;  /**< lambda/L robustness ratio         */
    double          Ms;             /**< Maximum sensitivity |S|_inf        */
    double          Mt;             /**< Maximum complementary sensitivity  */
    double          closed_loop_T;  /**< Achieved closed-loop time constant  */
    const char     *recommendation; /**< Textual robustness assessment      */
} lambda_tuning_result_t;

/**
 * Step Response Data for Process Identification
 *
 * L2 Concept: The process reaction curve (open-loop step response)
 * is the primary input for empirical FOPDT model identification.
 * Data includes time, output (PV), and input (OP/MV) vectors
 * sampled at uniform intervals.
 */
typedef struct {
    double *time;           /**< Time vector [seconds]                     */
    double *output;         /**< Process variable (PV) vector              */
    double *input;          /**< Manipulated variable (OP/MV) vector       */
    int     n_samples;      /**< Number of samples                        */
    double  dt;             /**< Sampling interval [seconds]              */
    double  step_magnitude; /**< Magnitude of step in input               */
    double  start_time;     /**< Time when step was applied [seconds]     */
} step_response_t;

/**
 * Closed-Loop Simulation Configuration
 *
 * L2 Concept: Before deploying tuning parameters, closed-loop
 * simulation verifies performance and stability. Configuration
 * includes process model, controller, and simulation settings.
 */
typedef struct {
    fopdt_model_t   process;        /**< Process model                     */
    pid_params_t    controller;     /**< Controller parameters             */
    double          setpoint;       /**< Target setpoint value             */
    double          sim_time;       /**< Total simulation time [seconds]   */
    double          sim_dt;         /**< Simulation time step [seconds]    */
    int             enable_aw;      /**< Enable anti-windup (1=yes)        */
    double          u_min;          /**< Controller output lower limit     */
    double          u_max;          /**< Controller output upper limit     */
    double          noise_std;      /**< Measurement noise std deviation   */
} sim_config_t;

/**
 * Closed-Loop Simulation Result with Performance Indices
 *
 * L2 Concept: Simulation output includes time-domain performance
 * indices standard in process control:
 *   - IAE (Integral of Absolute Error): penalizes all errors equally
 *   - ISE (Integral of Squared Error): penalizes large errors heavily
 *   - ITAE (Integral of Time*|Error|): penalizes persistent errors
 *   - TV (Total Variation): measures control signal smoothness
 *   - Settling time: time to stay within +/-5% of setpoint
 *   - Overshoot: maximum percentage exceedance of setpoint
 */
typedef struct {
    double *t;              /**< Time vector                              */
    double *y;              /**< Process output (PV)                      */
    double *u;              /**< Controller output (OP/MV)                */
    double *r;              /**< Setpoint (SP)                            */
    double *e;              /**< Error (SP - PV)                          */
    int     n_steps;        /**< Number of simulation steps               */
    double  IAE;            /**< Integral of Absolute Error               */
    double  ISE;            /**< Integral of Squared Error                */
    double  ITAE;           /**< Integral of Time-weighted Abs Error      */
    double  TV;             /**< Total Variation of control signal        */
    double  settling_time;  /**< Settling time (+/-5%) [seconds]          */
    double  overshoot_pct;  /**< Maximum overshoot [percent]              */
} sim_result_t;

/*===========================================================================
 * L4: Lambda Tuning Core Formulas (Engineering Laws)
 *===========================================================================*/

/**
 * Lambda tuning for PI controller (Dahlin, 1968)
 *
 * L4 Fundamental Law / L5 Algorithm.
 *
 * Formulas:
 *   Kc = T / (K * (lambda + L))
 *   Ti = T
 *
 * Derivation: Desired CLTF = 1/(lambda*s + 1). For FOPDT process
 * G(s) = K*exp(-L*s)/(T*s + 1) with PI controller C(s) = Kc*(1 + 1/(Ti*s)),
 * solve C = (1/G) * [CLTF_desired / (1 - CLTF_desired)].
 *
 * With 1st-order Taylor approximation exp(-L*s) ~ 1 - L*s:
 *   C(s) = (T*s + 1)/(K*(1 - L*s)) * 1/(lambda*s)
 *        ~ (T*s + 1)/(K*lambda*s) * (1 + L*s) for small L*s
 *        = T/(K*(lambda+L)) + 1/(K*(lambda+L)*s)
 *
 * Equating to PI form:
 *   Kc = T/(K*(lambda+L))
 *   Ti = T
 *
 * @param model   FOPDT model (K>0, T>0, L>=0 required)
 * @param lambda  Desired closed-loop time constant (>0 required)
 * @param Kc      Output: proportional gain
 * @param Ti      Output: integral time [seconds]
 * @return 0 on success, -1 if parameters invalid (K<=0, T<=0, lambda<=0)
 */
int lambda_tuning_pi(const fopdt_model_t *model, double lambda,
                     double *Kc, double *Ti);

/**
 * Lambda tuning for PID controller (Dahlin, 1968)
 *
 * L4 Fundamental Law / L5 Algorithm.
 *
 * Formulas (half-rule dead time apportionment):
 *   Kc = (T + L/2) / (K * (lambda + L/2))
 *   Ti = T + L/2
 *   Td = (T * L) / (2*T + L)
 *
 * When L/T > 0.2, PID provides better disturbance rejection.
 * When L/T < 0.2, PI suffices (integral action handles lag).
 *
 * Reference: Astrom & Hagglund (1995), Section 7.4.
 *
 * @param model   FOPDT model (K>0, T>0, L>=0 required)
 * @param lambda  Desired closed-loop time constant (>0 required)
 * @param Kc      Output: proportional gain
 * @param Ti      Output: integral time [seconds]
 * @param Td      Output: derivative time [seconds]
 * @return 0 on success, -1 if parameters invalid
 */
int lambda_tuning_pid(const fopdt_model_t *model, double lambda,
                      double *Kc, double *Ti, double *Td);

/**
 * Complete lambda tuning with full quality assessment
 *
 * L4-L5 Combined: Performs the complete lambda tuning workflow:
 * 1. Compute PID parameters based on design spec (PI or PID form)
 * 2. Convert to all three PID forms
 * 3. Estimate robustness metrics (GM, PM, Ms, Mt)
 * 4. Assess achieved closed-loop time constant
 * 5. Provide textual recommendation
 *
 * @param model   FOPDT process model
 * @param design  Lambda design specification
 * @param result  Output: populated tuning result with all metrics
 * @return 0 on success, -1 on error (invalid params)
 */
int lambda_tuning_full(const fopdt_model_t *model,
                       const lambda_design_t *design,
                       lambda_tuning_result_t *result);

/**
 * Verify lambda tuning robustness against industry guidelines
 *
 * L4 Engineering Rule: The lambda/L ratio is the primary robustness
 * indicator for lambda-tuned controllers.
 *
 * Decision thresholds:
 *   lambda/L >= 1.5  => robust design, return 1
 *   1.0 <= lambda/L < 1.5 => marginal, return 0
 *   lambda/L < 1.0   => too aggressive, return -1
 *
 * @param result  Lambda tuning result to verify
 * @return 1=robust, 0=marginal, -1=aggressive
 */
int lambda_verify_robustness(const lambda_tuning_result_t *result);

/*===========================================================================
 * L3: PID Form Conversions (Engineering Structures)
 *===========================================================================*/

/**
 * Convert ISA parameters to Parallel form
 *
 * L3 Engineering Structure.
 *
 * Equations:
 *   Kp = Kc_isa
 *   Ki = Kc_isa / Ti_isa
 *   Kd = Kc_isa * Td_isa
 *
 * Corresponds to Siemens SIMATIC S7 PID block (CONT_C).
 *
 * @param isa  ISA form parameters (Ti_isa must be > 0)
 * @param Kp, Ki, Kd  Output parallel form parameters
 */
void lambda_convert_isa_to_parallel(const pid_params_t *isa,
                                    double *Kp, double *Ki, double *Kd);

/**
 * Convert Parallel parameters to ISA form
 *
 * L3 Engineering Structure.
 *
 * Equations:
 *   Kc_isa = Kp
 *   Ti_isa = Kp / Ki    (Ki > 0 required)
 *   Td_isa = Kd / Kp    (Kp > 0 required)
 *
 * @param Kp, Ki, Kd  Parallel form parameters
 * @param Kc_isa, Ti_isa, Td_isa  Output ISA form parameters
 */
void lambda_convert_parallel_to_isa(double Kp, double Ki, double Kd,
                                    double *Kc_isa, double *Ti_isa,
                                    double *Td_isa);

/**
 * Convert ISA parameters to Series form
 *
 * L3 Engineering Structure.
 *
 * The conversion is realizable only when Ti_isa >= 4*Td_isa:
 *   F = 0.5 * (1 + sqrt(1 - 4*Td_isa/Ti_isa))
 *   Kc_series = Kc_isa * F
 *   Ti_series = Ti_isa * F
 *   Td_series = Ti_isa * (1 - F)
 *
 * When Ti < 4*Td, the series form has complex zeros and cannot
 * be exactly realized as a cascade PI * PD structure.
 *
 * Reference: Astrom & Hagglund (1995), Eq. 3.21-3.23.
 *
 * @param isa     Input ISA form parameters
 * @param series  Output series form parameters
 * @return 0 on success, -1 if conversion not realizable (Ti < 4*Td)
 */
int lambda_convert_isa_to_series(const pid_params_t *isa,
                                  pid_params_t *series);

/*===========================================================================
 * L1/L2: Memory Management and Core Utility Functions
 *===========================================================================*/

/** Allocate and initialize a FOPDT model. Returns NULL on invalid params. */
fopdt_model_t *lambda_fopdt_create(double K, double T, double L);
void           lambda_fopdt_free(fopdt_model_t *model);

/** Allocate step response data arrays. Returns NULL on alloc failure. */
step_response_t *lambda_step_allocate(int n_samples);
void             lambda_step_free(step_response_t *sr);

/** Allocate simulation result arrays. Returns NULL on alloc failure. */
sim_result_t *lambda_sim_result_allocate(int n_steps);
void           lambda_sim_result_free(sim_result_t *sr);

/**
 * Analytical FOPDT step response at time t
 *
 * L2 Core Concept: The closed-form solution of the FOPDT ODE
 *   T * dy/dt + y = K * u(t - L)
 * for a step input du applied at t=0 is:
 *   y(t) = y0 + K*du * (1 - exp(-max(0, t-L)/T))
 *
 * This is the canonical process reaction curve used in all
 * graphical identification methods.
 *
 * @param model  FOPDT model parameters
 * @param t      Time at which to evaluate [seconds]
 * @param du     Step magnitude in input (u - u0)
 * @return Process output at time t
 */
double lambda_fopdt_step_response(const fopdt_model_t *model,
                                   double t, double du);

/**
 * Generate complete FOPDT step response curve analytically
 *
 * L2 Core Concept: Computes the process output at each time sample
 * using the analytical solution. Useful for verifying identification
 * algorithms and generating test data.
 *
 * @param model          FOPDT model
 * @param step_magnitude Magnitude of step change in input
 * @param dt             Sampling interval [seconds]
 * @param n_samples      Number of time samples
 * @param sr             Output: populated step_response_t structure
 * @return 0 on success, -1 on error
 */
int lambda_generate_step_curve(const fopdt_model_t *model,
                                double step_magnitude,
                                double dt, int n_samples,
                                step_response_t *sr);

/**
 * Recommend lambda based on dead time and desired robustness
 *
 * L4 Engineering Guideline: lambda should be chosen as a multiple
 * of the process dead time L:
 *   robustness_level 1 (aggressive): lambda = 1.0 * L
 *   robustness_level 2 (moderate):   lambda = 2.0 * L
 *   robustness_level 3 (robust):     lambda = 3.0 * L
 *
 * For integrating processes, lambda should be based on the
 * integrating gain rather than dead time.
 *
 * @param L                  Process dead time [seconds]
 * @param robustness_level   Desired robustness (1, 2, or 3)
 * @return Recommended lambda [seconds], or -1 if L<=0 or invalid level
 */
double lambda_recommend_from_L(double L, int robustness_level);

/*===========================================================================
 * L5: Additional Tuning Algorithms and Analysis Methods
 *===========================================================================*/

/**
 * Skogestad SIMC PI tuning (Skogestad, 2003)
 *
 * L5 Algorithm: The SIMC (Simple IMC) rules are the most widely
 * adopted analytical PI tuning rules in the process industries.
 *
 * Formulas:
 *   Kc = (1/K) * T / (tau_c + L)
 *   Ti = min(T, 4*(tau_c + L))
 *
 * Key innovation: The min() on Ti caps the integral time for
 * lag-dominant processes (large T), preventing integral windup
 * and excessive overshoot.
 *
 * tau_c (desired closed-loop time constant) = lambda.
 *
 * Reference: Skogestad, S. (2003) "Simple analytic rules for model
 * reduction and PID controller tuning", J. Process Control, 13, 291-309.
 *
 * @param model   FOPDT model
 * @param lambda  Desired closed-loop time constant (SIMC tau_c)
 * @param Kc, Ti  Output PI parameters
 * @return 0 on success, -1 on error
 */
int lambda_skogestad_simc_pi(const fopdt_model_t *model, double lambda,
                             double *Kc, double *Ti);

/**
 * IMC-based PID for first-order processes
 *
 * L5 Algorithm: Internal Model Control (IMC) design procedure for
 * PID controller synthesis. IMC provides a unified framework that
 * includes lambda tuning as a special case.
 *
 * Procedure:
 * 1. Factorize process: G = G_plus * G_minus
 *    (G_plus = minimum phase, G_minus = all-pass = exp(-L*s))
 * 2. Design IMC controller: Q = G_plus_inv * F
 *    where F = 1/(lambda*s + 1)^n is the IMC filter
 * 3. Convert to feedback: C = Q / (1 - G*Q)
 * 4. Approximate as PID using Taylor/Pade expansions
 *
 * filter_n = 1 yields PI structure
 * filter_n = 2 yields PID structure
 *
 * Reference: Morari, M. and Zafiriou, E. (1989) "Robust Process
 * Control", Prentice Hall.
 *
 * @param model     FOPDT model
 * @param lambda    IMC filter time constant
 * @param filter_n  Filter order (1 or 2)
 * @param Kc, Ti, Td  Output PID parameters
 * @return 0 on success, -1 on error
 */
int lambda_imc_pid(const fopdt_model_t *model, double lambda,
                   int filter_n, double *Kc, double *Ti, double *Td);

/**
 * Chien-Hrones-Reswick (CHR) tuning for comparison (1952)
 *
 * L5 Algorithm: CHR provides setpoint and disturbance rejection
 * variants with specified overshoot (0% or 20%).
 *
 * CHR is used here as a comparison baseline against lambda tuning
 * to illustrate the performance-robustness trade-off in PID design.
 *
 * Formulas (PI, setpoint tracking, 0% overshoot):
 *   Kc = 0.35 * T / (K * L)
 *   Ti = 1.2 * T
 *
 * Formulas (PI, disturbance rejection, 0% overshoot):
 *   Kc = 0.6 * T / (K * L)
 *   Ti = 4.0 * L
 *
 * PID formulas provide derivative action for processes with
 * significant dead time.
 *
 * @param model      FOPDT model (L must be > 0 for CHR)
 * @param mode       0 = setpoint tracking, 1 = disturbance rejection
 * @param overshoot  0 = 0% overshoot (conservative), 1 = 20% overshoot
 * @param Kc, Ti, Td Output PID/PI parameters (Td=0 if L/T < 0.2)
 * @return 0 on success, -1 on error
 */
int lambda_chr_tuning(const fopdt_model_t *model, int mode, int overshoot,
                      double *Kc, double *Ti, double *Td);

/**
 * Characterize closed-loop second-order dynamics
 *
 * L5 Analysis: For a PI-controlled FOPDT process, the approximate
 * closed-loop transfer function from setpoint to output can be
 * modeled as a second-order system:
 *   G_cl_approx(s) = wn^2 / (s^2 + 2*zeta*wn*s + wn^2) * exp(-L_eff*s)
 *
 * From the analytical derivation with 1st-order Taylor approximation
 * of the dead time, the damping ratio zeta and natural frequency wn
 * can be estimated from Kc, Ti, and the FOPDT parameters.
 *
 * @param model  FOPDT process model
 * @param Kc     Controller proportional gain
 * @param Ti     Controller integral time [seconds]
 * @param zeta   Output: estimated damping ratio
 * @param wn     Output: estimated natural frequency [rad/s]
 */
void lambda_closed_loop_dynamics(const fopdt_model_t *model,
                                  double Kc, double Ti,
                                  double *zeta, double *wn);

/**
 * Estimate the maximum sensitivity Ms for a given tuning
 *
 * L5 Analysis: Ms = max_omega |S(j*omega)| where
 * S(j*omega) = 1 / (1 + G(j*omega)*C(j*omega))
 *
 * For lambda-tuned PI control of a FOPDT process, Ms can be
 * approximated analytically:
 *   Ms ~ 1 + 0.5 * L / lambda
 *
 * Ms < 1.7 is the Astrom robustness criterion for industrial
 * PID controllers.
 *
 * Reference: Astrom, K.J. et al. (1998) "Towards intelligent
 * PID control", Automatica, 28(1), pp. 1-9.
 *
 * @param model  FOPDT model
 * @param Kc     Controller gain
 * @param Ti     Integral time [seconds]
 * @return Estimated Ms value, or -1 on error
 */
double lambda_estimate_Ms(const fopdt_model_t *model,
                           double Kc, double Ti);

/**
 * Find lambda that achieves a target maximum sensitivity Ms
 *
 * L5 Algorithm: Solves the inverse problem - given a desired
 * robustness level (target Ms), find the lambda that provides it.
 *
 * Uses bisection search on lambda in [0.5*L, 10*L]:
 * 1. Set lo = 0.5*L, hi = 10*L
 * 2. While (hi - lo) > tolerance:
 *      mid = (lo + hi) / 2
 *      Compute PI params for lambda = mid
 *      Estimate Ms for these params
 *      If Ms_est > target: lo = mid (need larger lambda)
 *      Else: hi = mid (lambda is large enough)
 * 3. Return (lo + hi) / 2
 *
 * Typical Ms targets: 1.4 (robust) to 2.0 (aggressive).
 *
 * @param model      FOPDT model
 * @param target_Ms  Desired maximum sensitivity (1.4 to 2.0 typical)
 * @param Kc, Ti     Output: resulting PI parameters
 * @return Lambda value found [seconds], or -1 on failure
 */
double lambda_from_Ms_target(const fopdt_model_t *model,
                              double target_Ms,
                              double *Kc, double *Ti);

/** Print a formatted tuning report to stdout */
void lambda_print_tuning_report(const lambda_tuning_result_t *result);

#ifdef __cplusplus
}
#endif

#endif /* LAMBDA_TUNING_H */
