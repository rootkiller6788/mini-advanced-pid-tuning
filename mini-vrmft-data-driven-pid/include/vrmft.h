/**
 * =============================================================================
 * mini-vrmft-data-driven-pid -- Virtual Reference Feedback Tuning (VRFT)
 * =============================================================================
 *
 * VRFT (Campi, Lecchini, Savaresi, 2002) is a one-shot data-driven method
 * for controller tuning directly from input-output data, without needing
 * an explicit plant model.
 *
 * Core idea:
 *   Given dataset {u(t), y(t)} from a single experiment, VRFT finds
 *   PID parameters theta = [Kp, Ki, Kd] minimizing:
 *
 *     J(theta) = Sum || u(t) - C(theta,q) * e_L_bar(t) ||^2
 *
 * Reference:
 *   Campi, Lecchini, Savaresi (2002) "Virtual Reference Feedback Tuning"
 *   Automatica, 38(8), 1337-1346.
 *
 *   Astrom & Hagglund (1995) "PID Controllers: Theory, Design, and Tuning"
 *   Ljung (1999) "System Identification: Theory for the User"
 *
 * =============================================================================
 * L1: Definitions
 * L2: Core Concepts
 * L3: Engineering Structures
 * L4: Engineering Laws
 * L5: Algorithms/Methods
 * =============================================================================
 */

#ifndef VRMFT_H
#define VRMFT_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Core Definitions -- PID Controller Parameters
 * ========================================================================= */

/*
 * PID controller, parallel (academic) form:
 *   u(t) = Kp * e(t) + Ki * Integral(e)dt + Kd * de(t)/dt
 *
 * Discrete-time velocity (incremental) form:
 *   Delta_u(t) = Kp*(e(t)-e(t-1)) + Ki*Ts*e(t) + (Kd/Ts)*(e(t)-2e(t-1)+e(t-2))
 */
typedef struct {
    double Kp;    /* Proportional gain [output/error]       */
    double Ki;    /* Integral gain     [output/(error*s)]   */
    double Kd;    /* Derivative gain   [output*s/error]     */
    double Ts;    /* Sampling time (seconds)                */
} VRMFTPIDParams;

/*
 * ISA-standard (industrial) form:
 *   u(t) = Kc * [ e(t) + (1/Ti)*Integral(e)dt + Td * de(t)/dt ]
 *
 * Conversion from parallel form:
 *   Kc = Kp,  Ti = Kp/Ki (Ki>0),  Td = Kd/Kp (Kp>0)
 */
typedef struct {
    double Kc;    /* Controller gain                         */
    double Ti;    /* Integral time, seconds per repeat (s)   */
    double Td;    /* Derivative time (s)                     */
    double Ts;    /* Sampling time (s)                      */
    double N;     /* Derivative filter pole, typical 2..20   */
} VRMFTISAPIDParams;

/*
 * PID state for velocity-form update.
 * Stores error history and integrator for incremental PID.
 *
 * Delta_u(t) = Kp*(e(t)-e(t-1)) + Ki*Ts*e(t)
 *            + (Kd/Ts)*(y_f(t)-2*y_f(t-1)+y_f(t-2))
 *
 * where y_f is filtered PV for derivative-on-measurement mode.
 */
typedef struct {
    double e_prev1;      /* e(t-1)                           */
    double e_prev2;      /* e(t-2)                           */
    double u_prev;       /* u(t-1)                           */
    double yf_prev1;     /* y_f(t-1), filtered measurement   */
    double yf_prev2;     /* y_f(t-2), filtered measurement   */
    double integrator;   /* accumulated integral for pos.form */
    int    initialized;  /* flag after first update call      */
} VRMFTPIDState;

/* =========================================================================
 * L1: Core Definitions -- I/O Dataset Structure
 * ========================================================================= */

/* Maximum samples in a single dataset. VRFT is one-shot, 500-5000 typical. */
#define VRMFT_DATA_MAX 16384

/*
 * Input-output dataset from a single experiment.
 * u(t): manipulated variable (control signal)
 * y(t): process variable (measured output)
 * t[]:  time stamps (seconds), can be NULL
 *
 * Persistence of excitation: N must be >= n_params + 1.
 * A PRBS or multi-step excitation is recommended.
 */
typedef struct {
    double *u;    /* Input signal [N]        */
    double *y;    /* Output signal [N]       */
    double *t;    /* Time vector [N] (opt.)  */
    size_t  N;    /* Number of samples       */
    double  Ts;   /* Sampling interval (s)   */
} VRMFTDataset;

/* =========================================================================
 * L2: Core Concepts -- Virtual Reference Signal
 * ========================================================================= */

/*
 * Virtual reference and associated error.
 *
 * For candidate controller C(theta,q), the virtual reference is the
 * hypothetical setpoint that would have produced u(t) given y(t):
 *
 *   r_v(t) = C^{-1}(theta,q) * u(t) + y(t)
 *
 * Virtual tracking error:
 *   e_v(t) = r_v(t) - y(t) = C^{-1}(theta,q) * u(t)
 *
 * Filtered virtual error e_L_bar(t) is used in the regression.
 */
typedef struct {
    double *rv;    /* Virtual reference signal [N]       */
    double *ev;    /* Virtual tracking error [N]         */
    double *el;    /* Filtered virtual error e_L_bar [N] */
    size_t  N;     /* Signal length                      */
} VRMFTVirtualRef;

/* =========================================================================
 * L5: Configuration and Result Structures
 * ========================================================================= */

/*
 * VRFT configuration.
 *
 * Specifies:
 *   - Desired closed-loop behavior (reference model T_d)
 *   - Controller structure (PI, PID, filtered PID, PI-D)
 *   - Algorithm options (pre-filter, IV, regularization)
 *   - PID gain bounds
 */
typedef struct {
    /* Desired reference model: T_d(s) = exp(-L_d s) / (tau_d s + 1)
     * Discretized with ZOH:
     *   T_d(z) = (1-a) * z^{-1} / (1 - a * z^{-1}), a = exp(-Ts/tau_d)
     */
    double tau_d;          /* desired closed-loop time constant (s)  */
    double L_d;            /* desired closed-loop dead time (s)      */

    /* Controller structure: 0=PI, 1=PID, 2=PID+filter, 3=PI-D */
    int    controller_type;
    double Ts;             /* sampling time override (0=use dataset) */

    /* Pre-filter for bias reduction:
     * 0 = no filter
     * 1 = L-filter: L(z) = ((1-alpha)/(1-alpha*z^{-1}))^2
     * 2 = C-filter: uses controller structure
     */
    int    use_prefilter;
    double filter_alpha;   /* L-filter bandwidth, 0..1 (closer to 1 = tighter) */

    /* Instrumental Variable (IV) for bias correction */
    int    use_iv;
    int    iv_order;       /* auxiliary model order for IV, 1..4 */

    /* Tikhonov regularization:
     * theta* = (Phi^T Phi + lambda * I)^{-1} Phi^T y
     */
    double lambda;

    /* PID gain constraints */
    double Kp_min, Kp_max;
    double Ki_min, Ki_max;
    double Kd_min, Kd_max;
} VRMFTConfig;

/*
 * Statistical diagnosis of the VRFT estimate.
 *
 * Covariance of estimate:
 *   Cov(theta_hat) = sigma^2 * (Phi^T Phi)^{-1}
 *
 * Residual variance:
 *   sigma^2 = || Phi * theta_hat - y ||^2 / (N - p)
 *
 * where p is the number of estimated parameters.
 */
typedef struct {
    double std_Kp;             /* standard error of Kp              */
    double std_Ki;             /* standard error of Ki              */
    double std_Kd;             /* standard error of Kd              */
    double cov_matrix[9];      /* 3x3 covariance matrix (row-major) */
    double sigma2;             /* residual variance estimate        */
    double cond_number;        /* condition number of Phi^T Phi     */
    double r_squared;          /* R^2 goodness-of-fit               */
    double aic;                /* Akaike Information Criterion      */
} VRMFTDiagnosis;

/*
 * Complete VRFT result.
 */
typedef struct {
    VRMFTPIDParams   pid;          /* tuned PID (parallel form) */
    VRMFTISAPIDParams isa;         /* ISA form equivalent       */
    double           J_opt;        /* optimal cost J(theta*)    */
    double           J_initial;    /* initial cost              */
    int              iterations;   /* iterations (1=one-shot)   */
    int              converged;    /* solution valid flag       */
    VRMFTDiagnosis   diag;         /* statistical diagnosis     */
} VRMFTResult;

/* =========================================================================
 * L3: Discrete-Time PID Implementation
 * ========================================================================= */

/* Initialize PID state to zero and mark as initialized. */
void vrmft_pid_state_init(VRMFTPIDState *state);

/*
 * Single-step incremental PID (velocity form).
 *
 * Theory: The incremental PID avoids integral windup naturally and
 * provides bumpless transfer between manual and automatic modes.
 *
 * Derivation from position form u(t):
 *   u(t)   = Kp*e(t) + Ki*Ts*Sum_{k=0}^t e(k) + (Kd/Ts)*(e(t)-e(t-1))
 *   u(t-1) = Kp*e(t-1) + Ki*Ts*Sum_{k=0}^{t-1} e(k) + (Kd/Ts)*(e(t-1)-e(t-2))
 *   => Delta_u = u(t) - u(t-1)
 *              = Kp*(e(t)-e(t-1)) + Ki*Ts*e(t) + (Kd/Ts)*(e(t)-2e(t-1)+e(t-2))
 *
 * Complexity: O(1) per call.
 */
double vrmft_pid_velocity_update(const VRMFTPIDParams *pid,
                                 VRMFTPIDState *state,
                                 double sp, double pv);

/*
 * PID with derivative-on-measurement (PI-D structure).
 *
 * Avoids "derivative kick" on setpoint changes by applying the
 * derivative term to the process variable y(t) rather than the
 * tracking error e(t) = sp - y(t):
 *
 *   Delta_u = Kp*(e(t)-e(t-1)) + Ki*Ts*e(t)
 *           - (Kd/Ts)*(y(t)-2*y(t-1)+y(t-2))
 */
double vrmft_pid_velocity_update_dom(const VRMFTPIDParams *pid,
                                     VRMFTPIDState *state,
                                     double sp, double pv);

/*
 * PID with conditional-integration anti-windup.
 *
 * When the control signal would exceed [u_min, u_max], the
 * integrator update is frozen (back-calculation alternative).
 *
 * Returns the clamped control signal.
 */
double vrmft_pid_velocity_update_antiwindup(const VRMFTPIDParams *pid,
                                            VRMFTPIDState *state,
                                            double sp, double pv,
                                            double u_min, double u_max,
                                            double *u_prev);

/* =========================================================================
 * L5: Core VRFT Algorithm -- Public API
 * ========================================================================= */

/*
 * VRFT one-shot tuning -- main entry point.
 *
 * Pipeline (Campi et al. 2002):
 *   1. Design pre-filter L(z) from reference model T_d(z)
 *   2. Compute filtered virtual error: e_L_bar(t) = L(z)*(T_d^{-1}(z)*y(t)-y(t))
 *   3. Build regression matrix Phi (N x p) from PID basis functions
 *   4. Solve least squares: theta* = argmin || Phi*theta - u ||^2
 *   5. Compute statistical diagnosis (covariance, R^2, AIC)
 *   6. (Optional) IV re-estimation using auxiliary model
 *
 * @param data    I/O dataset, persistently exciting, N >= 2*p
 * @param config  Tuning specification and algorithm options
 * @param result  Output: optimal PID + statistics
 * @return 0 on success, -1 invalid input, -2 numerical failure
 *
 * Complexity: O(N * p^2) where p in {2,3}
 */
int vrmft_tune(const VRMFTDataset *data,
               const VRMFTConfig  *config,
               VRMFTResult        *result);

/*
 * Build regression matrix Phi and target vector phi_u.
 *
 * Controller parameterization:
 *   C(theta,z) = theta_0 * C_0(z) + theta_1 * C_1(z) + theta_2 * C_2(z)
 *
 * Basis functions (PID):
 *   C_0(z) = 1              (proportional)
 *   C_1(z) = Ts/(1-z^{-1})  (integral)
 *   C_2(z) = (1-z^{-1})/Ts  (derivative)
 *
 * Regressors obtained by filtering the virtual error e_L_bar:
 *   phi_0(t) = e_L_bar(t)
 *   phi_1(t) = phi_1(t-1) + Ts * e_L_bar(t)       (integrator)
 *   phi_2(t) = (e_L_bar(t) - e_L_bar(t-1)) / Ts   (differentiator)
 *
 * @param Phi     [out] N x p matrix, row-major, caller-allocated
 * @param phi_u   [out] N-vector (target = u(t)), caller-allocated
 * @param n_params[out] 2 for PI, 3 for PID
 */
int vrmft_build_regression(const VRMFTDataset *data,
                           const VRMFTConfig  *config,
                           double *Phi,
                           double *phi_u,
                           int *n_params);

/*
 * Solve the VRFT least-squares problem.
 *
 * Standard form (Z = NULL):
 *   theta* = (Phi^T Phi + lambda*I)^{-1} Phi^T phi_u
 *
 * IV form (Z != NULL):
 *   theta* = (Z^T Phi)^{-1} Z^T phi_u
 *
 * Uses Cholesky decomposition for the 3x3 or 2x2 system.
 *
 * @param Z      N x p IV matrix (NULL for standard VRFT)
 * @param lambda Tikhonov regularization, >= 0
 * @param p      Number of parameters (2 or 3)
 */
int vrmft_solve_ls(const double *Phi,
                   const double *phi_u,
                   const double *Z,
                   double lambda,
                   size_t N, int p,
                   double *theta);

/*
 * Map VRFT solution theta to PID parameters.
 *
 * Direct mapping:
 *   Kp = theta[0]
 *   Ki = theta[1]
 *   Kd = theta[2] (0 if PI-only, i.e., p == 2)
 *
 * Also computes the ISA form via vrmft_pid_to_isa().
 */
void vrmft_theta_to_pid(const double *theta, int n_params,
                        double Ts,
                        VRMFTPIDParams *pid,
                        VRMFTISAPIDParams *isa);

/*
 * Compute the virtual reference signal for a given controller.
 *
 * r_v(t) = C^{-1}(theta,q) * u(t) + y(t)
 *
 * C^{-1}(theta,q) = 1 / (Kp + Ki*Ts/(1-q^{-1}) + Kd*(1-q^{-1})/Ts)
 *
 * Implemented as a recurrence:
 *   ev(t) = C^{-1}(theta,q) * u(t)
 *   rv(t) = y(t) + ev(t)
 *
 * @param theta   [Kp, Ki, Kd] or [Kp, Ki] for PI
 * @param n_params 2 or 3
 */
int vrmft_compute_virtual_reference(const VRMFTDataset *data,
                                    const double *theta,
                                    int n_params,
                                    VRMFTVirtualRef *vref);

/** Free virtual reference internal arrays. */
void vrmft_vref_free(VRMFTVirtualRef *vref);

/*
 * Simulate closed-loop response with tuned PID controller.
 *
 * Uses the incremental PID form and a FOPDT plant approximation.
 * For evaluation of tuned controllers against step references.
 *
 * @param setpoint Reference trajectory [N]
 * @param y0       Initial process output
 * @param y        [out] Simulated output [N]
 * @param u        [out] Control signal [N] (NULL to skip computation)
 */
void vrmft_simulate_closed_loop(const VRMFTPIDParams *pid,
                                const double *setpoint,
                                double y0,
                                size_t N,
                                double *y,
                                double *u);

/*
 * Simulate a FOPDT plant model.
 *
 *   G(s) = K * exp(-L*s) / (tau * s + 1)
 *
 * Discretized using exact discretization with zero-order hold.
 * The dead-time L is implemented as a delay buffer.
 *
 * @param K   Static gain
 * @param tau Time constant (s)
 * @param L   Dead time (s)
 * @param Ts  Sampling time (s)
 * @param u   Input signal [N]
 * @param y0  Initial output
 * @param y   [out] Output signal [N]
 */
void vrmft_simulate_fopdt(double K, double tau, double L,
                          double Ts,
                          const double *u, double y0,
                          size_t N, double *y);

/*
 * Compute the VRFT cost function J(theta).
 *
 *   J(theta) = (1/N) * Sum_{t=1}^N || u(t) - C(theta,z)*e_L_bar(t) ||^2
 *
 * where e_L_bar(t) = L(z) * (T_d^{-1}(z)*y(t) - y(t))
 *
 * This is the criterion that VRFT approximately minimizes.
 */
double vrmft_compute_cost(const VRMFTDataset *data,
                          const VRMFTConfig  *config,
                          const double *theta,
                          int n_params);

/*
 * Compute the optimal cost from regression residuals.
 *
 *   J_opt = (1/N) * || Phi * theta* - phi_u ||^2
 *
 * Uses the identity:
 *   J_opt = (||phi_u||^2 - theta*^T * (2*Phi^T*phi_u - Phi^T*Phi*theta*)) / N
 */
double vrmft_optimal_cost(const double *Phi,
                          const double *phi_u,
                          const double *theta,
                          size_t N, int p);

/* =========================================================================
 * L1: Configuration and Dataset Utilities
 * ========================================================================= */

/* Return default VRFT configuration. */
VRMFTConfig vrmft_config_default(void);

/* Allocate dataset for N samples. Arrays zero-initialized. */
VRMFTDataset vrmft_dataset_alloc(size_t N);

/* Free dataset internal arrays. */
void vrmft_dataset_free(VRMFTDataset *data);

/*
 * Load dataset from CSV file.
 * Format: t, u, y  (header row optional, # comments)
 * Returns number of samples loaded, -1 on error.
 */
int vrmft_dataset_load_csv(const char *filename,
                           VRMFTDataset *data,
                           double Ts);

/*
 * Generate synthetic dataset from FOPDT plant.
 *
 * Plant: G(s) = K * exp(-L*s) / (tau * s + 1)
 * Excitation: PRBS with amplitude prbs_amp
 * Noise: additive Gaussian N(0, noise_std^2)
 */
int vrmft_dataset_synthetic_fopdt(double K, double tau, double L,
                                  size_t N, double Ts,
                                  double prbs_amp, double noise_std,
                                  VRMFTDataset *data);

/*
 * Generate Pseudo-Random Binary Sequence (PRBS).
 *
 * Uses a 15-bit Linear Feedback Shift Register (LFSR) with
 * polynomial x^15 + x^14 + 1 (maximum-length sequence, period 32767).
 *
 * @param n    Number of samples
 * @param amp  Amplitude (output in {-amp, +amp})
 * @param seed LFSR initial state (0 uses default seed 0x7FFF)
 * @param out  Output array [n], caller-allocated
 */
void vrmft_prbs(size_t n, double amp, uint16_t seed, double *out);

/* =========================================================================
 * L1: Statistical Functions
 * ========================================================================= */

/* Sample mean: mu = (1/N) * Sum x_i */
double vrmft_mean(const double *x, size_t N);

/* Sample variance (unbiased): s^2 = (1/(N-1)) * Sum (x_i - mu)^2 */
double vrmft_variance(const double *x, size_t N);

/* Sample standard deviation: s = sqrt(variance) */
double vrmft_stddev(const double *x, size_t N);

/* Root-mean-square error: RMSE = sqrt( (1/N) * Sum (a_i - b_i)^2 ) */
double vrmft_rmse(const double *a, const double *b, size_t N);

/*
 * Pearson correlation coefficient:
 *   r = Cov(a,b) / (sigma_a * sigma_b)
 */
double vrmft_correlation(const double *a, const double *b, size_t N);

/*
 * Autocorrelation at lag k:
 *   r(k) = (1/(N-k)) * Sum (x_t - mu)*(x_{t+k} - mu) / sigma^2
 */
double vrmft_autocorr(const double *x, size_t N, int lag);

/*
 * Signal-to-Noise Ratio in dB:
 *   SNR = 10 * log10( Var(signal) / Var(signal - noisy) )
 */
double vrmft_snr_db(const double *signal, const double *noisy, size_t N);

/* =========================================================================
 * L1: PID Parameter Conversion
 * ========================================================================= */

/* Convert parallel PID to ISA form. */
void vrmft_pid_to_isa(const VRMFTPIDParams *pid, VRMFTISAPIDParams *isa);

/* Convert ISA to parallel PID form. */
void vrmft_isa_to_pid(const VRMFTISAPIDParams *isa, VRMFTPIDParams *pid);

/*
 * Compute gain margin and phase margin for PID + FOPDT system.
 *
 * Uses the frequency-domain describing function:
 *   Loop gain: L(jw) = G(jw) * C(jw)
 *
 * Gain margin (GM) and phase margin (PM) are computed via
 * numerical search on the Nyquist plot.
 *
 * @param gm [out] Gain margin in dB
 * @param pm [out] Phase margin in degrees
 * @return 0 on success, -1 if search fails
 */
int vrmft_compute_margins(const VRMFTPIDParams *pid,
                          double K, double tau, double L,
                          double *gm, double *pm);

/* =========================================================================
 * L1: Step-Response Performance Metrics
 * ========================================================================= */

/*
 * Integral Squared Error:
 *   ISE = Integral_0^T e(t)^2 dt
 *
 * Trapezoidal approximation:
 *   ISE ~ Ts * Sum_{t=1}^{N-1} 0.5*(e(t)^2 + e(t+1)^2)
 */
double vrmft_ise(const double *sp, const double *y, size_t N, double Ts);

/*
 * Integral Absolute Error:
 *   IAE = Integral_0^T |e(t)| dt
 */
double vrmft_iae(const double *sp, const double *y, size_t N, double Ts);

/*
 * Integral Time-weighted Absolute Error:
 *   ITAE = Integral_0^T t * |e(t)| dt
 */
double vrmft_itae(const double *sp, const double *y, const double *t, size_t N);

/*
 * Total Variation of control signal (control effort smoothness):
 *   TV = Sum_{t=2}^N |u(t) - u(t-1)|
 */
double vrmft_total_variation(const double *u, size_t N);

/* =========================================================================
 * L5: Resampling-Based Methods
 * ========================================================================= */

/*
 * Bootstrap resampling for VRFT confidence intervals.
 *
 * Algorithm (Efron & Tibshirani, 1993):
 *   1. For b = 1 to B:
 *      a. Sample N residuals with replacement
 *      b. Reconstruct pseudo-dataset: y* = Phi*theta_hat + e*
 *      c. Re-run VRFT on pseudo-dataset -> theta_b
 *   2. Compute percentile confidence intervals from {theta_b}
 *
 * This provides non-parametric confidence intervals without assuming
 * normally distributed errors. Essential for industrial applications
 * where noise distributions are often non-Gaussian.
 *
 * @param Phi      N x p regression matrix from original VRFT
 * @param phi_u    N target vector (original u)
 * @param config   VRFT configuration for re-estimation
 * @param theta_hat Original VRFT estimate [p]
 * @param B        Number of bootstrap replicates (200..2000)
 * @param N        Number of samples
 * @param p        Number of parameters
 * @param ci_lower [out] Lower 95% confidence bound [p]
 * @param ci_upper [out] Upper 95% confidence bound [p]
 * @param theta_mean [out] Bootstrap mean estimate [p]
 * @return 0 on success.
 *
 * Complexity: O(B * N * p^2)
 */
int vrmft_bootstrap_ci(const double *Phi, const double *phi_u,
                        const VRMFTConfig *config,
                        const double *theta_hat,
                        int B, size_t N, int p,
                        double *ci_lower, double *ci_upper,
                        double *theta_mean);

/*
 * Compute prediction-error autocorrelation for whiteness testing.
 *
 * Tests H0: residuals are white noise (uncorrelated).
 *
 * For lag k, the normalized autocorrelation:
 *   r_e(k) = (1/(N-k)) * Sum e_t * e_{t+k} / (1/N) * Sum e_t^2
 *
 * Under H0, sqrt(N) * r_e(k) ~ N(0,1) for k > 0.
 * 95% confidence band: |r_e(k)| < 1.96 / sqrt(N)
 *
 * @param residuals Prediction errors [N]
 * @param N         Number of samples
 * @param max_lag   Maximum lag to compute
 * @param acf       [out] Autocorrelation at lags 0..max_lag [max_lag+1]
 * @param ci_upper  [out] Upper 95% confidence bound
 * @param n_outside [out] Count of lags exceeding CI (0 => white noise)
 */
void vrmft_residual_acf(const double *residuals, size_t N, int max_lag,
                         double *acf, double *ci_upper, int *n_outside);

/*
 * Ljung-Box portmanteau test for residual whiteness.
 *
 *   Q = N*(N+2) * Sum_{k=1}^h r_e(k)^2 / (N-k)
 *
 * Under H0 (white noise), Q ~ chi^2(h - p) where p = 0 for raw residuals
 * or p = n_params for fitted residuals.
 *
 * Returns the Q statistic and critical value at alpha = 0.05.
 *
 * @param residuals  Prediction errors [N]
 * @param N          Number of samples
 * @param h          Number of lags to include (typical: 10..25)
 * @param n_params   Degrees of freedom reduction (number of fitted params)
 * @param Q_stat     [out] Ljung-Box Q statistic
 * @param critical   [out] Critical value at alpha = 0.05
 * @return 1 if H0 rejected (residuals not white), 0 if not rejected.
 *
 * Reference: Ljung & Box (1978), Biometrika, 65(2), 297-303.
 */
int vrmft_ljung_box_test(const double *residuals, size_t N, int h,
                          int n_params, double *Q_stat, double *critical);

/*
 * Compute the Durbin-Watson statistic for first-order residual autocorrelation.
 *
 *   DW = Sum_{t=2}^N (e_t - e_{t-1})^2 / Sum_{t=1}^N e_t^2
 *
 * DW ≈ 2 indicates no autocorrelation.
 * DW < 1 indicates positive autocorrelation.
 * DW > 3 indicates negative autocorrelation.
 *
 * Reference: Durbin & Watson (1950), Biometrika, 37(3/4), 409-428.
 */
double vrmft_durbin_watson(const double *residuals, size_t N);

/*
 * Compute cross-correlation between residuals and input for
 * closed-loop model validation.
 *
 * Under valid model, residuals e(t) must be uncorrelated with
 * past inputs u(t-k) for all k >= 0.
 *
 *   r_{eu}(k) = Cov(e_t, u_{t-k}) / (sigma_e * sigma_u)
 *
 * 95% confidence band: |r_{eu}(k)| < 1.96 / sqrt(N - k)
 *
 * @param residuals Prediction errors [N]
 * @param input     Input signal [N]
 * @param N         Number of samples
 * @param max_lag   Maximum lag (positive = e vs past u)
 * @param xcf       [out] Cross-correlation [max_lag+1]
 * @param ci_upper  [out] Upper 95% CI bound
 * @param n_outside [out] Count exceeding CI (0 => valid model)
 */
void vrmft_cross_correlation_test(const double *residuals,
                                   const double *input, size_t N,
                                   int max_lag,
                                   double *xcf, double *ci_upper,
                                   int *n_outside);

/*
 * Compute frequency response of a PID controller.
 *
 *   C(jω) = Kp + Ki/(jω) + jω*Kd  (parallel form, continuous-time)
 *
 * Magnitude: |C(jω)| = sqrt(Kp^2 + (Kd*ω - Ki/ω)^2)
 * Phase:     arg(C(jω)) = atan2(Kd*ω - Ki/ω, Kp)
 *
 * @param pid     PID parameters
 * @param omega   Frequency vector [n_freq] (rad/s)
 * @param n_freq  Number of frequency points
 * @param mag     [out] Magnitude response [n_freq]
 * @param phase   [out] Phase response in degrees [n_freq]
 */
void vrmft_pid_freq_response(const VRMFTPIDParams *pid,
                              const double *omega, size_t n_freq,
                              double *mag, double *phase);

/*
 * Compute sensitivity and complementary sensitivity functions
 * for a PID-controlled FOPDT system.
 *
 * Loop gain:     L(jω) = G(jω) * C(jω)
 * Sensitivity:   S(jω) = 1 / (1 + L(jω))
 * Comp. Sens.:   T(jω) = L(jω) / (1 + L(jω))
 *
 * S represents disturbance rejection (small = good).
 * T represents reference tracking (≈ 1 in bandwidth).
 * The identity S + T = 1 holds at all frequencies.
 *
 * @param pid    PID parameters
 * @param K,tau,L FOPDT plant parameters
 * @param omega  Frequency vector [n_freq] (rad/s)
 * @param n_freq Number of frequency points
 * @param S_mag  [out] |S(jω)| [n_freq]
 * @param T_mag  [out] |T(jω)| [n_freq]
 */
void vrmft_sensitivity_functions(const VRMFTPIDParams *pid,
                                  double K, double tau, double L,
                                  const double *omega, size_t n_freq,
                                  double *S_mag, double *T_mag);

/*
 * Find the gain crossover frequency (where |L(jω)| = 1) and
 * phase crossover frequency (where arg(L(jω)) = -π).
 *
 * Uses bisection search for guaranteed convergence.
 *
 * @param pid      PID parameters
 * @param K,tau,L  FOPDT plant parameters
 * @param w_gc     [out] Gain crossover frequency (rad/s), -1 if not found
 * @param w_pc     [out] Phase crossover frequency (rad/s), -1 if not found
 * @param bandwidth [out] Closed-loop bandwidth = w_gc (rad/s)
 * @return 0 on success.
 */
int vrmft_find_crossover_frequencies(const VRMFTPIDParams *pid,
                                      double K, double tau, double L,
                                      double *w_gc, double *w_pc,
                                      double *bandwidth);

/*
 * Compute Harris index (normalized performance index) for
 * control loop performance assessment.
 *
 * The Harris index compares achieved output variance to the
 * minimum achievable variance (from time-delay analysis):
 *
 *   eta = sigma_MV^2 / sigma_y^2
 *
 * where sigma_MV^2 is the minimum variance achievable given
 * the process dead time (feedback invariant term), and
 * sigma_y^2 is the actual output variance.
 *
 * eta ∈ (0, 1]; eta ≈ 1 means the controller achieves
 * near-minimum-variance performance.
 *
 * The minimum variance is estimated from an AR model of the
 * output, extracting the first d impulse response coefficients
 * (where d = ceil(L/Ts) is the dead time in samples).
 *
 * Reference: Harris (1989), Can. J. Chem. Eng., 67(5), 856-861.
 *
 * @param y      Output signal [N] (under regulatory control, sp constant)
 * @param N      Number of samples
 * @param L      Process dead time (s)
 * @param Ts     Sampling time (s)
 * @param ar_order AR model order for minimum-variance estimation (5..20)
 * @return Harris index eta in (0, 1]. -1 on error.
 */
double vrmft_harris_index(const double *y, size_t N,
                           double L, double Ts, int ar_order);

/*
 * Compute controller fragility: the maximum allowable relative perturbation
 * in each PID gain that preserves closed-loop stability.
 *
 * A controller is "fragile" if small gain variations can destabilize
 * the system. This is an important practical consideration because real
 * implementations have finite precision and component tolerances.
 *
 * For each gain g in {Kp, Ki, Kd}, perturb by factor (1+delta) and
 * (1-delta), checking stability margins at each point.
 *
 * The fragility metric is the smallest |delta| that causes GM < 0 or PM < 0.
 *
 * Reference: Keel & Bhattacharyya (1997), IEEE Trans. Autom. Control,
 *            42(8), 1098-1105. "Robust, fragile, or optimal?"
 *
 * @param pid       Nominal PID parameters
 * @param K,tau,L   FOPDT plant parameters
 * @param min_delta Minimum perturbation to test (e.g., 0.01 = 1%)
 * @param max_delta Maximum perturbation to test (e.g., 2.0 = 200%)
 * @param steps     Number of steps in bisection search
 * @param frag_Kp   [out] Minimum |delta| for Kp that violates stability
 * @param frag_Ki   [out] Minimum |delta| for Ki
 * @param frag_Kd   [out] Minimum |delta| for Kd
 * @return 0 on success. Small values (<0.1) indicate fragile controller.
 */
int vrmft_controller_fragility(const VRMFTPIDParams *pid,
                                double K, double tau, double L,
                                double min_delta, double max_delta,
                                int steps,
                                double *frag_Kp, double *frag_Ki,
                                double *frag_Kd);

#ifdef __cplusplus
}
#endif

#endif /* VRMFT_H */