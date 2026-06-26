/**
 * @file lambda_analysis.h
 * @brief Robustness Analysis and Frequency Domain Methods
 *
 * Provides analysis tools for evaluating lambda-tuned controller
 * performance: stability margins, sensitivity functions, frequency
 * response, Nyquist analysis, and performance trade-off curves.
 *
 * Knowledge Levels: L4 Engineering Laws, L5 Algorithms,
 *                   L6 Canonical Problems, L8 Advanced Topics
 *
 * Reference: Skogestad, S. and Postlethwaite, I. (2005)
 *            "Multivariable Feedback Control", 2nd ed., Wiley.
 * Reference: Astrom, K.J. and Hagglund, T. (2006)
 *            "Advanced PID Control", ISA.
 */

#ifndef LAMBDA_ANALYSIS_H
#define LAMBDA_ANALYSIS_H

#include "lambda_tuning.h"

#ifdef __cplusplus
extern "C" {
#endif

/*===========================================================================
 * L4: Frequency Response and Stability Margins
 *===========================================================================*/

/**
 * Frequency response point (complex number representation)
 *
 * L4 Engineering Law: Frequency response G(j*omega) characterizes
 * how a system responds to sinusoidal inputs at frequency omega.
 * The magnitude |G(j*omega)| and phase angle(G(j*omega)) together
 * determine stability margins.
 */
typedef struct {
    double omega;       /**< Frequency [rad/s]                             */
    double magnitude;   /**< Magnitude |G(j*omega)|                        */
    double phase_deg;   /**< Phase angle [degrees]                        */
    double real;        /**< Real part                                     */
    double imag;        /**< Imaginary part                                */
} freq_point_t;

/**
 * Stability margins
 *
 * L4 Fundamental Law: Gain margin (GM) and phase margin (PM) are the
 * primary robustness measures for SISO feedback systems.
 *
 * Gain Margin: GM = 1 / |G(j*w_pc)*C(j*w_pc)|
 *   where w_pc is the phase crossover frequency (phase = -180 deg)
 *   GM > 2 (6 dB) is minimum acceptable; GM > 3 (9.5 dB) is robust
 *
 * Phase Margin: PM = 180 + angle(G(j*w_gc)*C(j*w_gc))
 *   where w_gc is the gain crossover frequency (|G*C| = 1)
 *   PM > 45 deg is minimum acceptable; PM > 60 deg is robust
 *
 * Delay Margin: DM = PM / w_gc
 *   Additional delay the system can tolerate before instability.
 */
typedef struct {
    double gain_margin;         /**< Gain margin [absolute, not dB]        */
    double gain_margin_dB;      /**< Gain margin [dB]                      */
    double phase_margin_deg;    /**< Phase margin [degrees]                */
    double phase_margin_rad;    /**< Phase margin [radians]                */
    double delay_margin;        /**< Delay margin [seconds]                */
    double w_pc;                /**< Phase crossover frequency [rad/s]     */
    double w_gc;                /**< Gain crossover frequency [rad/s]      */
    double stability_grade;     /**< 0=unstable, 1=marginal, 2=acceptable, 3=robust */
} stability_margins_t;

/**
 * Nyquist analysis data
 *
 * L4 Engineering Law: The Nyquist stability criterion states that
 * a closed-loop system is stable iff the Nyquist plot of L(s) = G(s)C(s)
 * encircles the -1 point N = P times counterclockwise, where P is the
 * number of open-loop unstable poles.
 *
 * For stable open-loop processes (P=0), this reduces to:
 * the Nyquist plot must not encircle the -1 point.
 */
typedef struct {
    freq_point_t *points;   /**< Nyquist curve points (frequency sweep)    */
    int           n_points; /**< Number of frequency points                */
    int           N;        /**< Number of encirclements of -1 (Nyquist)   */
    int           P;        /**< Number of open-loop RHP poles             */
    int           stable;   /**< 1 = closed-loop stable, 0 = unstable      */
    double        mod_margin; /**< Modulus margin (min dist to -1)         */
} nyquist_data_t;

/*===========================================================================
 * L5: Sensitivity and Robustness Analysis Functions
 *===========================================================================*/

/**
 * Compute FOPDT frequency response at a given frequency
 *
 * L4/L5: G(j*omega) = K * exp(-j*omega*L) / (j*omega*T + 1)
 *
 *   |G| = K / sqrt(1 + (omega*T)^2)
 *   angle(G) = -omega*L - atan(omega*T)  [radians]
 *
 * @param model   FOPDT model
 * @param omega   Frequency [rad/s]
 * @param fp      Output: frequency response point
 */
void lambda_fopdt_freq_response(const fopdt_model_t *model,
                                 double omega, freq_point_t *fp);

/**
 * Compute PI controller frequency response
 *
 * L4/L5: C(j*omega) = Kc * (1 + 1/(j*omega*Ti))
 *   C(j*omega) = Kc * (1 - j/(omega*Ti))
 *
 *   |C| = Kc * sqrt(1 + 1/(omega*Ti)^2)
 *   angle(C) = -atan(1/(omega*Ti))
 *
 * @param Kc     Proportional gain
 * @param Ti     Integral time [seconds]
 * @param omega  Frequency [rad/s]
 * @param fp     Output: frequency response point
 */
void lambda_pi_freq_response(double Kc, double Ti, double omega,
                              freq_point_t *fp);

/**
 * Compute PID controller frequency response
 *
 * L4/L5: C(j*omega) = Kc*(1 + 1/(j*omega*Ti) + j*omega*Td)
 *
 *   |C| = Kc*sqrt((1-1/(omega*Ti)+omega*Td)^2?, no...
 *   C = Kc + Kc/(j*omega*Ti) + Kc*j*omega*Td
 *   |C| = Kc * sqrt(1 + (omega*Td - 1/(omega*Ti))^2)
 *   angle(C) = atan(omega*Td - 1/(omega*Ti))
 *
 * @param Kc, Ti, Td  PID parameters
 * @param omega  Frequency [rad/s]
 * @param fp     Output: frequency response point
 */
void lambda_pid_freq_response(double Kc, double Ti, double Td,
                               double omega, freq_point_t *fp);

/**
 * Compute open-loop frequency response L(j*omega) = G(j*omega)*C(j*omega)
 *
 * L4: The loop transfer function L(s) = G(s)*C(s) determines
 * closed-loop stability and performance.
 *
 * @param model  Process model
 * @param Kc     Controller gain
 * @param Ti     Integral time
 * @param omega  Frequency [rad/s]
 * @param fp     Output: frequency response point
 */
void lambda_loop_freq_response(const fopdt_model_t *model,
                                double Kc, double Ti,
                                double omega, freq_point_t *fp);

/**
 * Compute stability margins by frequency sweep
 *
 * L5 Algorithm: Sweeps frequency to find gain and phase crossover
 * points, then computes GM, PM, and delay margin.
 *
 * Algorithm:
 * 1. Generate logarithmically spaced frequency grid
 * 2. Compute L(j*omega_i) at each frequency
 * 3. Find w_pc: omega where phase crosses -180 deg (interpolate)
 * 4. Find w_gc: omega where magnitude crosses 1 (0 dB, interpolate)
 * 5. GM = 1 / |L(j*w_pc)|
 * 6. PM = 180 + angle(L(j*w_gc))
 * 7. DM = PM / w_gc (in radians)
 *
 * @param model       FOPDT model
 * @param Kc          Controller gain
 * @param Ti          Integral time [seconds]
 * @param n_freqs     Number of frequency points
 * @param w_min       Minimum frequency [rad/s]
 * @param w_max       Maximum frequency [rad/s]
 * @param margins     Output: stability margins
 * @return 0 on success, -1 on error
 */
int lambda_stability_margins(const fopdt_model_t *model,
                              double Kc, double Ti,
                              int n_freqs, double w_min, double w_max,
                              stability_margins_t *margins);

/**
 * Compute sensitivity function S(j*omega) = 1 / (1 + L(j*omega))
 *
 * L4/L8: The sensitivity function S(s) is the transfer function
 * from output disturbance to process output. Its maximum magnitude
 * Ms = ||S||_inf is the primary robustness measure.
 *
 * For good robustness: Ms < 1.7 (Astrom criterion)
 * For good performance: Ms < 1.4
 *
 * @param model  FOPDT model
 * @param Kc, Ti Controller parameters
 * @param omega  Frequency [rad/s]
 * @param fp     Output: S(j*omega) frequency point
 */
void lambda_sensitivity_response(const fopdt_model_t *model,
                                  double Kc, double Ti,
                                  double omega, freq_point_t *fp);

/**
 * Compute complementary sensitivity T(j*omega) = L/(1+L)
 *
 * L4/L8: The complementary sensitivity T(s) is the transfer function
 * from setpoint to output. Its maximum Mt = ||T||_inf indicates
 * the worst-case amplification of setpoint changes.
 *
 * Mt < 1.3 is desirable for most applications.
 *
 * @param model  FOPDT model
 * @param Kc, Ti Controller parameters
 * @param omega  Frequency [rad/s]
 * @param fp     Output: T(j*omega) frequency point
 */
void lambda_complementary_sensitivity(const fopdt_model_t *model,
                                       double Kc, double Ti,
                                       double omega, freq_point_t *fp);

/**
 * Find maximum sensitivity Ms by frequency sweep
 *
 * L5 Algorithm: Ms = max_omega |S(j*omega)|
 * Sweeps frequency to find the peak of the sensitivity function.
 *
 * @param model       FOPDT model
 * @param Kc, Ti      Controller parameters
 * @param n_freqs     Number of frequency points
 * @param w_min, w_max  Frequency range [rad/s]
 * @param Ms          Output: maximum sensitivity
 * @param w_Ms        Output: frequency where Ms occurs [rad/s]
 * @return 0 on success, -1 on error
 */
int lambda_find_Ms(const fopdt_model_t *model,
                    double Kc, double Ti,
                    int n_freqs, double w_min, double w_max,
                    double *Ms, double *w_Ms);

/**
 * Compute modulus margin (shortest distance from Nyquist curve to -1)
 *
 * L4: The modulus margin is the inverse of Ms: MM = 1/Ms = min_omega |1+L|
 * A larger modulus margin indicates a more robust system.
 * MM > 0.5 (Ms < 2) is the minimum for acceptable robustness.
 *
 * @param model       FOPDT model
 * @param Kc, Ti      Controller parameters
 * @param n_freqs     Frequency grid size
 * @param w_min, w_max  Frequency range
 * @return Modulus margin (infinity-norm distance)
 */
double lambda_modulus_margin(const fopdt_model_t *model,
                              double Kc, double Ti,
                              int n_freqs, double w_min, double w_max);

/**
 * Build complete Nyquist plot data
 *
 * L4: Constructs the Nyquist contour from frequency sweep data.
 * For stable processes, checks if the -1 point is encircled.
 *
 * @param model       FOPDT model
 * @param Kc, Ti      Controller parameters
 * @param n_freqs     Number of frequency points
 * @param w_min, w_max  Frequency range
 * @param nyquist     Output: Nyquist analysis data (caller must free points)
 * @return 0 on success, -1 on error
 */
int lambda_nyquist_analysis(const fopdt_model_t *model,
                             double Kc, double Ti,
                             int n_freqs, double w_min, double w_max,
                             nyquist_data_t *nyquist);

/**
 * Free Nyquist data
 */
void lambda_nyquist_free(nyquist_data_t *nyquist);

/*===========================================================================
 * L6: Closed-Loop Simulation
 *===========================================================================*/

/**
 * Run a complete closed-loop simulation
 *
 * L6 Canonical Problem: Simulate the response of a lambda-tuned
 * PI/PID controller for a FOPDT process. Computes process output,
 * controller output, error, and performance indices.
 *
 * Simulation algorithm (Euler integration with dead time handling):
 * 1. Store input history in a ring buffer for dead time
 * 2. At each time step:
 *    a. Read delayed input from ring buffer
 *    b. Update process state: dy/dt = (K*u_delayed - y) / T
 *       (Euler: y += dt * (K*u_delayed - y) / T)
 *    c. Add measurement noise if configured
 *    d. Compute controller output (PID with AW)
 *    e. Apply output limits
 *    f. Update performance indices (IAE, ISE, ITAE, TV)
 * 3. Detect settling time (output stays within +/-5% of setpoint)
 *
 * @param config  Simulation configuration
 * @param result  Output: simulation result (pre-allocated)
 * @return 0 on success, -1 on error
 */
int lambda_simulate_closed_loop(const sim_config_t *config,
                                 sim_result_t *result);

/*===========================================================================
 * L6: Performance Trade-off Analysis
 *===========================================================================*/

/**
 * Generate a performance trade-off curve (lambda sweep)
 *
 * L6 Canonical Problem / L8 Advanced: Sweeps lambda from aggressive
 * to robust and computes IAE vs Ms for each design. This trade-off
 * curve (also called a "performance-robustness Pareto front") shows
 * the inherent tension between speed (low IAE) and robustness (low Ms).
 *
 * @param model        FOPDT model
 * @param n_points     Number of lambda values to evaluate
 * @param lambda_min   Minimum lambda (aggressive)
 * @param lambda_max   Maximum lambda (robust)
 * @param setpoint     Setpoint change for simulation
 * @param IAE_array    Output: IAE values (caller allocates n_points)
 * @param Ms_array     Output: Ms values (caller allocates n_points)
 * @param lambda_array Output: lambda values (caller allocates n_points)
 * @return 0 on success, -1 on error
 */
int lambda_tradeoff_curve(const fopdt_model_t *model,
                           int n_points,
                           double lambda_min, double lambda_max,
                           double setpoint,
                           double *IAE_array, double *Ms_array,
                           double *lambda_array);

/**
 * Find the optimal lambda balancing IAE and Ms
 *
 * L8 Advanced: Solves the multi-objective optimization problem:
 *   min_lambda  w1*IAE(lambda)/IAE_max + w2*Ms(lambda)/Ms_max
 *
 * where w1, w2 are user-specified weights for performance vs robustness.
 * Uses golden-section search on the trade-off curve.
 *
 * @param model        FOPDT model
 * @param w_performance  Weight on IAE minimization (0 to 1)
 * @param w_robustness   Weight on Ms minimization (0 to 1)
 * @param opt_lambda   Output: optimal lambda [seconds]
 * @param opt_Kc, opt_Ti  Output: corresponding PI parameters
 * @return 0 on success, -1 on error
 */
int lambda_optimal_tradeoff(const fopdt_model_t *model,
                             double w_performance, double w_robustness,
                             double *opt_lambda,
                             double *opt_Kc, double *opt_Ti);

/*===========================================================================
 * L8: Advanced Sensitivity Analysis
 *===========================================================================*/

/**
 * Compute the sensitivity to parameter variations (robustness to model error)
 *
 * L8 Advanced: Analyzes how much the closed-loop performance degrades
 * when the actual process parameters differ from the model used for tuning.
 *
 * Evaluates:
 *   d(IAE)/dK, d(IAE)/dT, d(IAE)/dL (sensitivity of performance to model error)
 *
 * Finite difference approximation with configurable perturbation.
 *
 * @param model       Nominal FOPDT model
 * @param Kc, Ti      Controller parameters
 * @param perturbation  Relative perturbation size (e.g., 0.1 = 10%)
 * @param dIAE_dK, dIAE_dT, dIAE_dL  Output: sensitivity coefficients
 * @return 0 on success, -1 on error
 */
int lambda_parameter_sensitivity(const fopdt_model_t *model,
                                  double Kc, double Ti,
                                  double perturbation,
                                  double *dIAE_dK,
                                  double *dIAE_dT,
                                  double *dIAE_dL);

/**
 * Monte Carlo robustness analysis
 *
 * L8 Advanced: Performs Monte Carlo simulation by randomly perturbing
 * process parameters and evaluating closed-loop performance for each
 * realization. Reports the fraction of cases that remain stable,
 * and statistics of performance indices.
 *
 * This is the gold standard for robustness assessment when deploying
 * PID controllers in real plants where process parameters vary.
 *
 * @param model        Nominal FOPDT model
 * @param Kc, Ti       Controller parameters
 * @param K_std        Standard deviation of gain [fraction of nominal]
 * @param T_std        Standard deviation of time constant [fraction]
 * @param L_std        Standard deviation of dead time [fraction]
 * @param n_trials     Number of Monte Carlo trials
 * @param stable_fraction  Output: fraction of trials stable
 * @param mean_IAE, std_IAE  Output: IAE statistics
 * @return 0 on success, -1 on error
 */
int lambda_monte_carlo_robustness(const fopdt_model_t *model,
                                   double Kc, double Ti,
                                   double K_std, double T_std, double L_std,
                                   int n_trials,
                                   double *stable_fraction,
                                   double *mean_IAE, double *std_IAE);

/**
 * Print stability margins report
 */
void lambda_print_stability_report(const stability_margins_t *margins);

#ifdef __cplusplus
}
#endif

#endif /* LAMBDA_ANALYSIS_H */
