/**
 * @file simc_applications.c
 * @brief Industrial applications of SIMC tuning (L7)
 *
 * Implements application-specific SIMC tuning configurations for
 * common industrial process control scenarios:
 *   - Level control (integrating process, surge tanks)
 *   - Temperature control (lag-dominant, heat exchangers, reactors)
 *   - Flow control (fast, noisy, delay-dominant)
 *   - Pressure control (moderate dynamics, compressor/pump systems)
 *   - Concentration control (slow, significant delay, mixing)
 *
 * Each application provides pre-configured tuning specifications
 * and process-specific recommendations based on industrial practice.
 *
 * Knowledge: L7 Industrial Applications
 * Reference: Skogestad (2003), sec 8; Myke King (2016), Ch. 5-9
 */

#include "simc_core.h"
#include "simc_tuning.h"
#include "simc_model.h"
#include "simc_robustness.h"
#include "simc_model_reduction.h"
#include <stdio.h>
#include <math.h>
#include <string.h>

/* =========================================================================
 * L7: Level Control Application
 *
 * Level control is the most common control loop in process industry.
 * Most tanks are integrating processes: the level integrates the
 * difference between inflow and outflow.
 *
 * Process model: G(s) = k_prime * e^(-theta*s) / s
 *   k_prime = 1 / (A * rho)  where A = cross-sectional area, rho = density
 *   theta   = measurement delay + valve dead time
 *
 * Level control has unique requirements:
 *   - Surge tanks: Allow level to vary (smooth control, tau_c large)
 *   - Steam drums: Tight level control (tau_c small to prevent carryover)
 *   - Distillation column sumps: Moderate (tau_c ~ 2*theta)
 *
 * SIMC recommendation: For surge tanks, use tau_c = theta*3 (smooth).
 * For tight control, use tau_c = theta.
 *
 * Example (DC motor position): k_prime = 1.0, theta = 0.05s
 *   => tau_c = 0.05s, Kc = 1/(1.0*0.1) = 10.0, tauI = 4*0.1 = 0.4s
 *
 * Reference: Myke King (2016), Ch. 5 (Level and Pressure Control)
 * ========================================================================= */

/**
 * @brief Configure SIMC tuning for a surge tank level control loop
 *
 * Surge tanks are designed to absorb flow disturbances. Tight level
 * control would pass disturbances downstream. The recommended tuning
 * uses a large tau_c to allow the level to "float" within limits.
 *
 * @param tank_area    Tank cross-sectional area [m^2]
 * @param max_flow     Maximum inlet/outlet flow [m^3/s]
 * @param delay        Measurement + valve delay [seconds]
 * @param pid          Output: PI controller parameters
 * @return             0 on success
 */
int simc_application_level_surge(double tank_area, double max_flow,
                                  double delay, simc_pid_params_t *pid)
{
    if (tank_area <= 0.0 || max_flow <= 0.0 || pid == NULL) {
        return -1;
    }

    /* Integrating gain: k_prime = 1 / tank_area */
    double k_prime = 1.0 / tank_area;

    simc_integ_t model;
    model.k_prime = k_prime;
    model.theta   = delay;

    simc_tuning_spec_t spec;
    spec.tau_c          = 3.0 * delay;  /* Smooth level control */
    spec.ms_target      = 1.3;          /* Robust */
    spec.use_derivative = 0;
    spec.n_filter       = 10.0;

    return simc_tune_pi_integrating(&model, &spec, pid);
}

/**
 * @brief Configure SIMC tuning for tight level control (boiler drum, reflux drum)
 *
 * Tight level control is needed when level excursions can cause
 * safety issues (boiler drum carryover, column flooding).
 *
 * @param tank_area    Cross-sectional area [m^2]
 * @param delay        Measurement + valve delay [seconds]
 * @param pid          Output: PI controller parameters
 * @return             0 on success
 */
int simc_application_level_tight(double tank_area, double delay,
                                  simc_pid_params_t *pid)
{
    if (tank_area <= 0.0 || pid == NULL) return -1;

    simc_integ_t model;
    model.k_prime = 1.0 / tank_area;
    model.theta   = delay;

    simc_tuning_spec_t spec;
    spec.tau_c          = delay;       /* Tight control */
    spec.ms_target      = 1.6;
    spec.use_derivative = 0;
    spec.n_filter       = 10.0;

    return simc_tune_pi_integrating(&model, &spec, pid);
}

/* =========================================================================
 * L7: Temperature Control Application
 *
 * Temperature loops are typically lag-dominant (tau >> theta) due to
 * thermal mass. Heat exchangers, reactors, and furnaces exhibit large
 * time constants from thermal capacity and slow heat transfer.
 *
 * Typical FOPDT parameters for a heat exchanger:
 *   k = 0.5-2.0 [degC / %valve], tau = 30-600s, theta = 5-60s
 *
 * SIMC recommendation: Temperature loops often benefit from derivative
 * action because tau/theta > 8 (lag-dominant). Use tau_c = theta for
 * standard performance, tau_c = 2*theta for robust.
 *
 * Example (Toyota engine coolant control): k=1.5, tau=120s, theta=10s
 *   tau/theta = 12 > 8 (lag-dominant) -> PID recommended
 *   tau_c=10s: Kc = 120/(1.5*20) = 4.0, tauI=120s, tauD=5s
 *
 * Reference: Skogestad (2003), sec 8.2; Seborg et al. (2016), Ch. 17
 * ========================================================================= */

/**
 * @brief SIMC tuning for a typical heat exchanger temperature loop
 *
 * @param k          Process gain [degC / %valve opening]
 * @param tau        Thermal time constant [seconds]
 * @param theta      Transport delay (fluid travel time) [seconds]
 * @param aggressive 1=fast response, 0=robust/smooth
 * @param pid        Output: PID parameters (may include derivative)
 * @return           0 on success
 */
int simc_application_temperature_heat_exchanger(double k, double tau,
                                                 double theta, int aggressive,
                                                 simc_pid_params_t *pid)
{
    if (k <= 0.0 || tau <= 0.0 || pid == NULL) return -1;

    simc_fopdt_t model;
    model.k     = k;
    model.tau   = tau;
    model.theta = theta;

    simc_tuning_spec_t spec;
    spec.tau_c          = aggressive ? theta : 2.0 * theta;
    spec.ms_target      = aggressive ? 1.6 : 1.3;
    spec.use_derivative = simc_is_lag_dominant(&model);
    spec.n_filter       = 10.0;

    return simc_tune_fopdt(&model, &spec, pid);
}

/**
 * @brief SIMC tuning for exothermic reactor temperature (with cooling jacket)
 *
 * Reactor temperature control is safety-critical. The process often has
 * large thermal inertia plus significant sensor and actuator delays.
 * Conservative tuning (large tau_c, high Ms) is recommended.
 *
 * Example (Bass beer fermentation temperature): k=0.8, tau=600s, theta=30s
 *   => tau_c = 3*30 = 90s (robust), tauI = min(600, 4*120) = 480s
 *
 * @param k          Process gain [degC / %valve]
 * @param tau        Reactor time constant [seconds]
 * @param theta      Effective delay [seconds]
 * @param pid        Output: PI(D) parameters
 * @return           0 on success
 */
int simc_application_temperature_reactor(double k, double tau, double theta,
                                          simc_pid_params_t *pid)
{
    if (k <= 0.0 || tau <= 0.0 || pid == NULL) return -1;

    simc_fopdt_t model;
    model.k     = k;
    model.tau   = tau;
    model.theta = theta;

    simc_tuning_spec_t spec;
    spec.tau_c          = 3.0 * theta;  /* Conservative for safety */
    spec.ms_target      = 1.3;           /* Robust */
    spec.use_derivative = 0;             /* PI preferred for safety */
    spec.n_filter       = 10.0;

    return simc_tune_fopdt(&model, &spec, pid);
}

/* =========================================================================
 * L7: Flow Control Application
 *
 * Flow loops are the fastest common process control loops. They are
 * typically delay-dominant or near-pure-gain:
 *   tau ~ 1-10 seconds (pipe friction + sensor dynamics)
 *   theta ~ 0.1-2 seconds (transport delay, valve dead time)
 *   k ~ 0.5-2.0 [(m^3/s) / %valve]
 *
 * Because flow loops are fast, they are sensitive to measurement noise.
 * Derivative action is almost never used (amplifies noise). PI is standard.
 *
 * SIMC recommendation: tau_c = theta (standard). For noisy measurements,
 * use tau_c = 2*theta to reduce control action amplification of noise.
 *
 * Flow loops also commonly use a nonlinear characterization (e.g., square
 * root extractor for orifice plates, or equal-percentage valve
 * linearization) to make the apparent process gain constant.
 *
 * Example (NASA rocket propellant flow): k=0.1, tau=0.5s, theta=0.05s
 *   => tau_c=0.05s, Kc=0.5/(0.1*0.1)=50, tauI=min(0.5,4*0.1)=0.4s
 *
 * Reference: Myke King (2016), Ch. 7 (Flow Control)
 * ========================================================================= */

/**
 * @brief SIMC PI tuning for a flow control loop
 *
 * @param k          Process gain [(flow unit) / %valve]
 * @param tau        Flow loop time constant [seconds]
 * @param theta      Valve + sensor delay [seconds]
 * @param noisy      1 if measurement has significant noise
 * @param pid        Output: PI controller parameters
 * @return           0 on success
 */
int simc_application_flow_control(double k, double tau, double theta,
                                   int noisy, simc_pid_params_t *pid)
{
    if (k <= 0.0 || tau <= 0.0 || pid == NULL) return -1;

    simc_fopdt_t model;
    model.k     = k;
    model.tau   = tau;
    model.theta = theta;

    simc_tuning_spec_t spec;
    /* For noisy flow: larger tau_c to reduce controller gain */
    spec.tau_c          = noisy ? 2.0 * theta : theta;
    spec.ms_target      = noisy ? 1.3 : 1.6;
    spec.use_derivative = 0;    /* Never use derivative on flow */
    spec.n_filter       = 20.0; /* Stronger filter for flow */

    return simc_tune_pi_fopdt(&model, &spec, pid);
}

/* =========================================================================
 * L7: Pressure Control Application
 *
 * Pressure loops have dynamics intermediate between flow and temperature.
 * Gas pressure: moderate tau (5-60s), small theta (1-5s)
 * Liquid pressure: similar to flow control (fast)
 *
 * For gas pressure (compressible), the process can be approximately
 * FOPDT with tau from vessel volume and valve sizing.
 *
 * For compressor surge control: fast pressure loop critical for
 * avoiding surge (destructive flow reversal). PI control with
 * anti-windup and fast sampling.
 *
 * Example (natural gas pipeline pressure): k=0.5, tau=30s, theta=2s
 *   => tau/theta = 15 > 8 (lag-dominant), PID may help
 *   => tau_c=2s, Kc=30/(0.5*4)=15, tauI=min(30,4*4)=16s, tauD=1s
 *
 * Reference: Myke King (2016), Ch. 5
 * ========================================================================= */

/**
 * @brief SIMC tuning for gas pressure control
 *
 * @param k          Process gain [bar / %valve]
 * @param tau        Pressure vessel time constant [seconds]
 * @param theta      Sensor + valve delay [seconds]
 * @param pid        Output: PI or PID parameters
 * @return           0 on success
 */
int simc_application_pressure_gas(double k, double tau, double theta,
                                   simc_pid_params_t *pid)
{
    if (k <= 0.0 || tau <= 0.0 || pid == NULL) return -1;

    simc_fopdt_t model;
    model.k     = k;
    model.tau   = tau;
    model.theta = theta;

    simc_tuning_spec_t spec;
    spec.tau_c          = theta;
    spec.ms_target      = 1.6;
    spec.use_derivative = simc_is_lag_dominant(&model);
    spec.n_filter       = 10.0;

    return simc_tune_fopdt(&model, &spec, pid);
}

/* =========================================================================
 * L7: Concentration/Composition Control
 *
 * Concentration loops (e.g., distillation composition, pH, blending)
 * have very slow dynamics with significant delays:
 *   tau = 300-3600s (column tray hydraulics, reaction kinetics)
 *   theta = 30-600s (analyzer cycle time, transport delay)
 *
 * Analyzer delay is often the limiting factor. The sample transport
 * and analysis cycle can add minutes of dead time, making tight
 * control difficult (tau_index > 0.7).
 *
 * SIMC recommendation: For processes with tau_index > 0.7, consider
 * cascade control with a fast secondary (temperature) loop, or use
 * Smith predictor / MPC instead of simple PID.
 *
 * Example (distillation column composition): k=2.0, tau=600s, theta=120s
 *   tau_index = 120/720 = 0.17 (< 0.3, easy with PID)
 *   tau_c = 120s, Kc = 600/(2.0*240) = 1.25, tauI = min(600, 4*240) = 600s
 *
 * Reference: Skogestad (2003), sec 8.4 (distillation example)
 * ========================================================================= */

/**
 * @brief SIMC tuning for composition/analyzer control loop
 *
 * @param k             Process gain
 * @param tau           Dominant time constant [seconds]
 * @param theta         Total delay including analyzer cycle [seconds]
 * @param analyzer_cycle Analyzer sample period [seconds]
 * @param pid           Output: PI controller parameters
 * @return              0 on success
 */
int simc_application_composition(double k, double tau, double theta,
                                  double analyzer_cycle, simc_pid_params_t *pid)
{
    if (k <= 0.0 || tau <= 0.0 || pid == NULL) return -1;

    /* Effective delay includes half the analyzer cycle time */
    double theta_eff = theta + analyzer_cycle / 2.0;

    simc_fopdt_t model;
    model.k     = k;
    model.tau   = tau;
    model.theta = theta_eff;

    simc_tuning_spec_t spec;
    /* Composition loops: use smooth tuning due to large delays */
    spec.tau_c          = 2.0 * theta_eff;
    spec.ms_target      = 1.3;
    spec.use_derivative = 0;  /* PI only for analyzer loops */
    spec.n_filter       = 10.0;

    return simc_tune_pi_fopdt(&model, &spec, pid);
}

/* =========================================================================
 * L7: Cascade Control Master Loop Tuning
 *
 * In cascade control, the inner (secondary) loop is tuned first (fast),
 * then the outer (primary) loop is tuned with the closed inner loop
 * treated as part of the "process."
 *
 * SIMC procedure for cascade:
 *   1. Tune secondary loop with SIMC (typically flow or pressure, tight)
 *   2. Identify the effective process from primary output to primary PV,
 *      with secondary loop closed. This gives "effective" FOPDT parameters.
 *   3. Tune primary loop with SIMC using effective parameters.
 *
 * Rule of thumb: The secondary loop closed-loop time constant should
 * be at least 3-5 times faster than the primary loop for effective
 * cascade operation.
 *
 * @param primary_model      FOPDT model of primary process (sec loop open)
 * @param sec_cl_tau_c       Closed-loop time constant of secondary loop
 * @param pid                Output: primary PID parameters
 * @return                   0 on success
 */
int simc_application_cascade_master(const simc_fopdt_t *primary_model,
                                     double sec_cl_tau_c,
                                     simc_pid_params_t *pid)
{
    if (primary_model == NULL || pid == NULL) return -1;

    /* Effective process: original process + secondary loop as part of model.
     * The secondary closed loop adds approx tau_eff ~ sec_cl_tau_c to theta. */
    simc_fopdt_t effective;
    effective.k     = primary_model->k;
    effective.tau   = primary_model->tau;
    effective.theta = primary_model->theta + sec_cl_tau_c;

    /* Primary loop tuned 3-5x slower than secondary */
    simc_tuning_spec_t spec;
    spec.tau_c          = 4.0 * sec_cl_tau_c;  /* 4x slower than secondary */
    spec.ms_target      = 1.4;
    spec.use_derivative = 0;
    spec.n_filter       = 10.0;

    return simc_tune_fopdt(&effective, &spec, pid);
}

/* =========================================================================
 * L7: Application Summary / Report Generator
 * ========================================================================= */

/**
 * @brief Print a comprehensive SIMC application tuning report
 *
 * @param model        Process model
 * @param app_name     Application description
 * @param app_type     "level", "temperature", "flow", "pressure", "composition"
 * @param f            Output file stream
 */
void simc_application_report(const simc_fopdt_t *model,
                              const char *app_name, const char *app_type,
                              FILE *f)
{
    if (model == NULL || f == NULL) return;

    simc_tuning_spec_t spec;
    spec.ms_target      = 0.0;
    spec.use_derivative = 0;
    spec.n_filter       = 10.0;

    /* Select tau_c based on application type */
    if (app_type && strcmp(app_type, "flow") == 0) {
        spec.tau_c = model->theta;
    } else if (app_type && strcmp(app_type, "temperature") == 0) {
        spec.tau_c = model->theta;
        spec.use_derivative = simc_is_lag_dominant(model);
    } else if (app_type && strcmp(app_type, "level") == 0) {
        spec.tau_c = 3.0 * model->theta;  /* Smooth */
    } else if (app_type && strcmp(app_type, "composition") == 0) {
        spec.tau_c = 2.0 * model->theta;
    } else {
        spec.tau_c = model->theta;  /* Default */
    }

    simc_pid_params_t pid;
    if (simc_tune_fopdt(model, &spec, &pid) != 0) {
        fprintf(f, "ERROR: SIMC tuning failed for %s\n",
                app_name ? app_name : "unknown");
        return;
    }

    double ms = simc_compute_ms(&pid, model, 200);
    double gm, pm;
    simc_compute_margins(&pid, model, &gm, &pm, 200);

    fprintf(f, "\n========================================\n");
    fprintf(f, "SIMC Tuning Report: %s\n", app_name ? app_name : "Unnamed");
    fprintf(f, "Application type: %s\n", app_type ? app_type : "general");
    fprintf(f, "----------------------------------------\n");
    fprintf(f, "Process Model (FOPDT):\n");
    fprintf(f, "  Gain k      = %.4f\n", model->k);
    fprintf(f, "  Time const tau = %.4f s\n", model->tau);
    fprintf(f, "  Delay theta    = %.4f s\n", model->theta);
    fprintf(f, "  tau_index      = %.3f\n",
            simc_normalized_dead_time(model));
    fprintf(f, "----------------------------------------\n");
    fprintf(f, "SIMC Tuning (tau_c = %.4f s):\n", spec.tau_c);
    fprintf(f, "  Kc   = %.4f\n", pid.kc);
    fprintf(f, "  tauI = %.4f s\n", pid.ti);
    fprintf(f, "  tauD = %.4f s\n", pid.td);
    fprintf(f, "----------------------------------------\n");
    fprintf(f, "Robustness:\n");
    fprintf(f, "  Ms = %.3f\n", ms);
    fprintf(f, "  GM = %.2f dB\n", gm);
    fprintf(f, "  PM = %.1f deg\n", pm);
    fprintf(f, "========================================\n\n");
}
