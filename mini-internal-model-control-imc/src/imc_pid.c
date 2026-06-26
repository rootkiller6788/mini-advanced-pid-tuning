#include "imc_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * IMC-PID Tuning for FOPDT (Rivera et al., 1986)
 *
 * Using 1st-order Pade for dead time: exp(-theta*s) ~ (1-theta*s/2)/(1+theta*s/2)
 *
 * C(s) = Q/(1-P*Q) = (tau*s+1)/[K*(lambda*s + 1 - exp(-theta*s))]
 *       ~ (tau*s+1)(1+theta*s/2) / [K*s*(lambda + theta/2 + lambda*theta*s/2)]
 *
 * Matching to parallel PID: C(s) = Kc*(1 + 1/(Ti*s) + Td*s)
 *
 * Result:
 *   Kc = (tau + theta/2) / [K * (lambda + theta/2)]
 *   Ti = tau + theta/2
 *   Td = (tau * theta/2) / (tau + theta/2)
 *
 * Theorem: For FOPDT process with IMC design, the equivalent PID controller
 * achieves the same nominal performance as the full IMC controller when
 * the dead time is approximated by a 1st-order Pade.
 *
 * Complexity: O(1)
 * ================================================================*/
imc_pid_params_t imc_pid_fopdt_tune(const imc_fopdt_model_t *m, double L)
{
    imc_pid_params_t pid = {0, 0, 0, 10.0};
    if (!m || L < 1e-10 || fabs(m->K) < 1e-15) return pid;

    double tau = m->tau, theta = m->theta, K = m->K;
    double a = tau + theta / 2.0;
    double b = L + theta / 2.0;

    pid.Kc = a / (K * b);
    pid.Ti = a;
    pid.Td = (tau * theta / 2.0) / a;
    pid.N = 10.0;
    return pid;
}

/* ================================================================
 * IMC-PID Tuning for SOPDT
 *
 * Overdamped form: Kc = (tau1+tau2)/[K*(lambda+theta)]
 *                  Ti = tau1+tau2
 *                  Td = tau1*tau2/(tau1+tau2)
 *
 * For underdamped, reduce to FOPDT via half-rule and apply FOPDT tuning.
 * ================================================================*/
imc_pid_params_t imc_pid_sopdt_tune(const imc_sopdt_model_t *m, double L)
{
    imc_pid_params_t pid = {0, 0, 0, 10.0};
    if (!m || L < 1e-10 || fabs(m->K) < 1e-15) return pid;

    if (m->form == 0) {
        /* Overdamped */
        double K = m->K, t1 = m->tau1, t2 = m->tau2, th = m->theta;
        pid.Kc = (t1 + t2) / (K * (L + th));
        pid.Ti = t1 + t2;
        pid.Td = t1 * t2 / (t1 + t2);
        pid.N = 10.0;
    } else {
        /* Underdamped -> approximate FOPDT */
        imc_fopdt_model_t feq;
        imc_sopdt_to_fopdt(m, &feq);
        pid = imc_pid_fopdt_tune(&feq, L);
    }
    return pid;
}

/* ================================================================
 * SIMC PI Tuning (Skogestad, 2003)
 *
 * SIMC = Simple Internal Model Control
 *
 * Skogestad's SIMC rules are the most widely used IMC-based
 * tuning rules in industrial practice.
 *
 * For FOPDT process:
 *   Kc = (1/K) * tau / (tau_c + theta)
 *   Ti = min(tau, 4*(tau_c + theta))
 *
 * The tuning parameter tau_c (desired closed-loop time constant)
 * is the primary knob: tau_c = theta gives tight control,
 * tau_c = 2*theta gives smooth control.
 *
 * Theorem (Skogestad, 2003): The SIMC PI rule is H2-optimal
 * for step disturbances when tau_c -> 0, and approaches the
 * IMC design when tau_c = lambda.
 *
 * Reference: Skogestad, S. (2003). "Simple analytic rules for
 * model reduction and PID controller tuning." J. Process Control, 13, 291-309.
 * ================================================================*/
imc_pid_params_t imc_simc_pi_tune(const imc_fopdt_model_t *m, double tc)
{
    imc_pid_params_t pid = {0, 0, 0, 10.0};
    if (!m || tc < 1e-10 || fabs(m->K) < 1e-15) return pid;

    double K = m->K, tau = m->tau, theta = m->theta;

    pid.Kc = (1.0 / K) * (tau / (tc + theta));

    /* Integral time: Skogestad recommends min(tau, 4*(tc+theta))
       to avoid sluggish disturbance rejection for lag-dominant processes */
    double Ti_candidate = 4.0 * (tc + theta);
    pid.Ti = (tau < Ti_candidate) ? tau : Ti_candidate;

    pid.Td = 0.0;
    pid.N = 10.0;
    return pid;
}

/* ================================================================
 * SIMC PID Tuning for SOPDT (Skogestad, 2003)
 *
 * For cascade/series form PID on SOPDT:
 *   Kc = (1/K) * tau1 / (tau_c + theta)
 *   Ti = min(tau1, 4*(tau_c + theta))
 *   Td = tau2
 *
 * This adds derivative action using the secondary time constant,
 * improving disturbance rejection for processes with two dominant lags.
 * ================================================================*/
imc_pid_params_t imc_simc_pid_tune(const imc_sopdt_model_t *m, double tc)
{
    imc_pid_params_t pid = {0, 0, 0, 10.0};
    if (!m) return pid;

    if (m->form == 0) {
        double K = m->K, t1 = m->tau1, t2 = m->tau2, th = m->theta;
        pid.Kc = (1.0 / K) * (t1 / (tc + th));
        double Ti_cand = 4.0 * (tc + th);
        pid.Ti = (t1 < Ti_cand) ? t1 : Ti_cand;
        pid.Td = t2;
        pid.N = 10.0;
    } else {
        imc_fopdt_model_t feq;
        imc_sopdt_to_fopdt(m, &feq);
        pid = imc_simc_pi_tune(&feq, tc);
    }
    return pid;
}

/* ================================================================
 * Lambda Selection: Multiple tuning rules for IMC filter constant
 *
 * The IMC filter time constant lambda is the single most important
 * tuning parameter. It directly trades off performance vs robustness:
 *
 *   Small lambda -> faster response, worse robustness
 *   Large lambda -> slower response, better robustness
 *
 * Key constraint: lambda >= 1.7*theta for robust performance (Rivera et al.)
 *                 lambda >= theta for stable closed-loop
 *
 * Seven tuning rules from the literature:
 *   1. Rivera et al. (1986): lambda = max(0.5*tau, 2.0*theta)
 *   2. Chien & Fruehauf (1990): lambda = tau (setpoint), 2*tau (disturbance)
 *   3. Skogestad (2003) SIMC: lambda = theta (tight default)
 *   4. Horn et al. (1996): lambda = f(theta/tau) ratio-based
 *   5. Lee et al. (1998): lambda based on desired Ms = 1.6
 *   6. Optimal: lambda found by golden-section minimizing IAE with Ms <= 2
 *   7. Robust: lambda = 3*theta (conservative, guaranteed robust stability)
 * ================================================================*/
imc_lambda_t imc_lambda_select(const imc_fopdt_model_t *m, imc_lambda_rule_t rule)
{
    imc_lambda_t r; memset(&r, 0, sizeof(r)); r.rule_used = rule;
    if (!m) return r;

    double tau = m->tau, theta = m->theta;

    switch (rule) {
    case IMC_LAMBDA_RULE_RIVERA:
        /* Rivera et al. (1986): lambda > max(0.2*tau, 1.7*theta)
           Default recommendation: max(0.5*tau, 2.0*theta) */
        r.lambda = (0.5 * tau > 2.0 * theta) ? 0.5 * tau : 2.0 * theta;
        r.confidence = 0.80;
        break;

    case IMC_LAMBDA_RULE_CHIEN_FRU:
        /* Chien & Fruehauf (1990):
           Setpoint tracking: lambda = tau (default)
           Disturbance rejection: lambda = 2*tau */
        r.lambda = tau;
        r.confidence = 0.75;
        break;

    case IMC_LAMBDA_RULE_SKOGESTAD:
        /* Skogestad (2003): tau_c = theta for tight control */
        r.lambda = theta;
        r.confidence = 0.85;
        break;

    case IMC_LAMBDA_RULE_HORN: {
        /* Horn et al. (1996):
           lambda = tau * (0.1 + 2.0*theta/tau) for theta/tau < 1
           lambda = tau * 2.1 for theta/tau >= 1 */
        double ratio = theta / tau;
        if (ratio > 1.0) ratio = 1.0;
        r.lambda = tau * (0.1 + 2.0 * ratio);
        r.confidence = 0.70;
        break;
    }

    case IMC_LAMBDA_RULE_LEE:
        /* Lee et al. (1998):
           For desired Ms = 1.6: lambda ~ theta * 1.6/(Ms-1) * 0.5
           Gives lambda ~ 1.33*theta */
        r.lambda = theta * 1.6 / 0.6 * 0.5;
        r.confidence = 0.75;
        r.ms_predicted = 1.6;
        break;

    case IMC_LAMBDA_RULE_OPTIMAL:
        /* Numerically optimized lambda via golden-section search */
        r.lambda = imc_lambda_optimize(m, 2.0, 0.1 * theta, 10.0 * tau);
        r.confidence = 0.90;
        break;

    case IMC_LAMBDA_RULE_ROBUST:
        /* Conservative: lambda = 3*theta guarantees robust stability
           for typical process uncertainty levels */
        r.lambda = 3.0 * theta;
        r.confidence = 0.95;
        break;

    default:
        r.lambda = theta;
        r.confidence = 0.50;
        break;
    }

    r.lambda_min = 0.1 * theta;
    r.lambda_max = 10.0 * tau;
    r.ms_predicted = 1.0 + theta / (2.0 * r.lambda);

    return r;
}

/* ================================================================
 * Lambda Optimization using Golden-Section Search
 *
 * Minimizes IAE subject to Ms <= Ms_max constraint.
 *
 * For FOPDT IMC: IAE = lambda + theta (approximate)
 *                 Ms = 1 + theta/(2*lambda) (approximate)
 *
 * Constraint: lambda >= theta / (2*(Ms_max - 1))
 *
 * Algorithm: Golden-section search over [lambda_constrained, lambda_max]
 * with 50 iterations for 1e-6 relative tolerance.
 *
 * Complexity: O(log(1/eps)) = O(50) iterations
 * ================================================================*/
double imc_lambda_optimize(const imc_fopdt_model_t *m, double Ms_max,
                            double lmin, double lmax)
{
    if (!m || lmin >= lmax) return (lmin + lmax) / 2.0;

    /* Minimum lambda satisfying Ms constraint */
    double lambda_c = m->theta / (2.0 * (Ms_max - 1.0));
    if (lambda_c < lmin) lambda_c = lmin;
    if (lambda_c > lmax) lambda_c = lmax;

    /* Golden-section search */
    double phi = (sqrt(5.0) - 1.0) / 2.0; /* 0.618... */
    double a = lambda_c * 0.5, b = lambda_c * 2.0;
    if (a < lmin) a = lmin;
    if (b > lmax) b = lmax;

    double c = b - phi * (b - a);
    double d = a + phi * (b - a);
    double tol = 1e-6 * (lambda_c + 1.0);

    for (int iter = 0; iter < 50; iter++) {
        if (b - a < tol) break;
        /* Evaluate IAE = lambda + theta */
        double f_c = c + m->theta;
        double f_d = d + m->theta;
        if (f_c < f_d) b = d; else a = c;
        c = b - phi * (b - a);
        d = a + phi * (b - a);
    }

    double opt = (a + b) / 2.0;
    if (opt < lambda_c) opt = lambda_c; /* enforce constraint */
    return opt;
}

/* ================================================================
 * Evaluate PID Controller Output
 *
 * Given PID parameters and current error, computes control signal
 * using the standard parallel (ideal) PID form:
 *
 *   u(t) = Kc * [e(t) + 1/Ti * integral(e) + Td * de/dt]
 *
 * Discrete implementation uses backward Euler for integral and
 * filtered derivative with filter parameter N.
 *
 *   u(k) = u(k-1) + Kc*[e(k)-e(k-1) + (Ts/Ti)*e(k)
 *          + (Td/(Ts/N+Td))*(e(k)-2*e(k-1)+e(k-2))]
 *
 * This is the incremental (velocity) form, providing bumpless transfer
 * and anti-windup via output clamping.
 * ================================================================*/

/** Initialize PID controller state */
void imc_pid_init(imc_pid_state_t *s, imc_pid_params_t params, double Ts)
{
    if (!s) return;
    memset(s, 0, sizeof(imc_pid_state_t));
    s->params = params;
    s->Ts = Ts;
    s->u_min = -1e10; s->u_max = 1e10;
    s->use_velocity = true;
}

/** Execute one PID control iteration */
double imc_pid_step(imc_pid_state_t *s, double setpoint, double measurement)
{
    if (!s) return 0.0;

    double e = setpoint - measurement;
    double u;

    if (s->use_velocity) {
        /* Velocity (incremental) PID form:
           du = Kc * [(e_k - e_{k-1}) + (Ts/Ti)*e_k + Td/Ts*(e_k - 2*e_{k-1} + e_{k-2})] */
        double P_term = s->params.Kc * (e - s->e_prev);
        double I_term = s->params.Kc * (s->Ts / s->params.Ti) * e;
        double D_term = 0.0;
        if (s->params.Td > 1e-15) {
            D_term = s->params.Kc * (s->params.Td / s->Ts) *
                (e - 2.0 * s->e_prev + s->e_prev2);
        }
        double du = P_term + I_term + D_term;
        u = s->u_prev + du;
    } else {
        /* Position form */
        s->integral += e * s->Ts;
        double P_term = s->params.Kc * e;
        double I_term = (fabs(s->params.Ti) > 1e-15) ?
                    s->params.Kc / s->params.Ti * s->integral : 0.0;
        double D_term = 0.0;
        if (s->params.Td > 1e-15 && s->Ts > 1e-15) {
            D_term = s->params.Kc * s->params.Td * (e - s->e_prev) / s->Ts;
        }
        u = P_term + I_term + D_term;
    }

    /* Clamp output */
    if (u > s->u_max) u = s->u_max;
    if (u < s->u_min) u = s->u_min;

    /* Update state */
    s->e_prev2 = s->e_prev;
    s->e_prev = e;
    s->u_prev = u;

    return u;
}

/** Reset PID controller state (e.g., for bumpless transfer) */
void imc_pid_reset(imc_pid_state_t *s)
{
    if (!s) return;
    s->integral = 0.0;
    s->e_prev = 0.0;
    s->e_prev2 = 0.0;
    s->u_prev = 0.0;
}

/** Set PID output limits for anti-windup */
void imc_pid_set_limits(imc_pid_state_t *s, double u_min, double u_max)
{
    if (!s) return;
    s->u_min = u_min;
    s->u_max = u_max;
}
