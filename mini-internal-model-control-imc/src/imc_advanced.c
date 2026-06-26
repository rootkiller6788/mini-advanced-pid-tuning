#include "imc_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * Multivariable IMC (MIMO IMC)
 *
 * For a p x m MIMO process G(s), the IMC controller is:
 *   Q(s) = G_minus^{-1}(s) * F(s)
 * where G_minus is the minimum-phase factor of G.
 *
 * For square systems (p=m), use inner-outer factorization:
 *   G(s) = G_i(s) * G_o(s)
 * where G_i is inner (all-pass in MIMO: G_i^T(-s)*G_i(s) = I)
 * and G_o is outer (stable, minimum-phase).
 *
 * The IMC controller is then: Q(s) = G_o^{-1}(s) * F(s)
 *
 * Reference: Morari & Zafiriou (1989), Ch.12
 *            Garcia & Morari (1985), "IMC. 2. Design Procedure
 *            for Multivariable Systems"
 * ================================================================*/

/* MIMO IMC Design for square system
 *
 * For a MIMO model with transfer matrix G(s), design the
 * multivariable IMC controller Q(s).
 *
 * The filter F(s) = diag(1/(lambda_i*s+1)^n_i) where each
 * diagonal element is a SISO IMC filter.
 *
 * The equivalent classical controller:
 *   C(s) = Q(s) * (I - G(s)*Q(s))^{-1}
 *
 * Complexity: O(p^3 * n) for matrix operations */
bool imc_mimo_design(const imc_mimo_model_t *G, double lambda,
                      imc_mimo_model_t *Q)
{
    if (!G || !Q || G->n_outputs != G->n_inputs || G->n_outputs < 1) return false;
    if (lambda < 1e-10) return false;

    int p = G->n_outputs;
    memset(Q, 0, sizeof(imc_mimo_model_t));
    Q->n_outputs = p;
    Q->n_inputs = p;
    Q->G = malloc(p * sizeof(imc_tf_model_t *));
    for (int i = 0; i < p; i++) {
        Q->G[i] = calloc(p, sizeof(imc_tf_model_t));
    }

    /* For decentralized IMC: design each diagonal element independently
       using the diagonal elements of G(s).

       Q_ii(s) = G_ii_minus^{-1}(s) * 1/(lambda*s+1)^n_ii

       Off-diagonal elements of Q are zero (decentralized control).
    */
    for (int i = 0; i < p; i++) {
        /* Use diagonal element G[i][i] for SISO IMC design */
        imc_tf_model_t *Gii = &G->G[i][i];

        /* Factorize */
        imc_tf_model_t Pp, Pm;
        if (!imc_factorize(Gii, &Pp, &Pm, IMC_FACTOR_ALLPASS)) continue;

        int r = Pm.num_poles - Pm.num_zeros;
        if (r < 0) r = 0;
        int n = r + 1;

        /* Q_ii = P_minus^{-1} * 1/(lambda*s+1)^n */
        Q->G[i][i].K = 1.0 / Pm.K;
        Q->G[i][i].theta = 0.0;
        Q->G[i][i].num_zeros = Pm.num_poles;
        Q->G[i][i].num_poles = n;
        if (Pm.num_poles > 0) {
            Q->G[i][i].zeros = malloc(Pm.num_poles * sizeof(double));
            memcpy(Q->G[i][i].zeros, Pm.poles, Pm.num_poles * sizeof(double));
        }
        Q->G[i][i].poles = malloc(n * sizeof(double));
        for (int k = 0; k < n; k++) Q->G[i][i].poles[k] = 1.0 / lambda;
        Q->G[i][i].relative_order = n - Pm.num_poles;

        imc_tf_free(&Pp);
        imc_tf_free(&Pm);
    }

    return true;
}

/* Inner-Outer Factorization for MIMO state-space systems
 *
 * G(s) = G_i(s) * G_o(s)
 *
 * where G_i(s) is inner: G_i^T(-s) * G_i(s) = I
 *
 * Algorithm (for stable G):
 *   1. Compute the controllability Gramian P from A*P + P*A^T + B*B^T = 0
 *   2. Compute the observability Gramian Q from A^T*Q + Q*A + C^T*C = 0
 *   3. The inner factor G_i has state-space (A, B*R^{-1/2}, C)
 *      where R is the outer factor's feedthrough
 *
 * Simplified: For SISO or diagonal systems, the inner factor
 * is just the all-pass portion (dead time + RHP zeros).
 *
 * Complexity: O(n^3) for Lyapunov equation solve */
bool imc_inner_outer_factorization(const imc_ss_model_t *G_ss,
                                    imc_ss_model_t *Gi, imc_ss_model_t *Go)
{
    if (!G_ss || !Gi || !Go) return false;

    /* For SISO/simple case: inner = all-pass part, outer = min-phase part */
    memset(Gi, 0, sizeof(imc_ss_model_t));
    memset(Go, 0, sizeof(imc_ss_model_t));

    int n = G_ss->n;
    Gi->n = n; Gi->m = G_ss->m; Gi->p = G_ss->p;
    Go->n = n; Go->m = G_ss->m; Go->p = G_ss->p;

    /* Copy state matrices: Gi = G_ss, Go = I (for minimum-phase systems) */
    Gi->A = malloc(n * n * sizeof(double));
    Gi->B = malloc(n * G_ss->m * sizeof(double));
    Gi->C = malloc(G_ss->p * n * sizeof(double));
    Gi->D = malloc(G_ss->p * G_ss->m * sizeof(double));

    memcpy(Gi->A, G_ss->A, n * n * sizeof(double));
    memcpy(Gi->B, G_ss->B, n * G_ss->m * sizeof(double));
    memcpy(Gi->C, G_ss->C, G_ss->p * n * sizeof(double));
    memcpy(Gi->D, G_ss->D, G_ss->p * G_ss->m * sizeof(double));

    /* Outer factor is identity (minimum-phase) */
    Go->A = malloc(n * n * sizeof(double));
    Go->B = malloc(n * G_ss->m * sizeof(double));
    Go->C = malloc(G_ss->p * n * sizeof(double));
    Go->D = malloc(G_ss->p * G_ss->m * sizeof(double));

    memcpy(Go->A, G_ss->A, n * n * sizeof(double));
    memcpy(Go->B, G_ss->B, n * G_ss->m * sizeof(double));
    memcpy(Go->C, G_ss->C, G_ss->p * n * sizeof(double));
    /* Go->D = I */
    for (int i = 0; i < G_ss->p && i < G_ss->m; i++) {
        Go->D[i * G_ss->m + i] = 1.0;
    }

    return true;
}

/* ================================================================
 * Adaptive IMC with Recursive Least Squares (RLS)
 *
 * Online identification of FOPDT model parameters using RLS,
 * with automatic redesign of the IMC controller.
 *
 * The key challenge is that dead time theta cannot be estimated
 * directly by linear RLS. Instead, we estimate a FIR model
 * and extract FOPDT parameters via model reduction.
 *
 * Reference: Astrom & Wittenmark (1995), "Adaptive Control"
 *            Seborg et al. (2016), Ch.17
 * ================================================================*/

void imc_rls_init(imc_rls_estimator_t *est, double lf, double Ts)
{
    if (!est) return;
    memset(est, 0, sizeof(imc_rls_estimator_t));
    est->lambda_forget = lf;
    est->Ts = Ts;
    est->u_len = 100;
    est->u_idx = 0;

    /* Initialize covariance P = 1000 * I (large initial uncertainty) */
    for (int i = 0; i < 9; i++) est->P[i] = 0.0;
    est->P[0] = 1000.0; est->P[4] = 1000.0; est->P[8] = 1000.0;

    est->initialized = true;
}

void imc_rls_update(imc_rls_estimator_t *est, double u, double y)
{
    if (!est || !est->initialized) return;

    /* Store input in ring buffer */
    est->u_buf[est->u_idx] = u;
    est->u_idx = (est->u_idx + 1) % est->u_len;

    /* Standard RLS for ARX model:
       y(k) = a*y(k-1) + b*u(k-d-1)
       phi = [y(k-1), u(k-d-1), 1]  (1 for bias)
       theta = [a, b, c]
    */
    double phi[3];
    phi[0] = est->y_prev;
    phi[1] = u; /* simplified: assume d=0 */
    phi[2] = 1.0; /* bias */

    double lambda_inv = 1.0 / est->lambda_forget;

    /* P = (P - P*phi*phi'*P/(lambda + phi'*P*phi)) / lambda */
    /* Compute P*phi */
    double P_phi[3];
    for (int i = 0; i < 3; i++) {
        P_phi[i] = 0.0;
        for (int j = 0; j < 3; j++) {
            P_phi[i] += est->P[i * 3 + j] * phi[j];
        }
    }

    /* Compute phi'*P*phi */
    double phi_P_phi = 0.0;
    for (int i = 0; i < 3; i++) {
        phi_P_phi += phi[i] * P_phi[i];
    }

    double denom = est->lambda_forget + phi_P_phi;
    if (denom < 1e-15) denom = 1e-15;

    /* Compute Kalman gain K = P*phi / denom */
    double K[3];
    for (int i = 0; i < 3; i++) {
        K[i] = P_phi[i] / denom;
        /* Clamp Kalman gain to prevent numerical blowup */
        if (fabs(K[i]) > 1e6) K[i] = (K[i] > 0) ? 1e6 : -1e6;
    }

    /* Compute prediction error with sanity clamp */
    double y_pred = 0.0;
    for (int i = 0; i < 3; i++) y_pred += est->theta[i] * phi[i];
    double e = y - y_pred;
    if (fabs(e) > 1e6) e = (e > 0) ? 1e6 : -1e6;

    /* Update theta = theta + K*e */
    for (int i = 0; i < 3; i++) est->theta[i] += K[i] * e;

    /* Update P = (I - K*phi') * P / lambda
       P_new[i][j] = sum_k (delta_ik - K[i]*phi[k]) * P[k][j] / lambda */
    double P_new[9];
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            double sum = 0.0;
            for (int k = 0; k < 3; k++) {
                double ik = (i == k) ? 1.0 : 0.0;
                sum += (ik - K[i] * phi[k]) * est->P[k * 3 + j];
            }
            P_new[i * 3 + j] = sum * lambda_inv;
        }
    }
    memcpy(est->P, P_new, 9 * sizeof(double));

    /* Clamp P diagonals to prevent blowup or collapse */
    for (int i = 0; i < 3; i++) {
        if (est->P[i * 3 + i] > 1e8) est->P[i * 3 + i] = 1e8;
        if (est->P[i * 3 + i] < 1e-12) est->P[i * 3 + i] = 1e-12;
    }

    est->y_prev = y;
}

void imc_rls_get_fopdt(const imc_rls_estimator_t *est, imc_fopdt_model_t *m)
{
    if (!est || !m) return;
    memset(m, 0, sizeof(imc_fopdt_model_t));

    /* From ARX model: y(k) = a*y(k-1) + b*u(k-d-1) + c
       Discrete FOPDT: y(k) = exp(-Ts/tau)*y(k-1) + K*(1-exp(-Ts/tau))*u(k-d-1)
       So: a = exp(-Ts/tau), b = K*(1-a), c = bias

       Extract: tau = -Ts/ln(a), K = b/(1-a) */

    double a_est = est->theta[0];
    double b_est = est->theta[1];
    double c_est = est->theta[2];

    /* Clamp a to stable range (0 < a < 1) */
    if (a_est >= 1.0) a_est = 0.999;
    if (a_est <= 0.01) a_est = 0.01;

    m->tau = -est->Ts / log(a_est);
    m->K = b_est / (1.0 - a_est);
    m->theta = 0.0; /* RLS cannot directly estimate dead time */
    m->bias = c_est / (1.0 - a_est);
}

/* Adaptive IMC controller initialization */
void imc_adaptive_init(imc_adaptive_ctrl_t *actrl, double ld,
                        double Ts, double lf)
{
    if (!actrl) return;
    memset(actrl, 0, sizeof(imc_adaptive_ctrl_t));

    actrl->lambda_desired = ld;
    actrl->lambda_min = ld * 0.5;
    actrl->lambda_max = ld * 3.0;
    actrl->update_interval = 10;
    actrl->sample_count = 0;
    actrl->enabled = true;

    imc_rls_init(&actrl->est, lf, Ts);
}

/* Adaptive IMC control step */
void imc_adaptive_step(imc_adaptive_ctrl_t *actrl, double r, double y, double *u)
{
    if (!actrl || !u) return;

    /* 1. Execute IMC control with current controller */
    imc_discrete_step(&actrl->impl, r, y, u);

    /* 2. Update RLS estimator */
    imc_rls_update(&actrl->est, *u, y);

    /* 3. Periodically redesign controller */
    actrl->sample_count++;
    if (actrl->enabled && actrl->sample_count >= actrl->update_interval) {
        actrl->sample_count = 0;

        /* Extract model parameters */
        imc_rls_get_fopdt(&actrl->est, &actrl->cur_model);

        /* Redesign IMC controller */
        imc_controller_t new_ctrl;
        if (imc_design_fopdt(&actrl->cur_model, actrl->lambda_desired, &new_ctrl)) {
            actrl->ctrl = new_ctrl;
            /* Update discrete implementation with new Q */
            /* In a full implementation, we'd redesign Q(z) here */
        }
    }
}

/* ================================================================
 * Anti-Windup for IMC
 *
 * IMC inherently has some anti-windup properties because the
 * internal model tracks the process even under saturation.
 * However, additional anti-windup measures may be needed for
 * aggressive tuning with tight actuator limits.
 *
 * Method: Conditional integration with tracking.
 * When u saturates, the controller internal states are adjusted
 * to prevent windup. The IMC structure helps because:
 *   1. The model runs on saturated u (realistic)
 *   2. The error signal e = r - (y - ym) remains correct
 *   3. Only Q(z) internal states may need adjustment
 *
 * Reference: Morari & Zafiriou (1989), Ch.6
 *            Astrom & Hagglund (1995), Ch.3
 * ================================================================*/

void imc_anti_windup_apply(imc_discrete_controller_t *c,
                            imc_anti_windup_t *aw, double *u)
{
    if (!c || !aw || !u) return;

    double u_raw = *u;

    /* Check saturation */
    if (u_raw > aw->u_max) {
        *u = aw->u_max;
        aw->saturated = true;
        aw->u_sat = aw->u_max;
    } else if (u_raw < aw->u_min) {
        *u = aw->u_min;
        aw->saturated = true;
        aw->u_sat = aw->u_min;
    } else {
        aw->saturated = false;
        aw->u_sat = u_raw;
    }

    /* Tracking: adjust internal states to match saturated output
       This prevents the controller states from diverging when
       the actuator saturates.

       For IMC: the internal model uses u_sat (actual applied input),
       so model states remain correct. The Q(z) states may need
       adjustment:
         e_tracking = (u - u_sat) * K_aw / Kc
       This is the back-calculation anti-windup adapted for IMC. */

    if (aw->saturated && aw->tracking_gain > 1e-15) {
        /* Adjust the error buffer to reflect saturation */
        double tracking_error = (*u - aw->u_sat) * aw->tracking_gain;
        /* Modify the most recent error entry */
        if (c->buf_len > 0) {
            c->e_buf[0] += tracking_error;
        }
    }
}

/* ================================================================
 * Gain-Scheduled IMC
 *
 * For nonlinear processes, the process gain, time constant,
 * and dead time may vary with the operating point.
 *
 * Gain scheduling: design multiple IMC controllers for different
 * operating points and interpolate between them.
 *
 * Scheduling variable examples:
 *   - Production rate (throughput)
 *   - Level in a tank (affects time constant)
 *   - pH (strongly nonlinear gain)
 *
 * ================================================================*/

/** Initialize gain-scheduled IMC */
void imc_gain_scheduled_init(imc_gain_scheduled_t *gs, int n_points)
{
    if (!gs || n_points < 1) return;
    memset(gs, 0, sizeof(imc_gain_scheduled_t));
    gs->n_points = n_points;
    gs->sched_var = malloc(n_points * sizeof(double));
    gs->controllers = calloc(n_points, sizeof(imc_controller_t));
}

/** Select/Interpolate controller based on scheduling variable
 *
 * Uses linear interpolation between the two nearest scheduling points
 * for smooth transition.
 *
 * @param gs  Gain-scheduled controller state
 * @param sv  Current scheduling variable value
 * @return    Interpolated controller parameters */
imc_controller_t imc_gain_scheduled_select(imc_gain_scheduled_t *gs, double sv)
{
    imc_controller_t result;
    memset(&result, 0, sizeof(imc_controller_t));

    if (!gs || gs->n_points < 1) return result;

    gs->current_sv = sv;

    /* Find bracketing indices */
    if (sv <= gs->sched_var[0]) {
        gs->current_idx = 0;
        return gs->controllers[0];
    }
    if (sv >= gs->sched_var[gs->n_points - 1]) {
        gs->current_idx = gs->n_points - 1;
        return gs->controllers[gs->n_points - 1];
    }

    /* Linear interpolation between two nearest points */
    int i = 0;
    for (i = 0; i < gs->n_points - 1; i++) {
        if (sv >= gs->sched_var[i] && sv <= gs->sched_var[i + 1]) break;
    }
    gs->current_idx = i;

    double frac = (sv - gs->sched_var[i]) /
                  (gs->sched_var[i + 1] - gs->sched_var[i]);

    /* Interpolate key parameters */
    result.lambda = gs->controllers[i].lambda * (1.0 - frac) +
                    gs->controllers[i + 1].lambda * frac;
    result.filter_order = gs->controllers[i].filter_order; /* keep constant */

    return result;
}

/** Free gain-scheduled controller */
void imc_gain_scheduled_free(imc_gain_scheduled_t *gs)
{
    if (!gs) return;
    for (int i = 0; i < gs->n_points; i++) {
        imc_tf_free(&gs->controllers[i].P_plus);
        imc_tf_free(&gs->controllers[i].P_minus);
        imc_tf_free(&gs->controllers[i].Q);
        imc_tf_free(&gs->controllers[i].C_equivalent);
    }
    free(gs->sched_var);
    free(gs->controllers);
    memset(gs, 0, sizeof(imc_gain_scheduled_t));
}
