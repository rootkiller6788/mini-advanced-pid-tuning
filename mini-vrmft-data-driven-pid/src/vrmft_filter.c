/**
 * mini-vrmft-data-driven-pid -- Filter Design Implementation
 *
 * Implements pre-filter design for VRFT:
 *   - L-filter (double EWMA)
 *   - Butterworth filter design (orders 1-4)
 *   - Bilinear (Tustin) transform
 *   - State-space filter realization
 *   - Frequency response & group delay analysis
 */

#include "vrmft_filter.h"
#include <stdlib.h>
#include <string.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <math.h>

/* =========================================================================
 * L5: L-Filter Design — Double EWMA
 *
 * L(z) = ((1-alpha)/(1-alpha*z^{-1}))^2
 * b = [(1-alpha)^2, 0, 0], a = [1, -2*alpha, alpha^2]
 *
 * The double filter provides -40 dB/decade roll-off.
 * Reference: Campi et al. (2002), Section 3.2.
 * ========================================================================= */
int vrmft_filter_design_L(double alpha, VRMFTDiscreteTF *filter) {
    if (!filter) return -1;
    if (alpha < 0.0 || alpha >= 1.0) return -1;
    filter->m = 0; filter->n = 2;
    filter->b = (double *)calloc(3, sizeof(double));
    filter->a = (double *)calloc(3, sizeof(double));
    if (!filter->b || !filter->a) { free(filter->b); free(filter->a); return -1; }
    double gain = 1.0 - alpha;
    filter->b[0] = gain * gain;
    filter->b[1] = 0.0; filter->b[2] = 0.0;
    filter->a[0] = 1.0; filter->a[1] = -2.0 * alpha; filter->a[2] = alpha * alpha;
    return 0;
}

/* =========================================================================
 * L5: C-Filter — Controller-dependent filter for optimal VRFT weighting.
 * Approximated as first-order LPF at desired closed-loop bandwidth.
 * ========================================================================= */
int vrmft_filter_design_C(const double *theta0, double Ts, double tau_d,
                          VRMFTDiscreteTF *filter) {
    if (!theta0 || !filter || Ts <= 0.0 || tau_d <= 0.0) return -1;
    double wc = 1.0 / tau_d;
    double wcTs = wc * Ts;
    double den = 2.0 + wcTs;
    filter->m = 1; filter->n = 1;
    filter->b = (double *)calloc(2, sizeof(double));
    filter->a = (double *)calloc(2, sizeof(double));
    if (!filter->b || !filter->a) { free(filter->b); free(filter->a); return -1; }
    filter->b[0] = wcTs / den; filter->b[1] = wcTs / den;
    filter->a[0] = 1.0; filter->a[1] = (wcTs - 2.0) / den;
    return 0;
}

/* =========================================================================
 * L5: Bilinear (Tustin) Transform — s = (2/Ts)*(z-1)/(z+1)
 * Maps LHP to unit circle. For 1st-order: H(s)=b0/(s+a0) -> H(z).
 * Reference: Franklin, Powell, Workman (1998), Section 5.4.
 * ========================================================================= */
int vrmft_filter_bilinear(const VRMFTContinuousTF *ct, double Ts,
                          VRMFTDiscreteTF *dt) {
    if (!ct || !dt || Ts <= 0.0) return -1;
    if (ct->n != 1) return -1;
    double b0 = ct->num[0], a0 = ct->den[0];
    double a0Ts = a0 * Ts, den = 2.0 + a0Ts;
    dt->m = 1; dt->n = 1;
    dt->b = (double *)calloc(2, sizeof(double));
    dt->a = (double *)calloc(2, sizeof(double));
    if (!dt->b || !dt->a) { free(dt->b); free(dt->a); return -1; }
    dt->b[0] = b0 * Ts / den; dt->b[1] = b0 * Ts / den;
    dt->a[0] = 1.0; dt->a[1] = (a0Ts - 2.0) / den;
    return 0;
}

/* =========================================================================
 * L5: Butterworth Low-Pass Filter Design (orders 1-4)
 *
 * |H(jw)|^2 = 1 / (1 + (w/wc)^{2n})
 *
 * Design via bilinear transform with pre-warping:
 *   wc_pre = (2/Ts)*tan(pi*fc*Ts)
 *
 * Orders 1,2: direct bilinear
 * Orders 3,4: cascaded 1st+2nd or two 2nd-order sections
 * Reference: Proakis & Manolakis (2006), Section 10.3.2.
 * ========================================================================= */
int vrmft_filter_butterworth(int order, double fc, double Ts,
                             VRMFTDiscreteTF *filter) {
    if (!filter || order < 1 || order > 4 || fc <= 0.0 || Ts <= 0.0) return -1;
    if (fc >= 0.5 / Ts) return -1;
    /* Pre-warp cutoff */
    double wd = 2.0 * M_PI * fc;
    double wc = (2.0 / Ts) * tan(wd * Ts / 2.0);

    if (order == 1) {
        VRMFTContinuousTF ct;
        ct.m = 0; ct.n = 1;
        ct.num = (double *)malloc(sizeof(double));
        ct.den = (double *)malloc(sizeof(double));
        ct.num[0] = wc; ct.den[0] = wc;
        int ret = vrmft_filter_bilinear(&ct, Ts, filter);
        free(ct.num); free(ct.den);
        return ret;
    }

    if (order == 2) {
        double K = wc * Ts, K2 = K * K;
        double sq2 = 1.4142135623730951;
        double den = 4.0 + 2.0 * sq2 * K + K2;
        filter->m = 2; filter->n = 2;
        filter->b = (double *)calloc(3, sizeof(double));
        filter->a = (double *)calloc(3, sizeof(double));
        if (!filter->b || !filter->a) { free(filter->b); free(filter->a); return -1; }
        filter->b[0] = K2 / den; filter->b[1] = 2.0 * K2 / den; filter->b[2] = K2 / den;
        filter->a[0] = 1.0; filter->a[1] = (2.0*K2 - 8.0)/den;
        filter->a[2] = (4.0 - 2.0*sq2*K + K2)/den;
        return 0;
    }

    if (order == 3) {
        /* Cascade H1(z) [order 1] * H2(z) [order 2] */
        double K = wc * Ts;
        double den1 = 2.0 + K;
        double h1b[2] = {K/den1, K/den1};
        double h1a[2] = {1.0, (K-2.0)/den1};
        double K2 = K * K, den2 = 4.0 + 2.0*K + K2;
        double h2b[3] = {K2/den2, 2.0*K2/den2, K2/den2};
        double h2a[3] = {1.0, (2.0*K2-8.0)/den2, (4.0-2.0*K+K2)/den2};
        filter->m = 3; filter->n = 3;
        filter->b = (double *)calloc(4, sizeof(double));
        filter->a = (double *)calloc(4, sizeof(double));
        if (!filter->b || !filter->a) { free(filter->b); free(filter->a); return -1; }
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 3; j++)
                filter->b[i+j] += h1b[i] * h2b[j];
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 3; j++)
                filter->a[i+j] += h1a[i] * h2a[j];
        filter->a[0] = 1.0;
        return 0;
    }

    if (order == 4) {
        /* Cascade two 2nd-order sections */
        double K = wc * Ts, K2 = K * K;
        double a1 = 0.7653668647301795, a2 = 1.8477590650225735;
        double den1 = 4.0 + 2.0*a1*K + K2, den2 = 4.0 + 2.0*a2*K + K2;
        double b1[3] = {K2/den1, 2.0*K2/den1, K2/den1};
        double aa1[3] = {1.0, (2.0*K2-8.0)/den1, (4.0-2.0*a1*K+K2)/den1};
        double b2[3] = {K2/den2, 2.0*K2/den2, K2/den2};
        double aa2[3] = {1.0, (2.0*K2-8.0)/den2, (4.0-2.0*a2*K+K2)/den2};
        filter->m = 4; filter->n = 4;
        filter->b = (double *)calloc(5, sizeof(double));
        filter->a = (double *)calloc(5, sizeof(double));
        if (!filter->b || !filter->a) { free(filter->b); free(filter->a); return -1; }
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                filter->b[i+j] += b1[i] * b2[j];
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                filter->a[i+j] += aa1[i] * aa2[j];
        filter->a[0] = 1.0;
        return 0;
    }
    return -1;
}

/* =========================================================================
 * L5: Direct-Form I Filter Application
 * y(t) = sum(bk*u(t-k)) - sum(ak*y(t-k)), k>=1 for a
 * ========================================================================= */
int vrmft_filter_apply(const VRMFTDiscreteTF *tf,
                       const double *u, size_t N, double *y) {
    if (!tf || !u || !y || N == 0) return -1;
    if (!tf->b || !tf->a) return -1;
    if (fabs(tf->a[0] - 1.0) > 1e-12) return -1;
    int m = tf->m, n = tf->n, mo = (m > n) ? m : n;
    double *ub = (double *)calloc((size_t)(mo + 1), sizeof(double));
    double *yb = (double *)calloc((size_t)(mo + 1), sizeof(double));
    if (!ub || !yb) { free(ub); free(yb); return -1; }
    for (size_t t = 0; t < N; t++) {
        for (int k = mo; k > 0; k--) ub[k] = ub[k-1];
        ub[0] = u[t];
        double yt = 0.0;
        for (int k = 0; k <= m && k <= mo; k++) yt += tf->b[k] * ub[k];
        for (int k = 1; k <= n && k <= mo; k++) yt -= tf->a[k] * yb[k-1];
        for (int k = mo; k > 0; k--) yb[k] = yb[k-1];
        yb[0] = yt;
        y[t] = yt;
    }
    free(ub); free(yb);
    return 0;
}

/* =========================================================================
 * L3: State-Space Butterworth Filter Application
 * Controllable canonical form: x(t+1) = A*x + B*u, y(t) = C*x + D*u
 * ========================================================================= */
void vrmft_filter_apply_butterworth(const VRMFTButterworth2 *bw,
                                    const double *u, size_t N, double *y) {
    if (!bw || !u || !y || N == 0) return;
    double x1 = 0.0, x2 = 0.0;
    for (size_t t = 0; t < N; t++) {
        double yt = (bw->b1 - bw->a1*bw->b0)*x1 + (bw->b2 - bw->a2*bw->b0)*x2 + bw->b0*u[t];
        double x1n = -bw->a1*x1 - bw->a2*x2 + u[t];
        x2 = x1; x1 = x1n;
        y[t] = yt;
    }
}

/* =========================================================================
 * L3: Transfer Function -> Controllable Canonical State-Space
 * A = [-a1,-a2,...,-an; I_{n-1} 0]; B=[1,0,...,0]^T;
 * C = [b1-a1*b0, ..., bn-an*b0]; D = b0
 * Reference: Kailath (1980), "Linear Systems", Section 2.4.
 * ========================================================================= */
int vrmft_filter_to_state_space(const VRMFTDiscreteTF *tf,
                                VRMFTStateSpaceFilter *ss) {
    if (!tf || !ss || !tf->b || !tf->a || tf->n < 1) return -1;
    int n = tf->n; ss->n = n;
    ss->A = (double *)calloc((size_t)(n*n), sizeof(double));
    ss->B = (double *)calloc((size_t)n, sizeof(double));
    ss->C = (double *)calloc((size_t)n, sizeof(double));
    ss->x = (double *)calloc((size_t)n, sizeof(double));
    if (!ss->A || !ss->B || !ss->C || !ss->x) { vrmft_filter_ss_free(ss); return -1; }
    for (int j = 0; j < n && j < tf->n; j++) ss->A[j] = -tf->a[j+1];
    for (int i = 1; i < n; i++) ss->A[i*n + (i-1)] = 1.0;
    ss->B[0] = 1.0;
    for (int j = 1; j <= tf->n && j <= tf->m; j++)
        ss->C[j-1] = tf->b[j] - tf->a[j]*tf->b[0];
    for (int j = tf->m+1; j <= tf->n; j++)
        ss->C[j-1] = -tf->a[j]*tf->b[0];
    ss->D = tf->b[0];
    return 0;
}

/* Single-step SS update: x_new = A*x + B*u, y = C*x + D*u */
double vrmft_filter_step_ss(VRMFTStateSpaceFilter *ss, double u) {
    if (!ss || !ss->A || !ss->B || !ss->C || !ss->x) return 0.0;
    int n = ss->n;
    double y = ss->D * u;
    for (int i = 0; i < n; i++) y += ss->C[i] * ss->x[i];
    double *xn = (double *)calloc((size_t)n, sizeof(double));
    if (!xn) return y;
    for (int i = 0; i < n; i++) {
        xn[i] = ss->B[i] * u;
        for (int j = 0; j < n; j++) xn[i] += ss->A[i*n + j] * ss->x[j];
    }
    for (int i = 0; i < n; i++) ss->x[i] = xn[i];
    free(xn);
    return y;
}

/* =========================================================================
 * L5: Optimal VRFT Pre-Filter Design
 * L(z) = T_d(z) * (1 - T_d(z)) — approximates optimal frequency weighting.
 * ========================================================================= */
int vrmft_filter_design_optimal(const VRMFTDataset *data,
                                const VRMFTConfig  *config,
                                VRMFTDiscreteTF *filter) {
    if (!data || !config || !filter) return -1;
    double Ts = (config->Ts > 0.0) ? config->Ts : data->Ts;
    double a = exp(-Ts / config->tau_d), gain = 1.0 - a;
    filter->m = 2; filter->n = 2;
    filter->b = (double *)calloc(3, sizeof(double));
    filter->a = (double *)calloc(3, sizeof(double));
    if (!filter->b || !filter->a) { free(filter->b); free(filter->a); return -1; }
    filter->b[0] = 0.0; filter->b[1] = gain; filter->b[2] = -gain;
    filter->a[0] = 1.0; filter->a[1] = -2.0 * a; filter->a[2] = a * a;
    return 0;
}

/* =========================================================================
 * L5: Frequency Response H(e^{jw}) = B(e^{jw}) / A(e^{jw})
 * Evaluate z = e^{jw} = cos(w) + j*sin(w)
 * ========================================================================= */
void vrmft_filter_freq_response(const VRMFTDiscreteTF *tf,
                                double omega, double *mag, double *phase) {
    if (!tf || !mag || !phase) return;
    double Bre = 0.0, Bim = 0.0;
    for (int k = 0; k <= tf->m; k++) {
        Bre += tf->b[k] * cos(-omega * k);
        Bim += tf->b[k] * sin(-omega * k);
    }
    double Are = tf->a[0], Aim = 0.0;
    for (int k = 1; k <= tf->n; k++) {
        Are += tf->a[k] * cos(-omega * k);
        Aim += tf->a[k] * sin(-omega * k);
    }
    *mag   = sqrt(Bre*Bre + Bim*Bim) / sqrt(Are*Are + Aim*Aim);
    *phase = atan2(Bim, Bre) - atan2(Aim, Are);
}

/* Group delay: tau_g(w) = -d(phase)/dw, central difference approx. */
double vrmft_filter_group_delay(const VRMFTDiscreteTF *tf, double omega) {
    if (!tf) return 0.0;
    double delta = 1e-6, mp, pp, mm, pm;
    vrmft_filter_freq_response(tf, omega + delta, &mp, &pp);
    vrmft_filter_freq_response(tf, omega - delta, &mm, &pm);
    return -(pp - pm) / (2.0 * delta);
}

/* Memory cleanup */
void vrmft_filter_tf_free(VRMFTDiscreteTF *tf) {
    if (!tf) return;
    free(tf->b); free(tf->a);
    tf->b = tf->a = NULL; tf->m = tf->n = 0;
}

void vrmft_filter_ct_free(VRMFTContinuousTF *tf) {
    if (!tf) return;
    free(tf->num); free(tf->den);
    tf->num = tf->den = NULL; tf->m = tf->n = 0;
}

void vrmft_filter_ss_free(VRMFTStateSpaceFilter *ss) {
    if (!ss) return;
    free(ss->A); free(ss->B); free(ss->C); free(ss->x);
    ss->A = ss->B = ss->C = ss->x = NULL; ss->n = 0;
}