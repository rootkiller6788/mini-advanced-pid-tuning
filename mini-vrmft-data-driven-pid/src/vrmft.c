/**
 * mini-vrmft-data-driven-pid -- Core VRFT Implementation
 *
 * Implements: VRFT one-shot tuning, discrete PID (velocity form),
 * FOPDT simulation, PRBS generation, statistics, performance metrics,
 * stability margins.
 *
 * Each function implements at least one independent knowledge point.
 */

#include "vrmft.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <math.h>
#include <float.h>
#include <time.h>

/* =========================================================================
 * L3: Discrete-Time PID — Velocity Form
 * Derivation: subtract u(t-1) from position form. Avoids windup, bumpless.
 * Reference: Astrom & Hagglund (1995), Ch. 3.
 * ========================================================================= */

void vrmft_pid_state_init(VRMFTPIDState *state) {
    if (!state) return;
    state->e_prev1 = state->e_prev2 = 0.0;
    state->u_prev = 0.0;
    state->yf_prev1 = state->yf_prev2 = 0.0;
    state->integrator = 0.0;
    state->initialized = 1;
}

double vrmft_pid_velocity_update(const VRMFTPIDParams *pid,
                                 VRMFTPIDState *state, double sp, double pv) {
    if (!pid || !state || !state->initialized || pid->Ts <= 0.0) return 0.0;
    double e = sp - pv, Ts = pid->Ts;
    double dP = pid->Kp * (e - state->e_prev1);
    double dI = pid->Ki * Ts * e;
    double dD = (Ts > 1e-12) ? (pid->Kd/Ts)*(e - 2.0*state->e_prev1 + state->e_prev2) : 0.0;
    double du = dP + dI + dD;
    state->e_prev2 = state->e_prev1;
    state->e_prev1 = e;
    state->u_prev += du;
    return du;
}

/* PI-D: derivative-on-measurement eliminates derivative kick on setpoint */
double vrmft_pid_velocity_update_dom(const VRMFTPIDParams *pid,
                                     VRMFTPIDState *state, double sp, double pv) {
    if (!pid || !state || !state->initialized || pid->Ts <= 0.0) return 0.0;
    double e = sp - pv, Ts = pid->Ts;
    double dP = pid->Kp * (e - state->e_prev1);
    double dI = pid->Ki * Ts * e;
    double dD = (Ts > 1e-12) ? -(pid->Kd/Ts)*(pv - 2.0*state->yf_prev1 + state->yf_prev2) : 0.0;
    double du = dP + dI + dD;
    state->e_prev2 = state->e_prev1;
    state->e_prev1 = e;
    state->yf_prev2 = state->yf_prev1;
    state->yf_prev1 = pv;
    state->u_prev += du;
    return du;
}

/* Anti-windup: conditional integration — freeze integrator when saturated */
double vrmft_pid_velocity_update_antiwindup(const VRMFTPIDParams *pid,
    VRMFTPIDState *state, double sp, double pv,
    double u_min, double u_max, double *u_prev) {
    if (!pid || !state || !state->initialized || pid->Ts <= 0.0) return 0.0;
    double e = sp - pv, Ts = pid->Ts, u_curr = *u_prev;
    double dP = pid->Kp * (e - state->e_prev1);
    int windup = (u_curr >= u_max && e > 0.0) || (u_curr <= u_min && e < 0.0);
    double dI = windup ? 0.0 : pid->Ki * Ts * e;
    double dD = (Ts > 1e-12) ? (pid->Kd/Ts)*(e - 2.0*state->e_prev1 + state->e_prev2) : 0.0;
    double du = dP + dI + dD;
    u_curr += du;
    if (u_curr > u_max) u_curr = u_max;
    if (u_curr < u_min) u_curr = u_min;
    state->e_prev2 = state->e_prev1;
    state->e_prev1 = e;
    *u_prev = u_curr;
    return du;
}

/* =========================================================================
 * L1: PRBS via 15-bit LFSR — x^15+x^14+1, period 32767.
 * Preferred for system identification: flat spectrum, persistently exciting,
 * minimum crest factor. Reference: Ljung (1999), Section 13.3.
 * ========================================================================= */
void vrmft_prbs(size_t n, double amp, uint16_t seed, double *out) {
    if (!out || n == 0) return;
    uint16_t lfsr = (seed == 0) ? 0x7FFF : seed;
    if (lfsr == 0) lfsr = 0x7FFF;
    for (size_t i = 0; i < n; i++) {
        int bit = (lfsr >> 14) & 0x01;
        out[i] = bit ? amp : -amp;
        int fb = ((lfsr >> 14) ^ (lfsr >> 13)) & 0x01;
        lfsr = (uint16_t)((lfsr << 1) | fb);
    }
}

/* =========================================================================
 * L1: Statistical Functions
 * ========================================================================= */

double vrmft_mean(const double *x, size_t N) {
    if (!x || N == 0) return 0.0;
    double s = 0.0;
    for (size_t i = 0; i < N; i++) s += x[i];
    return s / (double)N;
}

/* Unbiased variance: Bessel's correction, N-1 denominator */
double vrmft_variance(const double *x, size_t N) {
    if (!x || N < 2) return 0.0;
    double mu = vrmft_mean(x, N), ss = 0.0;
    for (size_t i = 0; i < N; i++) { double d = x[i] - mu; ss += d * d; }
    return ss / (double)(N - 1);
}

double vrmft_stddev(const double *x, size_t N) {
    return sqrt(vrmft_variance(x, N));
}

double vrmft_rmse(const double *a, const double *b, size_t N) {
    if (!a || !b || N == 0) return 0.0;
    double ss = 0.0;
    for (size_t i = 0; i < N; i++) { double d = a[i]-b[i]; ss += d*d; }
    return sqrt(ss / (double)N);
}

/* Pearson correlation: r = Cov(a,b) / (sigma_a * sigma_b) */
double vrmft_correlation(const double *a, const double *b, size_t N) {
    if (!a || !b || N < 2) return 0.0;
    double ma = vrmft_mean(a,N), mb = vrmft_mean(b,N);
    double sa=0.0, sb=0.0, sab=0.0;
    for (size_t i=0; i<N; i++) {
        double da=a[i]-ma, db=b[i]-mb;
        sa+=da*da; sb+=db*db; sab+=da*db;
    }
    if (sa<1e-30 || sb<1e-30) return 0.0;
    return sab/sqrt(sa*sb);
}

/* Autocorrelation at lag k: r(k) = Sum(x_t-mu)(x_{t+k}-mu) / ((N-k)*var) */
double vrmft_autocorr(const double *x, size_t N, int lag) {
    if (!x || N<2 || lag<0 || (size_t)lag>=N) return 0.0;
    double mu=vrmft_mean(x,N), var=vrmft_variance(x,N);
    if (var<1e-30) return 0.0;
    double sum=0.0;
    size_t ne=N-(size_t)lag;
    for (size_t i=0; i<ne; i++) sum+=(x[i]-mu)*(x[i+lag]-mu);
    return sum/((double)ne*var);
}

/* SNR[dB] = 10*log10(Var(signal) / Var(noise)) */
double vrmft_snr_db(const double *signal, const double *noisy, size_t N) {
    if (!signal || !noisy || N<2) return 0.0;
    double vs=vrmft_variance(signal,N);
    if (vs<1e-30) return -999.0;
    double *noise=(double*)malloc(N*sizeof(double));
    if (!noise) return -999.0;
    for(size_t i=0;i<N;i++) noise[i]=signal[i]-noisy[i];
    double vn=vrmft_variance(noise,N);
    free(noise);
    if (vn<1e-30) return 999.0;
    return 10.0*log10(vs/vn);
}

/* =========================================================================
 * L1: PID Parameter Conversion — Parallel <-> ISA
 * ========================================================================= */

void vrmft_pid_to_isa(const VRMFTPIDParams *pid, VRMFTISAPIDParams *isa) {
    if (!pid || !isa) return;
    isa->Kc=pid->Kp; isa->Ts=pid->Ts; isa->N=10.0;
    isa->Ti=(fabs(pid->Ki)>1e-12) ? (pid->Kp/pid->Ki) : 1e6;
    isa->Td=(fabs(pid->Kp)>1e-12) ? (pid->Kd/pid->Kp) : 0.0;
}

void vrmft_isa_to_pid(const VRMFTISAPIDParams *isa, VRMFTPIDParams *pid) {
    if (!isa || !pid) return;
    pid->Kp=isa->Kc; pid->Ts=isa->Ts;
    pid->Ki=(isa->Ti>1e-12) ? (isa->Kc/isa->Ti) : 0.0;
    pid->Kd=isa->Kc*isa->Td;
}

/* =========================================================================
 * L1: Step-Response Performance Metrics
 * ISE penalizes large errors quadratically; IAE weights all equally;
 * ITAE penalizes late errors more heavily; TV measures control smoothness.
 * ========================================================================= */

double vrmft_ise(const double *sp, const double *y, size_t N, double Ts) {
    if (!sp||!y||N<2) return 0.0;
    double I=0.0;
    for(size_t i=0;i<N;i++){double e=sp[i]-y[i];I+=e*e;}
    return I*Ts;
}

double vrmft_iae(const double *sp, const double *y, size_t N, double Ts) {
    if (!sp||!y||N<2) return 0.0;
    double I=0.0;
    for(size_t i=0;i<N;i++) I+=fabs(sp[i]-y[i]);
    return I*Ts;
}

double vrmft_itae(const double *sp, const double *y, const double *t, size_t N) {
    if (!sp||!y||!t||N<2) return 0.0;
    double I=0.0;
    for(size_t i=0;i<N-1;i++){
        double dt=t[i+1]-t[i];
        if(dt>0.0) I+=t[i]*fabs(sp[i]-y[i])*dt;
    }
    return I;
}

double vrmft_total_variation(const double *u, size_t N) {
    if (!u||N<2) return 0.0;
    double tv=0.0;
    for(size_t i=1;i<N;i++) tv+=fabs(u[i]-u[i-1]);
    return tv;
}

/* =========================================================================
 * L1: Dataset Management
 * ========================================================================= */

VRMFTConfig vrmft_config_default(void) {
    VRMFTConfig cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.tau_d=0.5; cfg.L_d=0.0; cfg.controller_type=1; cfg.Ts=0.0;
    cfg.use_prefilter=1; cfg.filter_alpha=0.85; cfg.use_iv=0;
    cfg.iv_order=2; cfg.lambda=0.001;
    cfg.Kp_min=0.0; cfg.Kp_max=100.0;
    cfg.Ki_min=0.0; cfg.Ki_max=100.0;
    cfg.Kd_min=0.0; cfg.Kd_max=100.0;
    return cfg;
}

VRMFTDataset vrmft_dataset_alloc(size_t N) {
    VRMFTDataset data; memset(&data,0,sizeof(data));
    if (N==0||N>VRMFT_DATA_MAX) return data;
    data.u=(double*)calloc(N,sizeof(double));
    data.y=(double*)calloc(N,sizeof(double));
    data.t=(double*)calloc(N,sizeof(double));
    data.N=N; data.Ts=0.01;
    if(!data.u||!data.y||!data.t){free(data.u);free(data.y);free(data.t);
        data.u=data.y=data.t=NULL; data.N=0;}
    return data;
}

void vrmft_dataset_free(VRMFTDataset *data) {
    if(!data)return;
    free(data->u);free(data->y);free(data->t);
    data->u=data->y=data->t=NULL; data->N=0;
}

int vrmft_dataset_load_csv(const char *filename, VRMFTDataset *data, double Ts) {
    if(!filename||!data)return -1;
    FILE *fp=fopen(filename,"r");
    if(!fp)return -1;
    char line[4096];
    size_t cap=1024, cnt=0;
    double *tb=(double*)malloc(cap*sizeof(double));
    double *ub=(double*)malloc(cap*sizeof(double));
    double *yb=(double*)malloc(cap*sizeof(double));
    if(!tb||!ub||!yb){free(tb);free(ub);free(yb);fclose(fp);return -1;}
    int first=1;
    while(fgets(line,sizeof(line),fp)){
        if(line[0]=='#')continue;
        size_t len=strlen(line); if(len<=1)continue;
        double tv,uv,yv;
        int n=sscanf(line,"%lf,%lf,%lf",&tv,&uv,&yv);
        if(first){if(n<3){first=0;continue;}first=0;}
        if(n>=3){
            if(cnt>=cap){cap*=2;if(cap>VRMFT_DATA_MAX)cap=VRMFT_DATA_MAX;
                double *nt=(double*)realloc(tb,cap*sizeof(double));
                double *nu=(double*)realloc(ub,cap*sizeof(double));
                double *ny=(double*)realloc(yb,cap*sizeof(double));
                if(!nt||!nu||!ny)break;
                tb=nt;ub=nu;yb=ny;}
            tb[cnt]=tv;ub[cnt]=uv;yb[cnt]=yv;cnt++;
            if(cnt>=VRMFT_DATA_MAX)break;
        }
    }
    fclose(fp);
    if(cnt==0){free(tb);free(ub);free(yb);return -1;}
    data->u=ub;data->y=yb;data->t=tb;data->N=cnt;
    data->Ts=(Ts>0.0)?Ts:((cnt>1)?(tb[1]-tb[0]):0.01);
    return (int)cnt;
}

int vrmft_dataset_synthetic_fopdt(double K, double tau, double L,
    size_t N, double Ts, double prbs_amp, double noise_std, VRMFTDataset *data) {
    if(!data||N==0||N>VRMFT_DATA_MAX||tau<=0.0||Ts<=0.0)return -1;
    *data=vrmft_dataset_alloc(N);
    if(data->N!=N)return -1;
    double *prbs=(double*)malloc(N*sizeof(double));
    if(!prbs){vrmft_dataset_free(data);return -1;}
    vrmft_prbs(N,prbs_amp,(uint16_t)time(NULL),prbs);
    for(size_t i=0;i<N;i++)data->u[i]=prbs[i];
    double *yc=(double*)malloc(N*sizeof(double));
    if(!yc){free(prbs);vrmft_dataset_free(data);return -1;}
    vrmft_simulate_fopdt(K,tau,L,Ts,data->u,0.0,N,yc);
    srand((unsigned)time(NULL));
    for(size_t i=0;i<N;i++){
        double u1=(double)rand()/(double)RAND_MAX;
        double u2=(double)rand()/(double)RAND_MAX;
        if(u1<1e-10)u1=1e-10;
        double z=sqrt(-2.0*log(u1))*cos(2.0*M_PI*u2);
        data->y[i]=yc[i]+noise_std*z;
    }
    for(size_t i=0;i<N;i++)data->t[i]=(double)i*Ts;
    data->Ts=Ts;
    free(prbs);free(yc);
    return 0;
}

/* =========================================================================
 * L4: Stability Margins for PID+FOPDT — Numerical Search on Nyquist Plot
 * Reference: Astrom & Hagglund (1995), Section 2.6.
 * ========================================================================= */
int vrmft_compute_margins(const VRMFTPIDParams *pid,
    double K, double tau, double L, double *gm, double *pm) {
    if(!pid||!gm||!pm||tau<=0.0||K<=0.0)return -1;
    *gm=999.0;*pm=180.0;
    double w_min=0.01/tau, w_max=100.0/tau;
    int npts=2000, found_pc=0, found_gc=0;
    for(int i=0;i<npts;i++){
        double w=w_min*pow(w_max/w_min,(double)i/(double)(npts-1));
        double w2=w*w;
        double magG=K/sqrt(1.0+w2*tau*tau);
        double phaG=-w*L-atan2(w*tau,1.0);
        double ReC=pid->Kp, ImC=pid->Kd*w-pid->Ki/w;
        double magC=sqrt(ReC*ReC+ImC*ImC);
        double phaC=atan2(ImC,ReC);
        double magL=magG*magC, phaL=phaG+phaC;
        while(phaL>M_PI)phaL-=2.0*M_PI;
        while(phaL<-M_PI)phaL+=2.0*M_PI;
        if(!found_pc&&phaL<=-M_PI){found_pc=1;*gm=1.0/(magL+1e-12);}
        if(!found_gc&&magL<=1.0){found_gc=1;*pm=(180.0/M_PI)*(M_PI+phaL);}
        if(found_pc&&found_gc)break;
    }
    if (found_pc) *gm = 20.0 * log10(*gm > 0 ? *gm : 1e-12);
    if (*pm > 180.0) *pm = 180.0;
    if (*pm < -180.0) *pm = -180.0;
    return 0;
}

/* =========================================================================
 * L5: Internal — Linear System Solvers (2x2 Cramer, 3x3 Gaussian elim.)
 * ========================================================================= */

static int solve_2x2(double a,double b,double c,double d,
                     double r1,double r2,double *x1,double *x2) {
    double det=a*d-b*c;
    if(fabs(det)<1e-15)return -1;
    *x1=(r1*d-b*r2)/det;
    *x2=(a*r2-r1*c)/det;
    return 0;
}

static int solve_3x3(double *A, double *b, double *x) {
    int n=3;
    double WA[9],Wb[3];
    for(int i=0;i<9;i++)WA[i]=A[i];
    for(int i=0;i<3;i++)Wb[i]=b[i];
    /* Gaussian elimination with partial pivoting */
    for(int k=0;k<n-1;k++){
        double mv=fabs(WA[k*n+k]); int mr=k;
        for(int i=k+1;i<n;i++){
            if(fabs(WA[i*n+k])>mv){mv=fabs(WA[i*n+k]);mr=i;}
        }
        if(mr!=k){
            for(int j=k;j<n;j++){double t=WA[k*n+j];WA[k*n+j]=WA[mr*n+j];WA[mr*n+j]=t;}
            double t=Wb[k];Wb[k]=Wb[mr];Wb[mr]=t;
        }
        if(fabs(WA[k*n+k])<1e-14)return -1;
        for(int i=k+1;i<n;i++){
            double f=WA[i*n+k]/WA[k*n+k];
            WA[i*n+k]=0.0;
            for(int j=k+1;j<n;j++)WA[i*n+j]-=f*WA[k*n+j];
            Wb[i]-=f*Wb[k];
        }
    }
    /* Back substitution */
    for(int i=n-1;i>=0;i--){
        double s=Wb[i];
        for(int j=i+1;j<n;j++)s-=WA[i*n+j]*x[j];
        if(fabs(WA[i*n+i])<1e-14)return -1;
        x[i]=s/WA[i*n+i];
    }
    return 0;
}

static void form_normal_equations(const double *Phi, const double *phi_u,
    const double *Z, size_t N, int p, double *A, double *b) {
    const double *X=(Z!=NULL)?Z:Phi;
    for(int i=0;i<p*p;i++)A[i]=0.0;
    for(int i=0;i<p;i++)b[i]=0.0;
    for(size_t t=0;t<N;t++){
        const double *xr=&X[t*p], *pr=&Phi[t*p];
        for(int i=0;i<p;i++){
            b[i]+=xr[i]*phi_u[t];
            for(int j=0;j<p;j++)A[i*p+j]+=xr[i]*pr[j];
        }
    }
}

int vrmft_solve_ls(const double *Phi, const double *phi_u, const double *Z,
                   double lambda, size_t N, int p, double *theta) {
    if(!Phi||!phi_u||!theta||N==0||(p!=2&&p!=3))return -1;
    double A[9]={0},b[3]={0};
    form_normal_equations(Phi,phi_u,Z,N,p,A,b);
    if(lambda>0.0){for(int i=0;i<p;i++)A[i*p+i]+=lambda;}
    if(p==2)return solve_2x2(A[0],A[1],A[2],A[3],b[0],b[1],&theta[0],&theta[1]);
    else return solve_3x3(A,b,theta);
}

/* =========================================================================
 * L5: Core VRFT — Filtered Virtual Error Computation
 *
 * e_L_bar(t) = L(q) * (T_d^{-1}(q)*y(t) - y(t))
 *
 * T_d(z) = (1-a)*z^{-1}/(1 - a*z^{-1}), a = exp(-Ts/tau_d)
 * L(z) = ((1-alpha)/(1-alpha*z^{-1}))^2  (double EWMA)
 *
 * Reference: Campi et al. (2002), Section 3.2.
 * ========================================================================= */
static int compute_el_bar(const double *y, size_t N, double Ts,
                          double tau_d, double alpha, double *el_bar) {
    if(!y||!el_bar||N<2||tau_d<=0.0||Ts<=0.0)return -1;
    double a=exp(-Ts/tau_d), oma=1.0-a;
    if(oma<1e-12)return -1;
    double *yt=(double*)malloc(N*sizeof(double));
    if(!yt)return -1;
    yt[0]=y[0]/oma;
    for(size_t t=1;t<N;t++)yt[t]=(y[t]-a*y[t-1])/oma;
    double *d=(double*)malloc(N*sizeof(double));
    if(!d){free(yt);return -1;}
    for(size_t t=0;t<N;t++)d[t]=yt[t]-y[t];
    /* Double EWMA: L(z) = ((1-alpha)/(1-alpha*z^{-1}))^2 */
    double d1p=0.0, elp=0.0, gain=1.0-alpha;
    for(size_t t=0;t<N;t++){
        double d1=gain*d[t]+alpha*d1p; d1p=d1;
        el_bar[t]=gain*d1+alpha*elp; elp=el_bar[t];
    }
    free(yt);free(d);
    return 0;
}

/* =========================================================================
 * L5: VRFT Regression Matrix Construction
 *
 * Controller basis:
 *   C_0(z)=1, C_1(z)=Ts/(1-z^{-1}), C_2(z)=(1-z^{-1})/Ts
 *
 * Regressors (filter e_L_bar through each basis):
 *   phi_0(t) = e_L_bar(t)
 *   phi_1(t) = phi_1(t-1) + Ts * e_L_bar(t)
 *   phi_2(t) = (e_L_bar(t) - e_L_bar(t-1)) / Ts
 *
 * Target: phi_u(t) = u(t)
 * ========================================================================= */
int vrmft_build_regression(const VRMFTDataset *data,
                           const VRMFTConfig *config,
                           double *Phi, double *phi_u, int *n_params) {
    if(!data||!config||!Phi||!phi_u||!n_params)return -1;
    if(data->N<4)return -1;
    size_t N=data->N;
    double Ts=(config->Ts>0.0)?config->Ts:data->Ts;
    if(Ts<=0.0)return -1;
    int p=(config->controller_type==0)?2:3;
    *n_params=p;
    double *el_bar=(double*)malloc(N*sizeof(double));
    if(!el_bar)return -1;
    double alpha=config->use_prefilter?config->filter_alpha:0.0;
    int ret=compute_el_bar(data->y,N,Ts,config->tau_d,alpha,el_bar);
    if(ret!=0){free(el_bar);return -1;}
    double i_el=0.0, el_p=0.0;
    for(size_t t=0;t<N;t++){
        double *phi_t=&Phi[t*p];
        phi_t[0]=el_bar[t];
        i_el+=Ts*el_bar[t]; phi_t[1]=i_el;
        if(p>=3&&t>0)phi_t[2]=(el_bar[t]-el_p)/Ts;
        else if(p>=3)phi_t[2]=0.0;
        el_p=el_bar[t];
        phi_u[t]=data->u[t];
    }
    free(el_bar);
    return 0;
}

/* =========================================================================
 * L5: VRFT One-Shot Tuning — Complete Pipeline
 *
 * Algorithm (Campi et al., 2002):
 *   1. Design pre-filter L(z) from reference model T_d(z)
 *   2. Compute filtered virtual error e_L_bar(t)
 *   3. Build regression matrix Phi and target phi_u
 *   4. Solve least-squares: theta* = argmin ||Phi*theta - u||^2
 *   5. Convert theta* to PID parameters (parallel + ISA forms)
 *   6. Compute statistical diagnosis (covariance, R^2, AIC)
 *
 * Complexity: O(N * p^2) for N samples, p in {2,3}
 * ========================================================================= */
int vrmft_tune(const VRMFTDataset *data, const VRMFTConfig *config,
               VRMFTResult *result) {
    if(!data||!config||!result)return -1;
    if(data->N<6)return -2;
    if(config->tau_d<=0.0)return -1;
    memset(result,0,sizeof(VRMFTResult));
    size_t N=data->N;
    int p=(config->controller_type==0)?2:3;
    double *Phi=(double*)malloc(N*p*sizeof(double));
    double *phi_u=(double*)malloc(N*sizeof(double));
    if(!Phi||!phi_u){free(Phi);free(phi_u);return -2;}
    int np; int ret=vrmft_build_regression(data,config,Phi,phi_u,&np);
    if(ret!=0){free(Phi);free(phi_u);return -2;}
    double theta[3]={0,0,0};
    ret=vrmft_solve_ls(Phi,phi_u,NULL,config->lambda,N,np,theta);
    if(ret!=0){free(Phi);free(phi_u);return -2;}
    /* Clamp to gain bounds */
    if(theta[0]<config->Kp_min)theta[0]=config->Kp_min;
    if(theta[0]>config->Kp_max)theta[0]=config->Kp_max;
    if(theta[1]<config->Ki_min)theta[1]=config->Ki_min;
    if(theta[1]>config->Ki_max)theta[1]=config->Ki_max;
    if(np>=3){if(theta[2]<config->Kd_min)theta[2]=config->Kd_min;
              if(theta[2]>config->Kd_max)theta[2]=config->Kd_max;}
    double Ts=(config->Ts>0.0)?config->Ts:data->Ts;
    vrmft_theta_to_pid(theta,np,Ts,&result->pid,&result->isa);
    result->J_opt=vrmft_optimal_cost(Phi,phi_u,theta,N,np);
    /* Statistical diagnosis: sigma^2, covariance, cond number, R^2, AIC */
    double ss_res=0.0, ss_tot=0.0, mu_u=vrmft_mean(phi_u,N);
    for(size_t t=0;t<N;t++){
        double pred=0.0;
        for(int j=0;j<np;j++)pred+=Phi[t*np+j]*theta[j];
        double res=phi_u[t]-pred;
        ss_res+=res*res; ss_tot+=(phi_u[t]-mu_u)*(phi_u[t]-mu_u);
    }
    if(N>(size_t)np)result->diag.sigma2=ss_res/(double)(N-np);
    /* Phi^T Phi for condition number and covariance */
    double A[9]={0};
    for(size_t t=0;t<N;t++)
        for(int i=0;i<np;i++)for(int j=0;j<np;j++)
            A[i*np+j]+=Phi[t*np+i]*Phi[t*np+j];
    double traceA=0.0;
    for(int i=0;i<np;i++)traceA+=fabs(A[i*np+i]);
    double detA=0.0;
    if(np==2)detA=A[0]*A[3]-A[1]*A[2];
    else detA=A[0]*(A[4]*A[8]-A[5]*A[7])-A[1]*(A[3]*A[8]-A[5]*A[6])
            +A[2]*(A[3]*A[7]-A[4]*A[6]);
    result->diag.cond_number=(fabs(detA)>1e-30)?traceA*traceA/fabs(detA):1e12;
    /* Covariance: diag(sigma^2 * (Phi^T Phi)^{-1}) */
    if(result->diag.sigma2>1e-30 && np==3){
        double invA[9];
        invA[0]= (A[4]*A[8]-A[5]*A[7]);
        invA[1]=-(A[3]*A[8]-A[5]*A[6]);
        invA[2]= (A[3]*A[7]-A[4]*A[6]);
        invA[3]=-(A[1]*A[8]-A[2]*A[7]);
        invA[4]= (A[0]*A[8]-A[2]*A[6]);
        invA[5]=-(A[0]*A[7]-A[1]*A[6]);
        invA[6]= (A[1]*A[5]-A[2]*A[4]);
        invA[7]=-(A[0]*A[5]-A[2]*A[3]);
        invA[8]= (A[0]*A[4]-A[1]*A[3]);
        for(int i=0;i<9;i++)invA[i]/=detA;
        result->diag.std_Kp=sqrt(result->diag.sigma2*fabs(invA[0]));
        result->diag.std_Ki=sqrt(result->diag.sigma2*fabs(invA[4]));
        result->diag.std_Kd=sqrt(result->diag.sigma2*fabs(invA[8]));
        for(int i=0;i<9;i++)result->diag.cov_matrix[i]=result->diag.sigma2*invA[i];
    }
    result->diag.r_squared=(ss_tot>1e-30)?1.0-ss_res/ss_tot:1.0;
    if(result->diag.sigma2>1e-30)
        result->diag.aic=(double)N*log(result->diag.sigma2)+2.0*(double)np;
    result->converged=1; result->iterations=1;
    free(Phi);free(phi_u);
    return 0;
}

void vrmft_theta_to_pid(const double *theta, int n_params, double Ts,
                        VRMFTPIDParams *pid, VRMFTISAPIDParams *isa) {
    if(!theta||!pid)return;
    pid->Kp=theta[0]; pid->Ki=theta[1];
    pid->Kd=(n_params>=3)?theta[2]:0.0; pid->Ts=Ts;
    if(isa)vrmft_pid_to_isa(pid,isa);
}

/* L2: Compute the virtual reference signal.
 * r_v(t) = C^{-1}(theta,q)*u(t) + y(t)
 *
 * Allocates internal arrays ev, rv, el for the caller.
 * Caller must free with vrmft_vref_free().
 */
int vrmft_compute_virtual_reference(const VRMFTDataset *data,
    const double *theta, int n_params, VRMFTVirtualRef *vref) {
    if(!data||!theta||!vref||data->N==0)return -1;
    size_t N=data->N; double Ts=data->Ts;
    if(Ts<=0.0)return -1;
    memset(vref, 0, sizeof(VRMFTVirtualRef));
    vref->ev = (double*)calloc(N, sizeof(double));
    vref->rv = (double*)calloc(N, sizeof(double));
    vref->el = (double*)calloc(N, sizeof(double));
    if(!vref->ev||!vref->rv||!vref->el){free(vref->ev);free(vref->rv);free(vref->el);return -1;}
    double Kp=theta[0], Ki=theta[1], Kd=(n_params>=3)?theta[2]:0.0;
    double ev_prev=0.0, ev_int=0.0;
    for(size_t t=0;t<N;t++){
        double denom=Kp+Ki*Ts*0.5+Kd/Ts;
        if(fabs(denom)<1e-12){vref->ev[t]=0.0;vref->rv[t]=data->y[t];continue;}
        double ev=(data->u[t]-Ki*ev_int+(Kd/Ts)*ev_prev)/denom;
        ev_int+=Ts*0.5*(ev_prev+ev); ev_prev=ev;
        vref->ev[t]=ev; vref->rv[t]=data->y[t]+ev;
    }
    vref->N=N; return 0;
}

/* Free virtual reference internal storage */
void vrmft_vref_free(VRMFTVirtualRef *vref) {
    if(!vref)return;
    free(vref->ev); free(vref->rv); free(vref->el);
    vref->ev=vref->rv=vref->el=NULL; vref->N=0;
}

/* L6: FOPDT simulation — y(t+1)=a*y(t)+K*(1-a)*u(t-d), a=exp(-Ts/tau) */
void vrmft_simulate_fopdt(double K, double tau, double L, double Ts,
                          const double *u, double y0, size_t N, double *y) {
    if(!u||!y||N==0||tau<=0.0||Ts<=0.0)return;
    double a=exp(-Ts/tau), b=K*(1.0-a);
    int ds=(int)ceil(L/Ts); if(ds<0)ds=0;
    size_t bs=(size_t)ds+1;
    double *db=(double*)calloc(bs,sizeof(double));
    if(!db)return;
    double yc=y0;
    for(size_t i=0;i<N;i++){
        db[i%bs]=u[i];
        size_t di=(i>=(size_t)ds)?((i-ds)%bs):0;
        double ud=(i>=(size_t)ds)?db[di]:0.0;
        yc=a*yc+b*ud; y[i]=yc;
    }
    free(db);
}

/* L6: Closed-loop simulation: PID + FOPDT plant in feedback */
void vrmft_simulate_closed_loop(const VRMFTPIDParams *pid,
    const double *setpoint, double y0, size_t N, double *y, double *u) {
    if(!pid||!setpoint||!y||N==0||pid->Ts<=0.0)return;
    double K=1.0,tau=0.5,L=0.1,Ts=pid->Ts;
    double a=exp(-Ts/tau),b=K*(1.0-a);
    int ds=(int)ceil(L/Ts);if(ds<0)ds=0;
    size_t bs=(size_t)ds+1;
    double *db=(double*)calloc(bs,sizeof(double));
    if(!db)return;
    VRMFTPIDState st;vrmft_pid_state_init(&st);
    double yc=y0,uc=0.0;
    for(size_t i=0;i<N;i++){
        double du=vrmft_pid_velocity_update(pid,&st,setpoint[i],yc);
        uc+=du; if(u)u[i]=uc; y[i]=yc;
        db[i%bs]=uc;
        size_t di=(i>=(size_t)ds)?((i-ds)%bs):0;
        double ud=(i>=(size_t)ds)?db[di]:0.0;
        yc=a*yc+b*ud;
    }
    free(db);
}

/* L5: Compute VRFT cost J(theta) = (1/N) * Sum ||u - C(theta,q)*eL_bar||^2 */
double vrmft_compute_cost(const VRMFTDataset *data, const VRMFTConfig *config,
                          const double *theta, int n_params) {
    if(!data||!config||!theta||data->N==0)return -1.0;
    size_t N=data->N;
    double Ts=(config->Ts>0.0)?config->Ts:data->Ts;
    int p=n_params;
    double *el_bar=(double*)malloc(N*sizeof(double));
    if(!el_bar)return -1.0;
    double alpha=config->use_prefilter?config->filter_alpha:0.0;
    int ret=compute_el_bar(data->y,N,Ts,config->tau_d,alpha,el_bar);
    if(ret!=0){free(el_bar);return -1.0;}
    double integral=0.0,el_p=0.0,J=0.0;
    for(size_t t=0;t<N;t++){
        double up=theta[0]*el_bar[t];
        integral+=Ts*el_bar[t]; up+=theta[1]*integral;
        if(p>=3&&t>0)up+=theta[2]*(el_bar[t]-el_p)/Ts;
        el_p=el_bar[t];
        double e=data->u[t]-up; J+=e*e;
    }
    free(el_bar);
    return J/(double)N;
}

/* L5: Optimal cost from regression residuals */
double vrmft_optimal_cost(const double *Phi, const double *phi_u,
                          const double *theta, size_t N, int p) {
    if(!Phi||!phi_u||!theta||N==0)return -1.0;
    double J=0.0;
    for(size_t t=0;t<N;t++){
        double pred=0.0;
        for(int j=0;j<p;j++)pred+=Phi[t*p+j]*theta[j];
        double e=phi_u[t]-pred; J+=e*e;
    }
    return J/(double)N;
}

/* =========================================================================
 * L5: Bootstrap Confidence Intervals for VRFT (Efron & Tibshirani, 1993)
 *
 * Non-parametric percentile bootstrap:
 *   1. Compute residuals e = phi_u - Phi * theta_hat
 *   2. For each bootstrap replicate b:
 *      a. Sample N indices with replacement from {0..N-1}
 *      b. Form pseudo-target: phi_u*_i = (Phi*theta_hat)_i + e_{idx_i}
 *      c. Solve LS: theta_b = argmin ||Phi*theta - phi_u*||^2
 *   3. Sort {theta_b} and extract 2.5% and 97.5% percentiles
 * ========================================================================= */
int vrmft_bootstrap_ci(const double *Phi, const double *phi_u,
                       const VRMFTConfig *config, const double *theta_hat,
                       int B, size_t N, int p,
                       double *ci_lower, double *ci_upper,
                       double *theta_mean) {
    if (!Phi || !phi_u || !theta_hat || !ci_lower || !ci_upper || !theta_mean)
        return -1;
    if (B < 10 || N < (size_t)p || p < 1 || p > 3) return -1;

    /* Compute raw residuals */
    double *e = (double *)malloc(N * sizeof(double));
    if (!e) return -1;
    for (size_t i = 0; i < N; i++) {
        double pred = 0.0;
        for (int j = 0; j < p; j++) pred += Phi[i * p + j] * theta_hat[j];
        e[i] = phi_u[i] - pred;
    }

    double **theta_boot = (double **)malloc((size_t)B * sizeof(double *));
    if (!theta_boot) { free(e); return -1; }
    for (int b = 0; b < B; b++) {
        theta_boot[b] = (double *)calloc((size_t)p, sizeof(double));
        if (!theta_boot[b]) {
            for (int bb = 0; bb < b; bb++) free(theta_boot[bb]);
            free(theta_boot); free(e); return -1;
        }
    }

    /* Bootstrap loop */
    for (int b = 0; b < B; b++) {
        double *phi_u_star = (double *)malloc(N * sizeof(double));
        if (!phi_u_star) continue;
        for (size_t i = 0; i < N; i++) {
            size_t idx = (size_t)(rand() % (int)N);
            /* predicted + resampled residual */
            double pred = 0.0;
            for (int j = 0; j < p; j++) pred += Phi[i * p + j] * theta_hat[j];
            phi_u_star[i] = pred + e[idx];
        }
        double *Z = NULL;
        int ret = vrmft_solve_ls(Phi, phi_u_star, Z, config->lambda, N, p,
                                  theta_boot[b]);
        if (ret != 0) {
            for (int j = 0; j < p; j++) theta_boot[b][j] = theta_hat[j];
        }
        free(phi_u_star);
    }

    /* Sort each parameter dimension */
    for (int j = 0; j < p; j++) {
        double *vals = (double *)malloc((size_t)B * sizeof(double));
        if (!vals) continue;
        for (int b = 0; b < B; b++) vals[b] = theta_boot[b][j];
        /* Insertion sort for small B */
        for (int a = 1; a < B; a++) {
            double key = vals[a]; int k = a - 1;
            while (k >= 0 && vals[k] > key) { vals[k+1] = vals[k]; k--; }
            vals[k+1] = key;
        }
        int lo = (int)(0.025 * (double)B);
        int hi = (int)(0.975 * (double)B);
        if (lo < 0) { lo = 0; } if (hi >= B) { hi = B - 1; }
        ci_lower[j] = vals[lo];
        ci_upper[j] = vals[hi];
        /* Mean */
        double sum = 0.0;
        for (int b = 0; b < B; b++) sum += vals[b];
        theta_mean[j] = sum / (double)B;
        free(vals);
    }

    for (int b = 0; b < B; b++) free(theta_boot[b]);
    free(theta_boot); free(e);
    return 0;
}

/* =========================================================================
 * L5: Residual ACF for whiteness testing.
 *
 * Under H0 (white noise), residuals should have zero autocorrelation
 * at all non-zero lags. The 95% confidence band is ±1.96/√N.
 *
 * This is the Box-Jenkins model validation diagnostic.
 * ========================================================================= */
void vrmft_residual_acf(const double *residuals, size_t N, int max_lag,
                         double *acf, double *ci_upper, int *n_outside) {
    if (!residuals || !acf || !ci_upper || !n_outside || N < 2) return;
    *n_outside = 0;
    double mu = vrmft_mean(residuals, N);
    double var = 0.0;
    for (size_t i = 0; i < N; i++) { double d = residuals[i] - mu; var += d * d; }
    var /= (double)N;
    if (var < 1e-30) {
        for (int k = 0; k <= max_lag; k++) acf[k] = (k == 0) ? 1.0 : 0.0;
        *ci_upper = 0.0; return;
    }
    *ci_upper = 1.96 / sqrt((double)N);
    acf[0] = 1.0;
    for (int k = 1; k <= max_lag; k++) {
        double cov = 0.0;
        size_t ne = N - (size_t)k;
        for (size_t t = 0; t < ne; t++)
            cov += (residuals[t] - mu) * (residuals[t + (size_t)k] - mu);
        acf[k] = cov / (var * (double)ne);
        if (fabs(acf[k]) > *ci_upper) (*n_outside)++;
    }
}

/* =========================================================================
 * L4: Ljung-Box Portmanteau Test (Ljung & Box, 1978)
 *
 * Q = N*(N+2)*Σ_{k=1}^h ρ_k^2/(N-k),  ρ_k = residual ACF at lag k.
 *
 * Under H0: Q ~ χ²(h - n_params) approximately.
 * Reject H0 at level α if Q > χ²_{1-α}(h - n_params).
 *
 * Critical values for common degrees of freedom (chi-square, α=0.05):
 *   df=1:3.841, 2:5.991, 3:7.815, 4:9.488, 5:11.070,
 *   6:12.592, 7:14.067, 8:15.507, 9:16.919, 10:18.307,
 *   12:21.026, 15:24.996, 20:31.410, 25:37.652, 30:43.773
 * ========================================================================= */
int vrmft_ljung_box_test(const double *residuals, size_t N, int h,
                          int n_params, double *Q_stat, double *critical) {
    if (!residuals || !Q_stat || !critical || N < 2 || h < 1) return 0;
    /* Chi-square critical values for alpha = 0.05 (pre-computed for df 1..30) */
    static const double chi2_005[] = {
        3.841, 5.991, 7.815, 9.488, 11.070, 12.592, 14.067, 15.507,
        16.919, 18.307, 19.675, 21.026, 22.362, 23.685, 24.996,
        26.296, 27.587, 28.869, 30.144, 31.410, 32.671, 33.924,
        35.172, 36.415, 37.652, 38.885, 40.113, 41.337, 42.557, 43.773
    };
    int df = h - n_params;
    if (df < 1) df = 1;
    if (df > 30) df = 30;
    *critical = chi2_005[df - 1];

    double mu = vrmft_mean(residuals, N);
    double var = 0.0;
    for (size_t i = 0; i < N; i++) { double d = residuals[i] - mu; var += d * d; }
    var /= (double)N;
    if (var < 1e-30) { *Q_stat = 0.0; return 0; }

    double Q = 0.0;
    for (int k = 1; k <= h; k++) {
        double cov = 0.0;
        size_t ne = N - (size_t)k;
        if (ne == 0) break;
        for (size_t t = 0; t < ne; t++)
            cov += (residuals[t] - mu) * (residuals[t + (size_t)k] - mu);
        double rho = cov / (var * (double)ne);
        Q += (rho * rho) / (double)(N - (size_t)k);
    }
    Q *= (double)N * (double)(N + 2);
    *Q_stat = Q;
    return (Q > *critical) ? 1 : 0;
}

/* =========================================================================
 * L4: Durbin-Watson Statistic (Durbin & Watson, 1950)
 *
 * DW = Σ(e_t - e_{t-1})² / Σ e_t²
 *
 * Tests for first-order autocorrelation in regression residuals.
 * DW ∈ [0, 4]; DW=2 means no autocorrelation.
 * ========================================================================= */
double vrmft_durbin_watson(const double *residuals, size_t N) {
    if (!residuals || N < 2) return 2.0;
    double sum_e2 = 0.0, sum_de2 = 0.0;
    for (size_t i = 0; i < N; i++) sum_e2 += residuals[i] * residuals[i];
    if (sum_e2 < 1e-30) return 2.0;
    for (size_t i = 1; i < N; i++) {
        double de = residuals[i] - residuals[i-1];
        sum_de2 += de * de;
    }
    return sum_de2 / sum_e2;
}

/* =========================================================================
 * L5: Cross-Correlation Test for Model Validation
 *
 * Tests that residuals e(t) are uncorrelated with past inputs u(t-k).
 * Under a valid model, the cross-correlation r_{eu}(k) should be
 * within ±1.96/√(N-k) for all k ≥ 0.
 *
 * This is a standard closed-loop identification validation test
 * (Ljung, 1999, Section 16.4).
 * ========================================================================= */
void vrmft_cross_correlation_test(const double *residuals,
                                   const double *input, size_t N,
                                   int max_lag,
                                   double *xcf, double *ci_upper,
                                   int *n_outside) {
    if (!residuals || !input || !xcf || !ci_upper || !n_outside || N < 2)
        return;
    *n_outside = 0;
    double mu_e = vrmft_mean(residuals, N);
    double mu_u = vrmft_mean(input, N);
    double ve = 0.0, vu = 0.0;
    for (size_t i = 0; i < N; i++) {
        ve += (residuals[i] - mu_e) * (residuals[i] - mu_e);
        vu += (input[i] - mu_u) * (input[i] - mu_u);
    }
    double se = sqrt(ve / (double)N);
    double su = sqrt(vu / (double)N);
    if (se < 1e-30 || su < 1e-30) {
        for (int k = 0; k <= max_lag; k++) xcf[k] = 0.0;
        *ci_upper = 0.0; return;
    }
    for (int k = 0; k <= max_lag; k++) {
        double cov = 0.0;
        size_t ne = N - (size_t)k;
        for (size_t t = 0; t < ne; t++)
            cov += (residuals[t + (size_t)k] - mu_e) * (input[t] - mu_u);
        xcf[k] = cov / ((double)ne * se * su);
        *ci_upper = 1.96 / sqrt((double)ne);
        if (k > 0 && fabs(xcf[k]) > *ci_upper) (*n_outside)++;
    }
}

/* =========================================================================
 * L4: PID Frequency Response Computation
 *
 * C(jω) = Kp + Ki/(jω) + jω*Kd
 *       = Kp + j*(ω*Kd - Ki/ω)
 *
 * mag = sqrt(Kp² + (ω*Kd - Ki/ω)²)
 * phase = atan2(ω*Kd - Ki/ω, Kp) in degrees
 *
 * This is the fundamental frequency-domain description of a PID controller.
 * The integral term causes -90° phase at low frequencies; derivative term
 * causes +90° phase at high frequencies (phase lead).
 * ========================================================================= */
void vrmft_pid_freq_response(const VRMFTPIDParams *pid,
                              const double *omega, size_t n_freq,
                              double *mag, double *phase) {
    if (!pid || !omega || !mag || !phase || n_freq == 0) return;
    for (size_t i = 0; i < n_freq; i++) {
        double w = omega[i];
        if (w < 1e-12) w = 1e-12;
        double re = pid->Kp;
        double im = pid->Kd * w - pid->Ki / w;
        mag[i] = sqrt(re * re + im * im);
        phase[i] = atan2(im, re) * 180.0 / M_PI;
    }
}

/* =========================================================================
 * L4: Sensitivity and Complementary Sensitivity Functions
 *
 * For plant G(jω) = K*exp(-jωL)/(1 + jωτ):
 *
 *   mag_G = K / sqrt(1 + ω²τ²)
 *   phase_G = -ωL - atan(ωτ)
 *
 * Loop:      L(jω) = G(jω) * C(jω)
 * Sens:      S(jω) = 1 / (1 + L)
 * CompSens:  T(jω) = L / (1 + L)
 *
 * The identity S + T = 1 holds: good tracking (T≈1) implies
 * poor disturbance rejection at the same frequency.
 *
 * Key design rule: |S(jω)| < 1 for disturbance rejection at low ω;
 *                 |T(jω)| < 2 to avoid excessive overshoot.
 * ========================================================================= */
void vrmft_sensitivity_functions(const VRMFTPIDParams *pid,
                                  double K, double tau, double L,
                                  const double *omega, size_t n_freq,
                                  double *S_mag, double *T_mag) {
    if (!pid || !omega || !S_mag || !T_mag || n_freq == 0) return;
    for (size_t i = 0; i < n_freq; i++) {
        double w = omega[i];
        if (w < 1e-12) w = 1e-12;
        /* Plant G(jw) */
        double magG = K / sqrt(1.0 + w * w * tau * tau);
        double phaG = -w * L - atan2(w * tau, 1.0);
        /* Controller C(jw) */
        double reC = pid->Kp;
        double imC = pid->Kd * w - pid->Ki / w;
        double magC = sqrt(reC * reC + imC * imC);
        double phaC = atan2(imC, reC);
        /* Loop L = G*C */
        double magL = magG * magC;
        double phaL = phaG + phaC;
        double L_re = magL * cos(phaL);
        double L_im = magL * sin(phaL);
        /* S = 1/(1+L) */
        double den_re = 1.0 + L_re;
        double den_im = L_im;
        double den_mag = sqrt(den_re * den_re + den_im * den_im);
        S_mag[i] = (den_mag > 1e-30) ? 1.0 / den_mag : 1e12;
        /* T = L/(1+L) */
        T_mag[i] = (den_mag > 1e-30) ? magL / den_mag : 1.0;
    }
}

/* =========================================================================
 * L4: Crossover Frequency Detection via Bisection
 *
 * Gain crossover (w_gc): |L(jw)| = 1 (0 dB)
 * Phase crossover (w_pc): arg(L(jw)) = -π (-180°)
 *
 * Bandwidth is defined as the gain crossover frequency.
 *
 * Uses bisection because it's guaranteed to converge for monotonic
 * magnitude roll-off (typical for PID+FOPDT).
 * ========================================================================= */
/* Helper: compute |L(jw)| = |G(jw)*C(jw)| for PID+FOPDT */
static double calc_loop_mag(double w, double K, double tau,
                             double Kp, double Ki, double Kd) {
    double w_safe = (w > 1e-12) ? w : 1e-12;
    double magG = K / sqrt(1.0 + w*w*tau*tau);
    double reC = Kp, imC = Kd*w_safe - Ki/w_safe;
    return magG * sqrt(reC*reC + imC*imC);
}

/* Helper: check stability for a perturbed PID */
static int check_pid_stable(double Kpi, double Kii, double Kdi,
                             double K, double tau, double L) {
    int n_test = 100;
    for (int i = 1; i < n_test; i++) {
        double w = 0.01/tau * pow(1000.0/tau / (0.01/tau), (double)i/(double)n_test);
        if (w < 1e-12) continue;
        double magG = K / sqrt(1.0 + w*w*tau*tau);
        double phaG = -w*L - atan2(w*tau, 1.0);
        double reC = Kpi, imC = Kdi*w - Kii/w;
        double magC = sqrt(reC*reC + imC*imC);
        double phaC = atan2(imC, reC);
        if (magG*magC > 0.9 && magG*magC < 1.1) {
            double pm = M_PI + phaG + phaC;
            if (pm < 0.0) return 0; /* unstable */
        }
    }
    return 1; /* appears stable */
}

int vrmft_find_crossover_frequencies(const VRMFTPIDParams *pid,
                                      double K, double tau, double L,
                                      double *w_gc, double *w_pc,
                                      double *bandwidth) {
    if (!pid || !w_gc || !w_pc || !bandwidth) return -1;
    *w_gc = -1.0; *w_pc = -1.0; *bandwidth = 0.0;

    /* Bisection for gain crossover: find w where |L| = 1 */
    double wlo = 0.001 / tau, whi = 1000.0 / tau;
    double mg_lo = calc_loop_mag(wlo, K, tau, pid->Kp, pid->Ki, pid->Kd);
    double mg_hi = calc_loop_mag(whi, K, tau, pid->Kp, pid->Ki, pid->Kd);
    if (mg_lo >= 1.0 && mg_hi <= 1.0) {
        for (int iter = 0; iter < 50; iter++) {
            double wmid = (wlo + whi) * 0.5;
            double mg_mid = calc_loop_mag(wmid, K, tau, pid->Kp, pid->Ki, pid->Kd);
            if (mg_mid > 1.0) wlo = wmid; else whi = wmid;
        }
        *w_gc = (wlo + whi) * 0.5; *bandwidth = *w_gc;
    }

    /* Phase crossover: arg(L) = -π, search for it */
    double w_pc_found = -1.0;
    int n_search = 500;
    for (int i = 0; i < n_search; i++) {
        double w = 0.01/tau * pow(100.0/tau / (0.01/tau), (double)i/(double)n_search);
        if (w < 1e-12) continue;
        double phaG = -w*L - atan2(w*tau, 1.0);
        double reC = pid->Kp, imC = pid->Kd*w - pid->Ki/w;
        double phaC = atan2(imC, reC);
        double phaL = phaG + phaC;
        while (phaL > M_PI) phaL -= 2.0 * M_PI;
        while (phaL < -M_PI) phaL += 2.0 * M_PI;
        if (i > 0 && fabs(phaL + M_PI) < 0.02) {
            w_pc_found = w; break;
        }
    }
    *w_pc = w_pc_found;

    return 0;
}

/* =========================================================================
 * L8: Harris Index — Minimum Variance Control Performance Assessment
 *
 * The key insight (Harris, 1989): the first d impulse response coefficients
 * of the output disturbance transfer function are feedback-invariant.
 * Therefore, the minimum achievable output variance is σ²_MV = Σ₀^{d-1} ψ̂ᵢ²
 * where d = ceil(L/Ts) is the process dead time in samples.
 *
 * Implementation:
 *   1. Fit AR(p) model to output: y_t = a₁*y_{t-1} + ... + aₚ*y_{t-p} + ε_t
 *   2. Compute impulse response coefficients ψ̂ from AR model
 *   3. σ²_MV = Σ_{i=0}^{d-1} ψ̂ᵢ²
 *   4. σ²_y = Var(y)
 *   5. η = σ²_MV / σ²_y
 *
 * η → 1: near optimal; η → 0: large room for improvement.
 * ========================================================================= */
double vrmft_harris_index(const double *y, size_t N,
                           double L, double Ts, int ar_order) {
    if (!y || N < (size_t)(ar_order + 2) || L < 0.0 || Ts <= 0.0) return -1.0;
    int d = (int)ceil(L / Ts); if (d < 1) d = 1;
    if (ar_order < 2) ar_order = 2;
    if (ar_order > 20) ar_order = 20;

    size_t m = (size_t)ar_order;
    /* Build Yule-Walker equations for AR model:
     * R * a = -r, where R is the Toeplitz autocorrelation matrix */
    double *acf = (double *)malloc((m + 1) * sizeof(double));
    if (!acf) return -1.0;
    for (int k = 0; k <= ar_order; k++)
        acf[k] = vrmft_autocorr(y, N, k);

    /* Solve Yule-Walker using Levinson-Durbin recursion */
    double *a = (double *)calloc((size_t)ar_order, sizeof(double));
    double *phi = (double *)calloc((size_t)ar_order, sizeof(double));
    if (!a || !phi) { free(acf); free(a); free(phi); return -1.0; }
    double sigma2 = acf[0]; /* initial prediction error variance */
    a[0] = acf[1] / acf[0];
    sigma2 *= (1.0 - a[0] * a[0]);
    for (int n = 2; n <= ar_order; n++) {
        double num = acf[n];
        for (int j = 1; j < n; j++) num -= a[j-1] * acf[n - j];
        double ref = num / sigma2;
        for (int j = 0; j < n - 1; j++) phi[j] = a[j];
        a[n-1] = ref;
        for (int j = 0; j < n - 1; j++) a[j] = phi[j] - ref * phi[n - 2 - j];
        sigma2 *= (1.0 - ref * ref);
    }

    /* Compute impulse response ψ̂ from AR model:
     * ψ̂₀ = 1, ψ̂ₖ = Σ_{j=1}^{min(k,p)} aⱼ * ψ̂_{k-j} */
    double *psi = (double *)calloc((size_t)d, sizeof(double));
    if (!psi) { free(acf); free(a); free(phi); return -1.0; }
    psi[0] = 1.0;
    for (int k = 1; k < d; k++) {
        psi[k] = 0.0;
        int lim = (k < ar_order) ? k : ar_order;
        for (int j = 1; j <= lim; j++)
            psi[k] += a[j-1] * psi[k - j];
    }

    /* Minimum variance = sum of squared impulse response coefficients */
    double sigma_mv = 0.0;
    for (int i = 0; i < d; i++) sigma_mv += psi[i] * psi[i];
    sigma_mv *= sigma2; /* scale by innovation variance */

    double sigma_y = vrmft_variance(y, N);
    if (sigma_y < 1e-30) sigma_y = 1e-30;

    free(acf); free(a); free(phi); free(psi);
    return sigma_mv / sigma_y;
}

/* =========================================================================
 * L8: Controller Fragility Analysis (Keel & Bhattacharyya, 1997)
 *
 * A "fragile" controller loses stability under small parameter perturbations.
 * Fragility = ε* such that for |Δg/g| > ε*, the closed loop is unstable.
 *
 * We test each gain independently: perturb g → g*(1+δ), check stability.
 * Bisection search for the smallest |δ| that causes instability.
 *
 * Stability check: Gain margin < 0 dB or Phase margin < 0°.
 * ========================================================================= */
int vrmft_controller_fragility(const VRMFTPIDParams *pid,
                                double K, double tau, double L,
                                double min_delta, double max_delta,
                                int steps,
                                double *frag_Kp, double *frag_Ki,
                                double *frag_Kd) {
    if (!pid || !frag_Kp || !frag_Ki || !frag_Kd) return -1;
    if (min_delta <= 0.0 || max_delta <= min_delta || steps < 2) return -1;

    *frag_Kp = max_delta; *frag_Ki = max_delta; *frag_Kd = max_delta;

    /* Check Kp fragility */
    for (int s = 0; s < steps; s++) {
        double delta = min_delta * pow(max_delta / min_delta, (double)s/(double)(steps-1));
        if (!check_pid_stable(pid->Kp*(1.0+delta), pid->Ki, pid->Kd, K, tau, L)) {
            if (delta < *frag_Kp) { *frag_Kp = delta; } break;
        }
        if (!check_pid_stable(pid->Kp*(1.0-delta), pid->Ki, pid->Kd, K, tau, L)) {
            if (delta < *frag_Kp) { *frag_Kp = delta; } break;
        }
    }

    /* Check Ki fragility */
    for (int s = 0; s < steps; s++) {
        double delta = min_delta * pow(max_delta / min_delta, (double)s/(double)(steps-1));
        if (!check_pid_stable(pid->Kp, pid->Ki*(1.0+delta), pid->Kd, K, tau, L)) {
            if (delta < *frag_Ki) { *frag_Ki = delta; } break;
        }
        if (!check_pid_stable(pid->Kp, pid->Ki*(1.0-delta), pid->Kd, K, tau, L)) {
            if (delta < *frag_Ki) { *frag_Ki = delta; } break;
        }
    }

    /* Check Kd fragility */
    for (int s = 0; s < steps; s++) {
        double delta = min_delta * pow(max_delta / min_delta, (double)s/(double)(steps-1));
        if (!check_pid_stable(pid->Kp, pid->Ki, pid->Kd*(1.0+delta), K, tau, L)) {
            if (delta < *frag_Kd) { *frag_Kd = delta; } break;
        }
        if (!check_pid_stable(pid->Kp, pid->Ki, pid->Kd*(1.0-delta), K, tau, L)) {
            if (delta < *frag_Kd) { *frag_Kd = delta; } break;
        }
    }

    return 0;
}
