#include "imc_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* IMC Design for FOPDT: G(s) = K*exp(-theta*s)/(tau*s+1)
 * Q(s) = (tau*s+1)/K * 1/(lambda*s+1)
 * Equivalent C(s) via Pade: PID with
 *   Kc = (tau+theta/2)/[K*(lambda+theta/2)], Ti=tau+theta/2, Td=tau*theta/(2*tau+theta) */
bool imc_design_fopdt(const imc_fopdt_model_t *m, double L, imc_controller_t *c) {
    if(!m||!c||L<1e-10||m->tau<1e-10) return false;
    memset(c,0,sizeof(imc_controller_t));
    c->lambda=L; c->filter_order=1; c->filter_type=IMC_FILTER_SIMPLE; c->factor_type=IMC_FACTOR_ALLPASS;
    c->P_plus.K=1.0; c->P_plus.theta=m->theta;
    c->P_minus.K=m->K; c->P_minus.num_poles=1;
    c->P_minus.poles=malloc(sizeof(double)); c->P_minus.poles[0]=1.0/m->tau; c->P_minus.relative_order=1;
    c->Q.K=m->tau/m->K; c->Q.num_zeros=1; c->Q.num_poles=1;
    c->Q.zeros=malloc(sizeof(double)); c->Q.zeros[0]=1.0/m->tau;
    c->Q.poles=malloc(sizeof(double)); c->Q.poles[0]=1.0/L; c->Q.relative_order=0;
    c->C_equivalent.K=1.0/m->K;
    c->C_equivalent.num_zeros=2; c->C_equivalent.zeros=malloc(2*sizeof(double));
    c->C_equivalent.zeros[0]=1.0/m->tau; c->C_equivalent.zeros[1]=2.0/m->theta;
    c->C_equivalent.num_poles=2; c->C_equivalent.poles=malloc(2*sizeof(double));
    c->C_equivalent.poles[0]=1.0/(L+m->theta); c->C_equivalent.poles[1]=2.0/m->theta;
    c->nominal_ISE=L/2.0+m->theta; c->nominal_IAE=L+m->theta;
    c->Ms=1.0+m->theta/(2.0*L); c->Mt=1.0;
    return true;
}

/* IMC Design for SOPDT (overdamped): G(s)=K*exp(-theta*s)/[(tau1*s+1)(tau2*s+1)]
 * Q(s)=(tau1*s+1)(tau2*s+1)/K * 1/(lambda*s+1)^2 */
bool imc_design_sopdt(const imc_sopdt_model_t *m, double L, imc_controller_t *c) {
    if(!m||!c||L<1e-10) return false;
    memset(c,0,sizeof(imc_controller_t));
    c->lambda=L; c->filter_order=2; c->filter_type=IMC_FILTER_SECOND_ORDER; c->factor_type=IMC_FACTOR_ALLPASS;
    c->P_plus.K=1.0; c->P_plus.theta=m->theta;
    double p1=1.0/m->tau1, p2=1.0/m->tau2;
    c->P_minus.K=m->K; c->P_minus.num_poles=2;
    c->P_minus.poles=malloc(2*sizeof(double)); c->P_minus.poles[0]=p1; c->P_minus.poles[1]=p2; c->P_minus.relative_order=2;
    c->Q.K=m->tau1*m->tau2/m->K; c->Q.num_zeros=2; c->Q.num_poles=2;
    c->Q.zeros=malloc(2*sizeof(double)); c->Q.zeros[0]=p1; c->Q.zeros[1]=p2;
    c->Q.poles=malloc(2*sizeof(double)); c->Q.poles[0]=1.0/L; c->Q.poles[1]=1.0/L; c->Q.relative_order=0;
    c->nominal_ISE=L+m->theta; c->nominal_IAE=2.0*L+m->theta;
    c->Ms=1.0+m->theta/L; c->Mt=1.0;
    return true;
}

/* IMC Design for Integrating Process: G(s)=K*exp(-theta*s)/s
 * Q(s)=s/K * 1/(lambda*s+1)^2; C_eq ~ PI: Kc=1/[K*(2*lambda+theta)], Ti=2*lambda */
bool imc_design_integrating(double K, double theta, double L, imc_controller_t *c) {
    if(!c||L<1e-10||fabs(K)<1e-15) return false;
    memset(c,0,sizeof(imc_controller_t));
    c->lambda=L; c->filter_order=2; c->filter_type=IMC_FILTER_SECOND_ORDER;
    c->P_plus.K=1.0; c->P_plus.theta=theta;
    c->P_minus.K=K; c->P_minus.relative_order=-1;
    c->Q.K=1.0/K; c->Q.num_zeros=1; c->Q.num_poles=2;
    c->Q.zeros=malloc(sizeof(double)); c->Q.zeros[0]=0.0;
    c->Q.poles=malloc(2*sizeof(double)); c->Q.poles[0]=1.0/L; c->Q.poles[1]=1.0/L; c->Q.relative_order=1;
    c->C_equivalent.K=1.0/(K*(2.0*L+theta));
    c->C_equivalent.num_zeros=1; c->C_equivalent.zeros=malloc(sizeof(double)); c->C_equivalent.zeros[0]=1.0/(2.0*L);
    c->C_equivalent.num_poles=1; c->C_equivalent.poles=malloc(sizeof(double)); c->C_equivalent.poles[0]=0.0;
    c->nominal_ISE=L+theta; c->nominal_IAE=2.0*L+theta; c->Ms=1.5+theta/L; c->Mt=1.2;
    return true;
}

/* IMC Design for Integrating+FO Lag: G(s)=K*exp(-theta*s)/[s*(tau*s+1)]
 * Q(s)=s*(tau*s+1)/K * 1/(lambda*s+1)^3 */
bool imc_design_integrating_fo(double K, double tau, double theta, double L, imc_controller_t *c) {
    if(!c||L<1e-10||tau<1e-10||fabs(K)<1e-15) return false;
    memset(c,0,sizeof(imc_controller_t));
    c->lambda=L; c->filter_order=3; c->filter_type=IMC_FILTER_NTH_ORDER;
    c->P_plus.K=1.0; c->P_plus.theta=theta;
    c->P_minus.K=K; c->P_minus.num_poles=1;
    c->P_minus.poles=malloc(sizeof(double)); c->P_minus.poles[0]=1.0/tau;
    c->Q.K=1.0/K; c->Q.num_zeros=2; c->Q.num_poles=3;
    c->Q.zeros=malloc(2*sizeof(double)); c->Q.zeros[0]=0.0; c->Q.zeros[1]=1.0/tau;
    c->Q.poles=malloc(3*sizeof(double)); c->Q.poles[0]=1.0/L; c->Q.poles[1]=1.0/L; c->Q.poles[2]=1.0/L; c->Q.relative_order=1;
    double Ti=2.0*tau+theta;
    c->C_equivalent.K=Ti/(K*pow(3.0*L+theta,2));
    c->C_equivalent.num_zeros=1; c->C_equivalent.zeros=malloc(sizeof(double)); c->C_equivalent.zeros[0]=1.0/Ti;
    c->C_equivalent.num_poles=1; c->C_equivalent.poles=malloc(sizeof(double)); c->C_equivalent.poles[0]=0.0;
    c->nominal_ISE=2.0*L+theta; c->nominal_IAE=3.0*L+theta; c->Ms=1.8+theta/L; c->Mt=1.3;
    return true;
}

/* IMC Design for Unstable FO: G(s)=K*exp(-theta*s)/(tau*s-1)
 * Special factorization with Blaschke product for RHP pole */
bool imc_design_unstable_fo(double K, double tau, double theta, double L, imc_controller_t *c) {
    if(!c||L<1e-10||tau<1e-10||fabs(K)<1e-15) return false;
    memset(c,0,sizeof(imc_controller_t));
    c->lambda=L; c->filter_order=2; c->filter_type=IMC_FILTER_SECOND_ORDER;
    c->P_plus.K=1.0; c->P_plus.theta=theta;
    c->P_plus.num_zeros=1; c->P_plus.num_poles=1;
    c->P_plus.zeros=malloc(sizeof(double)); c->P_plus.zeros[0]=1.0/tau;
    c->P_plus.poles=malloc(sizeof(double)); c->P_plus.poles[0]=-1.0/tau;
    c->P_minus.K=K; c->P_minus.num_poles=1;
    c->P_minus.poles=malloc(sizeof(double)); c->P_minus.poles[0]=1.0/tau;
    c->Q.K=tau/K; c->Q.num_zeros=2; c->Q.num_poles=2;
    c->Q.zeros=malloc(2*sizeof(double)); c->Q.zeros[0]=1.0/tau; c->Q.zeros[1]=(2.0*L+tau)/(2.0*L*tau);
    c->Q.poles=malloc(2*sizeof(double)); c->Q.poles[0]=1.0/L; c->Q.poles[1]=1.0/L; c->Q.relative_order=0;
    c->nominal_ISE=2.0*L+theta; c->nominal_IAE=3.0*L+theta; c->Ms=1.6+theta/L; c->Mt=1.4;
    return true;
}

/* General IMC Design for arbitrary stable TF */
bool imc_design_general(const imc_tf_model_t *m, double L, imc_controller_t *c) {
    if(!m||!c||L<1e-10) return false;
    memset(c,0,sizeof(imc_controller_t));
    c->lambda=L;
    int r=imc_tf_relative_order(m); if(r<0) r=0;
    c->filter_order=r+1; c->filter_type=IMC_FILTER_NTH_ORDER;
    imc_tf_model_t Pp,Pm;
    if(!imc_factorize(m,&Pp,&Pm,IMC_FACTOR_ALLPASS)) return false;
    c->P_plus=Pp; c->P_minus=Pm; c->factor_type=IMC_FACTOR_ALLPASS;
    int n=c->filter_order;
    c->Q.K=1.0/Pm.K; c->Q.theta=0.0;
    c->Q.num_zeros=Pm.num_poles; c->Q.num_poles=n;
    if(Pm.num_poles>0){c->Q.zeros=malloc(Pm.num_poles*sizeof(double));memcpy(c->Q.zeros,Pm.poles,Pm.num_poles*sizeof(double));}
    c->Q.poles=malloc(n*sizeof(double)); for(int i=0;i<n;i++) c->Q.poles[i]=1.0/L;
    c->Q.relative_order=n-Pm.num_poles;
    c->C_equivalent.K=1.0; c->nominal_ISE=L*n; c->nominal_IAE=L*n; c->Ms=1.5; c->Mt=1.0;
    return true;
}

/* ================================================================
 * Closed-Loop Computation
 * ================================================================*/
bool imc_compute_closed_loop(const imc_tf_model_t *plant,
                              const imc_controller_t *c, imc_closed_loop_t *cl)
{
    if(!plant||!c||!cl) return false;
    memset(cl,0,sizeof(imc_closed_loop_t));
    cl->controller=*c;
    cl->process_model=imc_tf_copy(plant);
    cl->actual_plant=imc_tf_copy(plant);
    int n=c->filter_order;
    cl->complementary.K=1.0; cl->complementary.theta=c->P_plus.theta;
    cl->complementary.num_poles=n;
    cl->complementary.poles=malloc(n*sizeof(double));
    for(int i=0;i<n;i++) cl->complementary.poles[i]=1.0/c->lambda;
    cl->complementary.relative_order=n;
    cl->sensitivity.K=1.0; cl->sensitivity.num_zeros=n; cl->sensitivity.num_poles=n;
    cl->sensitivity.zeros=malloc(n*sizeof(double));
    cl->sensitivity.poles=malloc(n*sizeof(double));
    for(int i=0;i<n;i++){cl->sensitivity.zeros[i]=1.0/c->lambda;cl->sensitivity.poles[i]=1.0/c->lambda;}
    cl->is_nominal_stable=true;
    imc_compute_margins(cl);
    return true;
}

void imc_compute_margins(const imc_closed_loop_t *cl)
{
    imc_closed_loop_t *cm=(imc_closed_loop_t*)cl;
    if(!cl) return;
    double L=cl->controller.lambda,theta=cl->controller.P_plus.theta;
    int n=cl->controller.filter_order;
    if(theta<1e-10){cm->gain_margin=100.0;cm->phase_margin=90.0;cm->delay_margin=1e6;return;}
    double w_pi=M_PI/theta;
    double T_mag=1.0/pow(sqrt(1.0+w_pi*w_pi*L*L),n);
    double GM_lin=(T_mag<1e-15)?1e15:1.0/T_mag;
    cm->gain_margin=20.0*log10(GM_lin);
    double w_c=(1.0/L)*sqrt(pow(2.0,2.0/n)-1.0);
    double phase_T=-w_c*theta-n*atan(w_c*L);
    double PM_rad=M_PI+phase_T;
    cm->phase_margin=PM_rad*180.0/M_PI;
    cm->delay_margin=(PM_rad>0)?PM_rad/w_c:0.0;
}

imc_performance_t imc_simulate_performance(const imc_closed_loop_t *cl,
                                            double t_final, double dt)
{
    imc_performance_t p; memset(&p,0,sizeof(p));
    if(!cl||t_final<=0||dt<=0) return p;
    double L=cl->controller.lambda,theta=cl->controller.P_plus.theta;
    int n=cl->controller.filter_order,N=(int)(t_final/dt)+1;
    double y_max=-1e15,y_final=0,u_prev=0,y_10=-1,y_90=-1;
    for(int k=0;k<N;k++){
        double t=k*dt,t_eff=t-theta,y;
        if(t_eff<=0){y=0.0;}
        else{double x=t_eff/L,sum=0,term=1;
            for(int j=0;j<n;j++){sum+=term;if(j<n-1)term*=x/(j+1);}
            y=1.0-exp(-x)*sum;}
        double e=1.0-y;
        p.IAE+=fabs(e)*dt; p.ISE+=e*e*dt;
        p.ITAE+=t*fabs(e)*dt; p.ITSE+=t*e*e*dt;
        if(k>0){p.TV+=fabs(y-u_prev);u_prev=y;}
        if(y>y_max) y_max=y;
        if(y_10<0&&y>=0.1) y_10=t;
        if(y_90<0&&y>=0.9) y_90=t;
        y_final=y;
    }
    p.overshoot_pct=(y_max>1.0)?(y_max-1.0)*100.0:0.0;
    p.rise_time=(y_90>0&&y_10>0)?(y_90-y_10):0.0;
    p.steady_state_error=1.0-y_final;
    for(int k=N-1;k>=0;k--){
        double t=k*dt,t_eff=t-theta,yk;
        if(t_eff<=0){yk=0.0;}
        else{double x=t_eff/L,sum=0,term=1;
            for(int j=0;j<n;j++){sum+=term;if(j<n-1)term*=x/(j+1);}
            yk=1.0-exp(-x)*sum;}
        if(fabs(yk-1.0)>0.02){p.settling_time=t+dt;break;}
    }
    p.Ms_peak=1.0+theta/(2.0*L); p.Mt_peak=1.0;
    p.bandwidth=(1.0/L)*sqrt(pow(2.0,2.0/n)-1.0); p.cross_freq=p.bandwidth;
    return p;
}

imc_robustness_t imc_analyze_robustness(const imc_closed_loop_t *cl,
                                         const imc_uncertainty_t *unc)
{
    imc_robustness_t rob; memset(&rob,0,sizeof(rob));
    if(!cl||!unc) return rob;
    double L=cl->controller.lambda,theta=cl->controller.P_plus.theta;
    int n=cl->controller.filter_order;
    double peak=0.0;
    for(int i=0;i<500;i++){
        double w=pow(10.0,-3.0+6.0*i/499.0);
        double T_mag=1.0/pow(1.0+w*w*L*L,n/2.0);
        double Wm_mag=unc->low_freq_gain*sqrt(w*w+unc->crossover_freq*unc->crossover_freq)/
                       sqrt(w*w/(unc->high_freq_gain*unc->high_freq_gain)+unc->crossover_freq*unc->crossover_freq);
        double prod=Wm_mag*T_mag; if(prod>peak) peak=prod;
    }
    rob.robust_stable=(peak<1.0); rob.robust_stability_margin=(peak>1e-15)?1.0/peak:1e15;
    double rp_peak=0.0;
    for(int i=0;i<500;i++){
        double w=pow(10.0,-3.0+6.0*i/499.0);
        double T_mag=1.0/pow(1.0+w*w*L*L,n/2.0);
        double S_mag=sqrt(1.0+T_mag*T_mag-2.0*T_mag*cos(w*theta));
        double Wp_mag=1.0/sqrt(1.0+w*w*L*L);
        double rp=Wp_mag*S_mag+peak; if(rp>rp_peak) rp_peak=rp;
    }
    rob.robust_performing=(rp_peak<1.0); rob.robust_performance_margin=(rp_peak>1e-15)?1.0/rp_peak:1e15;
    rob.worst_case_ISE=cl->controller.nominal_ISE*(1.0+peak);
    rob.worst_case_IAE=cl->controller.nominal_IAE*(1.0+peak);
    return rob;
}
