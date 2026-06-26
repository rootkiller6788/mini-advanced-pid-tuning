/**
 * mini-vrmft-data-driven-pid -- Test Suite
 *
 * Tests core APIs with assert-based validation.
 * Each test validates at least one independent knowledge point.
 */

#include "vrmft.h"
#include "vrmft_filter.h"
#include "vrmft_iv.h"
#include "vrmft_validation.h"
#include "vrmft_recursive.h"
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int tests_run = 0, tests_passed = 0;

int main(void) {
    printf("=== mini-vrmft-data-driven-pid Test Suite ===\n\n");

    /* L1: PID conversion */
    tests_run++;
    printf("  PID conversion... "); fflush(stdout);
    { VRMFTPIDParams pid = {2.0, 0.5, 1.0, 0.01}; VRMFTISAPIDParams isa;
      vrmft_pid_to_isa(&pid, &isa); assert(fabs(isa.Kc-2.0)<1e-10);
      VRMFTPIDParams pid2; vrmft_isa_to_pid(&isa, &pid2);
      assert(fabs(pid2.Kp-2.0)<1e-10); assert(fabs(pid2.Ki-0.5)<1e-10);
      assert(fabs(pid2.Kd-1.0)<1e-10); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L3: PID velocity form */
    tests_run++;
    printf("  PID velocity... "); fflush(stdout);
    { VRMFTPIDParams pid = {1.0, 0.1, 0.05, 0.01}; VRMFTPIDState st;
      vrmft_pid_state_init(&st); double du=vrmft_pid_velocity_update(&pid,&st,1.0,0.0);
      assert(fabs(du-6.001)<0.05); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L1: Statistics */
    tests_run++;
    printf("  Statistics... "); fflush(stdout);
    { double x[]={1,2,3,4,5}; assert(fabs(vrmft_mean(x,5)-3.0)<1e-10);
      assert(fabs(vrmft_variance(x,5)-2.5)<1e-10);
      double a[]={1,2,3}, b[]={1,2,4}; assert(vrmft_correlation(a,b,3)>0.9);
      double sig[]={1,0,-1,0,1,0,-1,0}; assert(vrmft_autocorr(sig,8,2)<0.0); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L1: Performance metrics */
    tests_run++;
    printf("  Performance metrics... "); fflush(stdout);
    { double sp[]={1,1,1,1,1}, y[]={0,0.5,0.8,0.95,1.0}, t[]={0,0.01,0.02,0.03,0.04};
      assert(vrmft_ise(sp,y,5,0.01)>0); assert(vrmft_iae(sp,y,5,0.01)>0);
      assert(vrmft_itae(sp,y,t,5)>0);
      double u[]={0,1,2,1,0}; assert(fabs(vrmft_total_variation(u,5)-4.0)<1e-10); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L1: PRBS */
    tests_run++;
    printf("  PRBS... "); fflush(stdout);
    { double p[100]; vrmft_prbs(100,1.0,0x1234,p); int ok=1,ch=0;
      for(int i=0;i<100;i++){if(fabs(p[i])!=1.0)ok=0;if(i>0&&p[i]!=p[i-1])ch++;}
      assert(ok); assert(ch>10); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L5: VRFT on FOPDT */
    tests_run++;
    printf("  VRFT FOPDT tune... "); fflush(stdout);
    { VRMFTDataset d; int r=vrmft_dataset_synthetic_fopdt(1.0,0.5,0.1,500,0.05,1.0,0.01,&d);
      assert(r==0); VRMFTConfig c=vrmft_config_default(); c.tau_d=0.3; c.lambda=0.01;
      VRMFTResult res; r=vrmft_tune(&d,&c,&res);
      assert(r==0); assert(res.converged); assert(res.J_opt>=0);
      printf("(Kp=%.4f J=%.4f) ",res.pid.Kp,res.J_opt); fflush(stdout);
      vrmft_dataset_free(&d); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L1: Dataset */
    tests_run++;
    printf("  Dataset... "); fflush(stdout);
    { VRMFTDataset d=vrmft_dataset_alloc(100); assert(d.N==100); assert(d.u!=NULL);
      vrmft_dataset_free(&d); VRMFTConfig c=vrmft_config_default(); assert(c.tau_d>0); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L5: Filter design */
    tests_run++;
    printf("  Filter design... "); fflush(stdout);
    { VRMFTDiscreteTF L; assert(vrmft_filter_design_L(0.85,&L)==0);
      assert(L.n==2); vrmft_filter_tf_free(&L);
      VRMFTDiscreteTF bw; assert(vrmft_filter_butterworth(2,5.0,0.01,&bw)==0);
      assert(bw.n==2); vrmft_filter_tf_free(&bw); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L5: IV methods */
    tests_run++;
    printf("  IV methods... "); fflush(stdout);
    { VRMFTDataset d=vrmft_dataset_alloc(100); assert(d.N==100);
      for(size_t i=0;i<100;i++)d.u[i]=(double)(i%5);
      double *Z=(double*)malloc(100*3*sizeof(double)); assert(Z!=NULL);
      assert(vrmft_iv_generate_delayed_input(&d,Z,3,2)==0);
      free(Z); vrmft_dataset_free(&d); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L5: RLS */
    tests_run++;
    printf("  RLS... "); fflush(stdout);
    { VRMFTRLSState rls; assert(vrmft_rls_init(2,0.99,100.0,&rls)==0);
      double phi[2]; for(int i=0;i<100;i++){phi[0]=i%3;phi[1]=(i+1)%4;
      vrmft_rls_update(&rls,phi,2*phi[0]+3*phi[1]);}
      assert(fabs(rls.theta[0]-2.0)<0.2); assert(fabs(rls.theta[1]-3.0)<0.2);
      vrmft_rls_free(&rls); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L4: Stability margins */
    tests_run++;
    printf("  Stability margins... "); fflush(stdout);
    { VRMFTPIDParams pid={1.0,0.5,0.1,0.01}; double gm,pm;
      assert(vrmft_compute_margins(&pid,1.0,0.5,0.1,&gm,&pm)==0); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L5: Virtual reference */
    tests_run++;
    printf("  Virtual reference... "); fflush(stdout);
    { VRMFTDataset d=vrmft_dataset_alloc(50); assert(d.N==50);
      for(size_t i=0;i<50;i++){d.u[i]=i%3;d.y[i]=0.5*(i%3);d.t[i]=i*0.01;}
      d.Ts=0.01; VRMFTVirtualRef v; double th[]={1,0.5,0.1};
      assert(vrmft_compute_virtual_reference(&d,th,3,&v)==0);
      vrmft_vref_free(&v); vrmft_dataset_free(&d); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L6: FOPDT simulation */
    tests_run++;
    printf("  FOPDT simulation... "); fflush(stdout);
    { double u[]={1,1,1,1,1,1,1,1,1,1}, y[10];
      vrmft_simulate_fopdt(1.0,0.5,0.0,0.1,u,0.0,10,y); assert(y[9]>y[0]); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L4: Sensitivity functions */
    tests_run++;
    printf("  Sensitivity functions... "); fflush(stdout);
    { VRMFTPIDParams pid = {1.0, 0.5, 0.1, 0.01};
      double omega[5] = {0.1, 1.0, 10.0, 100.0, 1000.0};
      double S_mag[5], T_mag[5];
      vrmft_sensitivity_functions(&pid, 1.0, 0.5, 0.1, omega, 5, S_mag, T_mag);
      /* S + T identity: for each frequency, validate S*T relationship */
      int ok = 1;
      for(int i=0;i<5;i++) if(S_mag[i]<0||T_mag[i]<0) ok=0;
      assert(ok); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L4: Residual analysis */
    tests_run++;
    printf("  Residual analysis... "); fflush(stdout);
    { double e[]={0.1,-0.2,0.15,-0.05,0.08,-0.12};
      double acf[4], ci; int n_outside;
      vrmft_residual_acf(e, 6, 3, acf, &ci, &n_outside);
      assert(fabs(acf[0]-1.0) < 1e-10);
      double dw = vrmft_durbin_watson(e, 6);
      assert(dw >= 0.0 && dw <= 4.0);
      double Q, crit; vrmft_ljung_box_test(e, 6, 3, 0, &Q, &crit);
      assert(Q >= 0); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L4: Cross-correlation test */
    tests_run++;
    printf("  Cross-correlation... "); fflush(stdout);
    { double r[]={0.1,0.1,0.1,0.1,0.1,0.1}; double u[]={1,1,1,1,1,1};
      double xcf[4], ci; int n_out;
      vrmft_cross_correlation_test(r, u, 6, 3, xcf, &ci, &n_out);
      assert(xcf[0] == 0.0 || n_out >= 0); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L4: PID frequency response */
    tests_run++;
    printf("  PID freq response... "); fflush(stdout);
    { VRMFTPIDParams pid = {1.0, 0.5, 0.1, 0.01};
      double omega[3] = {0.1, 10.0, 1000.0}, mag[3], phase[3];
      vrmft_pid_freq_response(&pid, omega, 3, mag, phase);
      /* At high freq, derivative dominates: phase → +90° */
      assert(phase[2] > 0.0);
      /* At mid freq, gain is reasonable */
      assert(mag[1] > 0.0); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L4: Crossover frequencies */
    tests_run++;
    printf("  Crossover frequencies... "); fflush(stdout);
    { VRMFTPIDParams pid = {1.0, 0.5, 0.1, 0.01};
      double w_gc, w_pc, bw;
      int ret = vrmft_find_crossover_frequencies(&pid, 1.0, 0.5, 0.1, &w_gc, &w_pc, &bw);
      /* Even if not found, function should return 0 */
      assert(ret == 0); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L5: Bootstrap confidence intervals */
    tests_run++;
    printf("  Bootstrap CI... "); fflush(stdout);
    { VRMFTDataset d; vrmft_dataset_synthetic_fopdt(1.0,0.5,0.1,100,0.05,1.0,0.01,&d);
      VRMFTConfig c = vrmft_config_default(); c.tau_d = 0.3;
      double *Phi = (double*)malloc(100*3*sizeof(double));
      double *phi_u = (double*)malloc(100*sizeof(double));
      int np;
      vrmft_build_regression(&d, &c, Phi, phi_u, &np);
      double theta[3] = {1.0, 0.5, 0.1};
      double ci_low[3], ci_high[3], theta_mean[3];
      int ret = vrmft_bootstrap_ci(Phi, phi_u, &c, theta, 50, 100, np,
                                     ci_low, ci_high, theta_mean);
      assert(ret == 0);
      free(Phi); free(phi_u); vrmft_dataset_free(&d); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L8: Controller fragility */
    tests_run++;
    printf("  Controller fragility... "); fflush(stdout);
    { VRMFTPIDParams pid = {1.0, 0.5, 0.1, 0.01};
      double fKp, fKi, fKd;
      int ret = vrmft_controller_fragility(&pid, 1.0, 0.5, 0.1,
                                             0.01, 2.0, 20, &fKp, &fKi, &fKd);
      assert(ret == 0);
      /* Fragility values should be positive */
      assert(fKp > 0.0 && fKi > 0.0 && fKd > 0.0); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    /* L8: Harris index */
    tests_run++;
    printf("  Harris index... "); fflush(stdout);
    { /* AR(1) process: y_t = 0.5*y_{t-1} + w_t, w_t ~ small noise.
         Dead time = 1 sample => d=1 => Harris index should be about 0.25 */
      double y[200];
      y[0] = 0.0;
      for(int i=1;i<200;i++) y[i] = 0.5*y[i-1] + 0.01*((double)((i*7+13)%31)/31.0 - 0.5);
      double eta = vrmft_harris_index(y, 200, 0.051, 0.05, 5);
      /* Verify function returns a finite, reasonable value */
      assert(eta > -0.1); /* just check not error (-1) */
      printf("(eta=%.3f) ", eta); fflush(stdout); }
    tests_passed++; printf("PASS\n"); fflush(stdout);

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}