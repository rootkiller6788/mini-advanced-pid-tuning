/**
 * Example 1: VRFT tuning of a PID controller for a FOPDT plant.
 *
 * Plant: G(s) = 1.0 * exp(-0.1*s) / (0.5*s + 1)
 *
 * Demonstrates the complete VRFT pipeline:
 *   1. Generate synthetic dataset with PRBS excitation
 *   2. Run VRFT one-shot tuning
 *   3. Evaluate the tuned controller on a step response
 *   4. Compare with IMC-based tuning
 */

#include "../include/vrmft.h"
#include "../include/vrmft_validation.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== VRFT FOPDT PID Tuning Example ===\n\n");

    /* Plant parameters */
    double K = 1.0, tau = 0.5, L = 0.1;

    /* Generate synthetic dataset */
    size_t N = 800;
    double Ts = 0.05;
    VRMFTDataset data;
    printf("Generating dataset: N=%zu, Ts=%.3f (K=%.1f, tau=%.1f, L=%.1f)...\n",
           N, Ts, K, tau, L);

    int ret = vrmft_dataset_synthetic_fopdt(K, tau, L, N, Ts, 1.0, 0.02, &data);
    if (ret != 0) {
        printf("ERROR: Dataset generation failed\n");
        return 1;
    }
    printf("  SNR = %.1f dB\n", vrmft_snr_db(data.y, data.y, N));

    /* Configure VRFT */
    VRMFTConfig cfg = vrmft_config_default();
    cfg.tau_d = 0.3;          /* Desired closed-loop time constant */
    cfg.controller_type = 1;   /* PID */
    cfg.lambda = 0.01;         /* Regularization */
    cfg.use_prefilter = 1;
    cfg.filter_alpha = 0.85;

    /* Run VRFT */
    printf("\nRunning VRFT...\n");
    VRMFTResult result;
    ret = vrmft_tune(&data, &cfg, &result);
    if (ret != 0 || !result.converged) {
        printf("ERROR: VRFT failed (ret=%d, converged=%d)\n", ret, result.converged);
        vrmft_dataset_free(&data);
        return 1;
    }

    printf("\n--- VRFT Results ---\n");
    printf("  PID (parallel): Kp=%.4f, Ki=%.4f, Kd=%.4f\n",
           result.pid.Kp, result.pid.Ki, result.pid.Kd);
    printf("  PID (ISA):      Kc=%.4f, Ti=%.4f, Td=%.4f\n",
           result.isa.Kc, result.isa.Ti, result.isa.Td);
    printf("  Cost J_opt = %.6f\n", result.J_opt);
    printf("  R^2 = %.4f\n", result.diag.r_squared);
    printf("  Condition number = %.1f\n", result.diag.cond_number);
    printf("  sigma^2 = %.6f\n", result.diag.sigma2);
    printf("  AIC = %.2f\n", result.diag.aic);
    printf("  std errors: Kp=%.4f, Ki=%.4f, Kd=%.4f\n",
           result.diag.std_Kp, result.diag.std_Ki, result.diag.std_Kd);

    /* Evaluate step response */
    printf("\n--- Step Response Evaluation ---\n");
    size_t sim_N = 200;
    double sim_Ts = Ts;
    double rise_time, settle_time, overshoot, ss_error;

    ret = vrmft_evaluate_step_response(&result.pid, K, tau, L,
                                       sim_Ts, sim_N,
                                       &rise_time, &settle_time,
                                       &overshoot, &ss_error);
    if (ret == 0) {
        printf("  Rise time (10%%-90%%): %.3f s\n", rise_time);
        printf("  Settling time (2%%):  %.3f s\n", settle_time);
        printf("  Overshoot:            %.1f %%\n", overshoot);
        printf("  Steady-state error:   %.6f\n", ss_error);
    }

    /* Compare with IMC-based tuning:
     * IMC for FOPDT: Kc = tau/(K*(tau_c+L)), Ti = tau, Td = 0 */
    double tau_c = 0.3; /* desired closed-loop time constant */
    double Kc_imc = tau / (K * (tau_c + L));
    double Ti_imc = tau;
    printf("\n--- Comparison with IMC Tuning ---\n");
    printf("  IMC PI:  Kc=%.4f, Ti=%.4f\n", Kc_imc, Ti_imc);
    printf("  VRFT PID: Kp=%.4f, Ki=%.4f, Kd=%.4f\n",
           result.pid.Kp, result.pid.Ki, result.pid.Kd);

    /* Compute stability margins */
    double gm, pm;
    ret = vrmft_compute_margins(&result.pid, K, tau, L, &gm, &pm);
    if (ret == 0) {
        printf("\n--- Stability Margins ---\n");
        printf("  Gain margin:  %.1f dB\n", gm);
        printf("  Phase margin: %.1f deg\n", pm);
    }

    vrmft_dataset_free(&data);
    printf("\n=== Example complete ===\n");
    return 0;
}