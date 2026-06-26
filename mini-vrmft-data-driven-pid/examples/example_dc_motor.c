/**
 * Example 3: VRFT for DC motor speed control.
 *
 * DC motor transfer function (first-order + integrator):
 *   G(s) = K / (s * (tau*s + 1))
 *
 * Typical parameters: K=100 rad/s/V, tau=0.05 s.
 *
 * Demonstrates:
 *   - VRFT on an integrating process
 *   - PI-D structure (derivative on measurement)
 *   - Recursive VRFT for online adaptation
 *   - Monte Carlo uncertainty quantification
 */

#include "../include/vrmft.h"
#include "../include/vrmft_validation.h"
#include "../include/vrmft_recursive.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== VRFT DC Motor Speed Control ===\n\n");

    /* DC motor: approximate as FOPDT for VRFT purposes.
     * G(s) = 100 / (s*(0.05*s+1)) ~ FOPDT with small tau, large K */
    double K = 100.0, tau = 0.05, L = 0.002;
    size_t N = 600;
    double Ts = 0.005;

    VRMFTDataset data;
    printf("Plant: DC motor (K=%.0f, tau=%.3f, L=%.4f)\n", K, tau, L);
    printf("Generating %zu samples at Ts=%.3f s...\n", N, Ts);

    int ret = vrmft_dataset_synthetic_fopdt(K, tau, L, N, Ts, 1.0, 0.01, &data);
    if (ret != 0) { printf("ERROR: dataset gen failed\n"); return 1; }

    /* VRFT with PI-D structure */
    printf("\n--- PI-D Tuning ---\n");
    VRMFTConfig cfg = vrmft_config_default();
    cfg.tau_d = 0.02;
    cfg.controller_type = 3;   /* PI-D */
    cfg.Ts = Ts;
    cfg.lambda = 0.001;
    cfg.Kp_max = 10.0;
    cfg.Ki_max = 50.0;
    cfg.Kd_max = 1.0;

    VRMFTResult result;
    ret = vrmft_tune(&data, &cfg, &result);
    if (ret == 0 && result.converged) {
        printf("  PID: Kp=%.6f, Ki=%.6f, Kd=%.6f\n",
               result.pid.Kp, result.pid.Ki, result.pid.Kd);
        printf("  ISA: Kc=%.6f, Ti=%.6f, Td=%.6f\n",
               result.isa.Kc, result.isa.Ti, result.isa.Td);
        printf("  Cost: %.6f, R^2: %.4f\n",
               result.J_opt, result.diag.r_squared);

        /* Step response evaluation */
        double rt, st, os, sse;
        vrmft_evaluate_step_response(&result.pid, K, tau, L, Ts, 300,
                                     &rt, &st, &os, &sse);
        printf("  Step: rise=%.4fs, settle=%.4fs, overshoot=%.1f%%\n",
               rt, st, os);
    }

    /* Monte Carlo uncertainty quantification */
    printf("\n--- Monte Carlo (50 trials) ---\n");
    VRMFTMonteCarloConfig mc = {50, 0.01, K, tau, L, N, Ts, 1.0};
    VRMFTMonteCarloResult mc_result;
    ret = vrmft_monte_carlo(&mc, &cfg, &mc_result);
    if (ret == 0) {
        printf("  Kp: %.6f +/- %.6f\n", mc_result.Kp_mean, mc_result.Kp_std);
        printf("  Ki: %.6f +/- %.6f\n", mc_result.Ki_mean, mc_result.Ki_std);
        printf("  Kd: %.6f +/- %.6f\n", mc_result.Kd_mean, mc_result.Kd_std);
        printf("  J:  %.6f +/- %.6f\n", mc_result.J_mean, mc_result.J_std);
        vrmft_mc_result_free(&mc_result);
    }

    /* Recursive VRFT */
    printf("\n--- Recursive VRFT (online adaptation) ---\n");
    VRMFTRecursiveConfig rcfg;
    rcfg.batch_config = cfg;
    rcfg.lambda = 0.98;
    rcfg.delta = 100.0;
    rcfg.warmup = 50;
    rcfg.change_threshold = 3.0;

    VRMFTPIDParams final_pid;
    ret = vrmft_recursive_batch(&data, &rcfg, NULL, &final_pid);
    if (ret == 0) {
        printf("  Final PID: Kp=%.6f, Ki=%.6f, Kd=%.6f\n",
               final_pid.Kp, final_pid.Ki, final_pid.Kd);
    }

    /* Stability margins */
    double gm, pm;
    vrmft_compute_margins(&result.pid, K, tau, L, &gm, &pm);
    printf("\n--- Stability ---\n");
    printf("  GM=%.1fdB, PM=%.1fdeg\n", gm, pm);

    vrmft_dataset_free(&data);
    printf("\n=== Complete ===\n");
    return 0;
}