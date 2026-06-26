/**
 * Example 2: VRFT for temperature control loop.
 *
 * Plant: G(s) = 2.0 * exp(-2.0*s) / (10.0*s + 1)
 * Slow thermal process with significant dead time.
 * Compares PI vs PID, includes cross-validation.
 */

#include "../include/vrmft.h"
#include "../include/vrmft_validation.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== VRFT Temperature Control Tuning ===\n\n");

    double K = 2.0, tau = 10.0, L = 2.0;
    size_t N = 1500;
    double Ts = 1.0;
    VRMFTDataset data;

    printf("Plant: K=%.1f, tau=%.1f s, L=%.1f s\n", K, tau, L);
    printf("Generating %zu samples at Ts=%.1f s...\n", N, Ts);

    int ret = vrmft_dataset_synthetic_fopdt(K, tau, L, N, Ts, 5.0, 0.05, &data);
    if (ret != 0) { printf("ERROR: dataset gen failed\n"); return 1; }

    /* PI tuning */
    printf("\n--- PI Controller ---\n");
    VRMFTConfig cfg_pi = vrmft_config_default();
    cfg_pi.tau_d = 6.0; cfg_pi.controller_type = 0;
    cfg_pi.Ts = Ts; cfg_pi.lambda = 0.1;

    VRMFTResult r_pi;
    ret = vrmft_tune(&data, &cfg_pi, &r_pi);
    if (ret == 0 && r_pi.converged) {
        printf("  PI: Kp=%.4f, Ki=%.4f (ISA: Kc=%.4f, Ti=%.1f)\n",
               r_pi.pid.Kp, r_pi.pid.Ki, r_pi.isa.Kc, r_pi.isa.Ti);
        printf("  Cost: %.6f, R^2: %.4f\n", r_pi.J_opt, r_pi.diag.r_squared);
    }

    /* PID tuning */
    printf("\n--- PID Controller ---\n");
    VRMFTConfig cfg_pid = vrmft_config_default();
    cfg_pid.tau_d = 5.0; cfg_pid.controller_type = 1;
    cfg_pid.Ts = Ts; cfg_pid.lambda = 0.1; cfg_pid.Kd_max = 50.0;

    VRMFTResult r_pid;
    ret = vrmft_tune(&data, &cfg_pid, &r_pid);
    if (ret == 0 && r_pid.converged) {
        printf("  PID: Kp=%.4f, Ki=%.4f, Kd=%.4f\n", r_pid.pid.Kp, r_pid.pid.Ki, r_pid.pid.Kd);
        printf("  ISA: Kc=%.4f, Ti=%.1f, Td=%.2f\n",
               r_pid.isa.Kc, r_pid.isa.Ti, r_pid.isa.Td);
        printf("  Cost: %.6f, R^2: %.4f\n", r_pid.J_opt, r_pid.diag.r_squared);

        double rt, st, os, sse;
        vrmft_evaluate_step_response(&r_pid.pid, K, tau, L, Ts, 200, &rt, &st, &os, &sse);
        printf("  Step: rise=%.1fs, settle=%.1fs, overshoot=%.1f%%\n", rt, st, os);

        double gm, pm;
        vrmft_compute_margins(&r_pid.pid, K, tau, L, &gm, &pm);
        printf("  Margins: GM=%.1fdB, PM=%.1fdeg\n", gm, pm);
    }

    /* Cross-validation */
    printf("\n--- 5-Fold Cross-Validation ---\n");
    VRMFTCVConfig cv_cfg = {5, 0, 123, 0};
    VRMFTCVResult cv;
    ret = vrmft_cross_validate(&data, &cfg_pid, &cv_cfg, &cv);
    if (ret == 0) {
        printf("  J_valid = %.6f +/- %.6f\n", cv.J_mean, cv.J_std);
        printf("  PID: Kp=%.4f+/-%.4f, Ki=%.4f+/-%.4f, Kd=%.4f+/-%.4f\n",
               cv.pid_mean.Kp, cv.pid_std.Kp, cv.pid_mean.Ki, cv.pid_std.Ki,
               cv.pid_mean.Kd, cv.pid_std.Kd);
        vrmft_cv_result_free(&cv);
    }

    vrmft_dataset_free(&data);
    printf("\n=== Complete ===\n");
    return 0;
}