#include "imc_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== SIMC vs IMC-PID Comparison ===\n\n");
    imc_fopdt_model_t procs[] = {
        imc_fopdt_init(1.0, 10.0, 2.0, 0.0),
        imc_fopdt_init(1.0, 5.0, 5.0, 0.0),
        imc_fopdt_init(1.0, 2.0, 8.0, 0.0),
    };
    const char *labels[] = {"Lag-dominant", "Balanced", "Delay-dominant"};
    for (int pi = 0; pi < 3; pi++) {
        imc_fopdt_model_t *m = &procs[pi];
        printf("Process %d (%s): tau=%.1f theta=%.1f ratio=%.2f\n", pi+1, labels[pi], m->tau, m->theta, m->theta/m->tau);
        double L = m->theta;
        imc_pid_params_t ip = imc_pid_fopdt_tune(m, L);
        printf("  IMC-PID (Rivera):  Kc=%.4f Ti=%.3f Td=%.3f\n", ip.Kc, ip.Ti, ip.Td);
        imc_lambda_t lr = imc_lambda_select(m, IMC_LAMBDA_RULE_SKOGESTAD);
        imc_pid_params_t sp = imc_simc_pi_tune(m, lr.lambda);
        printf("  SIMC-PI (Skogestad): Kc=%.4f Ti=%.3f\n", sp.Kc, sp.Ti);
        imc_lambda_t lr2 = imc_lambda_select(m, IMC_LAMBDA_RULE_RIVERA);
        printf("  Rivera lambda=%.1f Ms_pred=%.2f\n\n", lr2.lambda, lr2.ms_predicted);
    }
    printf("IMC lambda: primary tuning parameter.\n");
    printf("Robust: lambda>=1.7*theta. Tight: lambda=theta.\n");
    return 0;
}
