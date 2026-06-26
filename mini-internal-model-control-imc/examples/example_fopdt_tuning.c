#include "imc_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== IMC PID Tuning for FOPDT Process ===\n\n");
    imc_fopdt_model_t p = imc_fopdt_init(2.0, 10.0, 3.0, 0.0);
    printf("Process: G(s)=%.1f exp(-%.1fs)/(%.1fs+1)\n\n", p.K, p.theta, p.tau);
    double Lvals[] = {1.0, 2.0, 3.0, 5.0, 10.0};
    printf("%-10s %-10s %-10s %-10s %-10s %-10s\n", "lambda", "Kc", "Ti", "Td", "Ms", "GM_dB");
    printf("--------------------------------------------------------------\n");
    for (int i = 0; i < 5; i++) {
        double L = Lvals[i];
        imc_pid_params_t pid = imc_pid_fopdt_tune(&p, L);
        double Ms = 1.0 + p.theta / (2.0 * L);
        double GM = imc_gain_margin_fopdt(L, p.theta);
        printf("%-10.2f %-10.4f %-10.3f %-10.3f %-10.3f %-10.1f\n", L, pid.Kc, pid.Ti, pid.Td, Ms, GM);
    }
    printf("\nIMC-PID: Kc=(tau+theta/2)/[K*(lambda+theta/2)]\n");
    printf("Ti=tau+theta/2, Td=tau*theta/(2*tau+theta)\n");
    return 0;
}
