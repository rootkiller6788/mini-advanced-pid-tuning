#include "imc_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== IMC Closed-Loop Simulation ===\n\n");
    imc_fopdt_model_t m = imc_fopdt_init(1.5, 8.0, 2.0, 0.0);
    double Lvals[] = {1.0, 2.0, 4.0};
    for (int li = 0; li < 3; li++) {
        double L = Lvals[li];
        imc_controller_t c; imc_design_fopdt(&m, L, &c);
        imc_tf_model_t plant;
        plant.K=m.K; plant.theta=m.theta; plant.num_zeros=0; plant.num_poles=1; plant.relative_order=1;
        plant.poles=malloc(sizeof(double)); plant.poles[0]=1.0/m.tau;
        imc_closed_loop_t cl; imc_compute_closed_loop(&plant,&c,&cl);
        imc_performance_t p = imc_simulate_performance(&cl, 50.0, 0.05);
        printf("lambda=%.1f: IAE=%.3f ISE=%.3f rise=%.2fs settle=%.2fs\n", L, p.IAE, p.ISE, p.rise_time, p.settling_time);
        printf("  overshoot=%.1f%% GM=%.1fdB PM=%.1fdeg\n", p.overshoot_pct, cl.gain_margin, cl.phase_margin);
        free(plant.poles);
        imc_tf_free(&c.P_minus); imc_tf_free(&c.Q); imc_tf_free(&c.C_equivalent);
        imc_tf_free(&cl.complementary); imc_tf_free(&cl.sensitivity);
        imc_tf_free(&cl.process_model); imc_tf_free(&cl.actual_plant);
    }
    return 0;
}
