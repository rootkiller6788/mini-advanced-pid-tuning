/**
 * @file    example_wood_berry.c
 * @brief   Wood-Berry Distillation Column — MIMO PID Decoupling Example (L6)
 *
 * Demonstrates multi-loop PID decoupling on the classic Wood-Berry
 * methanol-water binary distillation column (Wood & Berry, 1973).
 *
 * This is THE most famous 2×2 MIMO benchmark in process control.
 * We compare three configurations:
 *   1. No decoupling (two independent PI loops)
 *   2. Simplified static decoupling
 *   3. Simplified dynamic decoupling
 *
 * The Wood-Berry column separates methanol from water:
 *   y1 = overhead methanol composition (mol%)
 *   y2 = bottoms methanol composition (mol%)
 *   u1 = reflux flow rate
 *   u2 = reboiler steam flow rate
 *
 * Transfer function (time in minutes):
 *   G(s) = [ 12.8 e^{-s}/(16.7s+1),   -18.9 e^{-3s}/(21.0s+1) ]
 *          [  6.6 e^{-7s}/(10.9s+1),  -19.4 e^{-3s}/(14.4s+1) ]
 *
 * RGA = [2.01, -1.01; -1.01, 2.01] → pair y1-u1, y2-u2
 * NI = 0.50 → stable with diagonal pairing
 */

#include <stdio.h>
#include <math.h>
#include "decoupling_core.h"
#include "relative_gain_array.h"
#include "decoupling_matrix.h"
#include "mimo_pid_controller.h"
#include "interaction_analysis.h"
#include "decoupling_methods.h"

int main(void) {
    printf("============================================\n");
    printf("  Wood-Berry Column — MIMO PID Decoupling\n");
    printf("============================================\n\n");

    /* --- Step 1: Define the plant model --- */
    wood_berry_model_t wb;
    wood_berry_init(&wb);

    printf("Wood-Berry Distillation Column Model:\n");
    printf("  G11(s) = %5.1f e^{-%.1fs} / (%.1fs + 1)\n",
           wb.g11.gain, wb.g11.deadtime, wb.g11.time_const);
    printf("  G12(s) = %5.1f e^{-%.1fs} / (%.1fs + 1)\n",
           wb.g12.gain, wb.g12.deadtime, wb.g12.time_const);
    printf("  G21(s) = %5.1f e^{-%.1fs} / (%.1fs + 1)\n",
           wb.g21.gain, wb.g21.deadtime, wb.g21.time_const);
    printf("  G22(s) = %5.1f e^{-%.1fs} / (%.1fs + 1)\n\n",
           wb.g22.gain, wb.g22.deadtime, wb.g22.time_const);

    /* --- Step 2: RGA Analysis --- */
    gain_matrix_t K;
    gain_matrix_init(&K, 2, 2);
    K.K[0][0] = wb.g11.gain; K.K[0][1] = wb.g12.gain;
    K.K[1][0] = wb.g21.gain; K.K[1][1] = wb.g22.gain;

    rga_analysis_t analysis;
    rga_analyze(&analysis, &K);

    printf("RGA Analysis:\n");
    rga_print(&analysis.lambda);
    printf("\n");
    rga_print_pairing(&analysis.best_pairing);
    printf("  RGA Condition Number: %.2f\n",
           rga_condition_number(&analysis.lambda));

    /* --- Step 3: Interaction analysis --- */
    interaction_metrics_t metrics;
    interaction_check_stability(&metrics, &K, &analysis.best_pairing);
    printf("\nStability Assessment:\n");
    printf("  Niederlinski Index: %.4f  %s\n",
           metrics.niederlinski_index,
           metrics.is_structurally_stable ? "✓" : "✗ UNSTABLE");
    printf("  Condition Number:   %.2f  %s\n",
           metrics.condition_number,
           metrics.is_numerically_stable ? "✓" : "✗");
    printf("  Negative RGA Pairs: %d    %s\n",
           metrics.negative_rga_count,
           metrics.is_pairing_valid ? "✓" : "✗");

    /* --- Step 4: Compare decoupling methods --- */
    printf("\n--- Decoupling Method Comparison ---\n");

    /* Configuration A: No decoupling */
    mimo_pid_controller_t mpc_no;
    decoupling_wood_berry_configure(&mpc_no, DECOUPLING_NONE);
    decoupling_performance_t perf_no = decoupling_wood_berry_simulate();
    printf("\n(A) No Decoupling:\n");
    printf("  Interaction Index: %.4f\n", perf_no.interaction_index_before);
    printf("  Loop 1 IAE: %.4f\n", 1.0/perf_no.loop1_performance - 1.0);
    printf("  Loop 2 IAE: %.4f\n", 1.0/perf_no.loop2_performance - 1.0);

    /* Configuration B: Static decoupling */
    mimo_pid_controller_t mpc_static;
    decoupling_wood_berry_configure(&mpc_static, DECOUPLING_STATIC);
    gain_matrix_t K2;
    gain_matrix_init(&K2, 2, 2);
    K2.K[0][0] = 12.8; K2.K[0][1] = -18.9;
    K2.K[1][0] =  6.6; K2.K[1][1] = -19.4;
    double ii_b, ii_a;
    double eff_static = decoupling_evaluate(&K2, &mpc_static.decoupler, &ii_b, &ii_a);
    printf("\n(B) Static Decoupling:\n");
    printf("  Decoupling Matrix: [%.3f, %.3f; %.3f, %.3f]\n",
           mpc_static.decoupler.D[0][0], mpc_static.decoupler.D[0][1],
           mpc_static.decoupler.D[1][0], mpc_static.decoupler.D[1][1]);
    printf("  Index After: %.4f (%.1f%% reduction)\n", ii_a, eff_static);

    /* Configuration C: Dynamic decoupling */
    mimo_pid_controller_t mpc_dyn;
    decoupling_wood_berry_configure(&mpc_dyn, DECOUPLING_SIMPLIFIED_DYNAMIC);
    double eff_dyn = decoupling_evaluate(&K2, &mpc_dyn.decoupler, &ii_b, &ii_a);
    printf("\n(C) Dynamic Decoupling:\n");
    printf("  Index After: %.4f (%.1f%% reduction)\n", ii_a, eff_dyn);

    /* --- Step 5: Best pairing verification --- */
    printf("\n--- Pairing Verification ---\n");
    printf("  Recommended: y1→u1, y2→u2  (RGA λ11=%.2f)\n",
           analysis.lambda.lambda[0][0]);
    printf("  Alternative: y1→u2, y2→u1  (RGA λ12=%.2f) — INFEASIBLE\n",
           analysis.lambda.lambda[0][1]);
    printf("  Conclusion: Diagonal pairing is required for stability.\n");

    printf("\n============================================\n");
    printf("  Wood-Berry analysis complete.\n");
    printf("============================================\n");

    return 0;
}
