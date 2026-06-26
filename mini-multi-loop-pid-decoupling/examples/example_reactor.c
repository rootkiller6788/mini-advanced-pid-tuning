/**
 * @file    example_reactor.c
 * @brief   Chemical Reactor Jacket Temperature Control — MIMO Decoupling (L6)
 *
 * Demonstrates multi-loop PID decoupling for a jacketed CSTR
 * (Continuous Stirred-Tank Reactor). The reactor has two interacting
 * temperature loops:
 *
 *   y1 = Reactor temperature (°C)      — controlled
 *   y2 = Jacket temperature (°C)       — controlled
 *   u1 = Feed flow rate (L/min)        — manipulated
 *   u2 = Coolant flow rate (L/min)     — manipulated
 *
 * Transfer function:
 *   G₁₁ =  2.5/(5s+1)          Feed → Reactor temp
 *   G₁₂ = -3.2e^(-0.5s)/(4s+1) Coolant → Reactor temp (cooling effect)
 *   G₂₁ =  0.8e^(-0.3s)/(3s+1) Feed → Jacket temp (preheating)
 *   G₂₂ = -5.0/(2s+1)          Coolant → Jacket temp
 *
 * RGA: Λ ≈ I (λ₁₁ ≈ 1.08) — weak static interaction.
 * However, the dynamic interaction is more significant because the
 * jacket responds much faster (τ=2s) than the reactor (τ=5s).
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
    printf("  CSTR Reactor — MIMO Temperature Decoupling\n");
    printf("============================================\n\n");

    /* Plant model */
    reactor_2x2_model_t r;
    reactor_2x2_init(&r);

    printf("Jacketed CSTR Model:\n");
    printf("  G11(s) = %5.1f / (%.1fs + 1)              [Feed → Reactor]\n",
           r.g11.gain, r.g11.time_const);
    printf("  G12(s) = %5.1f e^{-%.1fs} / (%.1fs + 1)   [Coolant → Reactor]\n",
           r.g12.gain, r.g12.deadtime, r.g12.time_const);
    printf("  G21(s) = %5.1f e^{-%.1fs} / (%.1fs + 1)   [Feed → Jacket]\n",
           r.g21.gain, r.g21.deadtime, r.g21.time_const);
    printf("  G22(s) = %5.1f / (%.1fs + 1)              [Coolant → Jacket]\n\n",
           r.g22.gain, r.g22.time_const);

    /* RGA Analysis */
    gain_matrix_t K;
    gain_matrix_init(&K, 2, 2);
    K.K[0][0] = r.g11.gain; K.K[0][1] = r.g12.gain;
    K.K[1][0] = r.g21.gain; K.K[1][1] = r.g22.gain;

    rga_analysis_t analysis;
    rga_analyze(&analysis, &K);

    printf("RGA Analysis:\n");
    rga_print(&analysis.lambda);

    double kappa = rga_condition_number(&analysis.lambda);
    printf("  RGA Condition Number: %.3f\n", kappa);
    printf("  Interpretation: %s\n\n",
           kappa < 2.0 ? "Weak interaction — simple pairing sufficient" :
           kappa < 10.0 ? "Moderate interaction — RGA pairing recommended" :
           "Strong interaction — decoupling strongly recommended");

    /* NI check */
    pairing_config_t pc;
    pc.n = 2; pc.pair[0] = 0; pc.pair[1] = 1;
    double ni = rga_niederlinski_index(&K, &pc);
    printf("Niederlinski Index: %.4f  %s\n",
           ni, ni > 0.0 ? "(stable)" : "(UNSTABLE!)");

    /* Decoupling comparison */
    printf("\n--- Decoupling Method Comparison ---\n");

    /* No decoupling */
    decoupling_matrix_t D_none;
    decoupling_matrix_init(&D_none, 2, 2, DECOUPLING_NONE, DECOUPLER_PRE_CONTROLLER);
    double ii_b, ii_a;
    decoupling_evaluate(&K, &D_none, &ii_b, &ii_a);
    printf("  No Decoupling:     II = %.4f\n", ii_b);

    /* Static decoupling */
    decoupling_matrix_t D_static;
    decoupling_static_2x2_simplified(&D_static, K.K[0][0], K.K[0][1],
                                      K.K[1][0], K.K[1][1]);
    decoupling_evaluate(&K, &D_static, &ii_b, &ii_a);
    printf("  Static Decoupling: II = %.4f (%.1f%% reduction)\n",
           ii_a, (ii_b > 1e-15) ? (ii_b - ii_a)/ii_b * 100.0 : 0.0);

    /* Dynamic decoupling */
    dynamic_decoupling_filter_t filter;
    fopdt_model_t g11, g12, g21, g22;
    g11 = r.g11; g12 = r.g12; g21 = r.g21; g22 = r.g22;
    bool realizable = decoupling_dynamic_2x2_simplified(&filter,
                           &g11, &g12, &g21, &g22);
    printf("  Dynamic Decoupling: %s\n",
           realizable ? "Realizable ✓" : "Partially unrealizable");

    /* Energy cost */
    double cost_static = interaction_decoupling_energy_cost(&D_static);
    printf("\nDecoupling Energy Cost: %.3f\n", cost_static);
    printf("  (Energy cost = Frobenius norm of D / n)\n");
    printf("  Cost > 2 means decoupling doubles control effort.\n");

    /* Dynamic RGA at important frequency */
    mimo_tf_model_t G;
    mimo_tf_init(&G, 2, 2);
    mimo_tf_set_fopdt(&G, 0, 0, g11.gain, g11.time_const, g11.deadtime);
    mimo_tf_set_fopdt(&G, 0, 1, g12.gain, g12.time_const, g12.deadtime);
    mimo_tf_set_fopdt(&G, 1, 0, g21.gain, g21.time_const, g21.deadtime);
    mimo_tf_set_fopdt(&G, 1, 1, g22.gain, g22.time_const, g22.deadtime);

    rga_matrix_t drga;
    /* Evaluate DRGA at the jacket's dominant frequency (ω ≈ 1/τ = 0.5 rad/s) */
    interaction_dynamic_rga(&K, &G, 0.5, &drga);
    printf("\nDynamic RGA at ω = 0.5 rad/s (jacket bandwidth):\n");
    rga_print(&drga);

    printf("\n============================================\n");
    printf("  Reactor temperature decoupling analysis complete.\n");
    printf("  Recommendation: Static decoupling is sufficient\n");
    printf("  due to weak RGA interaction. Dynamic decoupling\n");
    printf("  provides marginal improvement for this system.\n");
    printf("============================================\n");

    return 0;
}
