/**
 * @file example_compare_methods.c
 * @brief L6 Canonical Problem: Compare Lambda, SIMC, and CHR Tuning
 *
 * Compares multiple tuning methods on the same FOPDT process
 * to illustrate the performance-robustness trade-off.
 */

#include "lambda_tuning.h"
#include "lambda_simulation.h"  /* for lambda_compare_tuning_methods */
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("============================================================\n");
    printf("  TUNING METHOD COMPARISON\n");
    printf("  Lambda vs SIMC vs CHR on a FOPDT Process\n");
    printf("============================================================\n\n");

    /* Define a standard process: K=1.5, T=20, L=4 */
    fopdt_model_t process;
    process.K = 1.5;
    process.T = 20.0;
    process.L = 4.0;
    process.y0 = 0.0;
    process.u0 = 30.0;
    process.bias = 50.0;

    printf("Process: G(s) = %.1f * exp(-%.1f*s) / (%.1f*s + 1)\n",
           process.K, process.L, process.T);
    printf("L/T ratio = %.2f\n\n", process.L / process.T);

    /* Lambda recommendation */
    double lambda = lambda_recommend_from_L(process.L, 2);
    printf("Lambda (moderate): %.1f seconds\n\n", lambda);

    /* Compare methods */
    tuning_comparison_t comp[5];
    int n = lambda_compare_tuning_methods(&process, lambda, comp, 5);
    lambda_print_comparison(comp, n);

    /* Compute lambda-tuned PI directly for report */
    printf("\n--- Detailed Lambda PI Report ---\n");
    double Kc, Ti;
    lambda_tuning_pi(&process, lambda, &Kc, &Ti);
    lambda_design_t design = {lambda, lambda/process.L, 0, 0.1, 1.0, 0.0};
    lambda_tuning_result_t result;
    lambda_tuning_full(&process, &design, &result);
    lambda_print_tuning_report(&result);

    /* Also show SIMC */
    printf("\n--- SIMC PI Comparison ---\n");
    double Kc_simc, Ti_simc;
    lambda_skogestad_simc_pi(&process, lambda, &Kc_simc, &Ti_simc);
    printf("SIMC:  Kc=%.4f, Ti=%.1f\n", Kc_simc, Ti_simc);
    double Ms_simc = lambda_estimate_Ms(&process, Kc_simc, Ti_simc);
    printf("       Ms=%.3f\n", Ms_simc);

    /* And CHR */
    printf("\n--- CHR Comparison ---\n");
    double Kc_chr, Ti_chr, Td_chr;
    lambda_chr_tuning(&process, 1, 0, &Kc_chr, &Ti_chr, &Td_chr);
    printf("CHR (disturbance, 0%% OS):  Kc=%.4f, Ti=%.1f, Td=%.3f\n",
           Kc_chr, Ti_chr, Td_chr);

    printf("\n============================================================\n");
    printf("  Comparison complete.\n");
    printf("============================================================\n");

    return 0;
}
