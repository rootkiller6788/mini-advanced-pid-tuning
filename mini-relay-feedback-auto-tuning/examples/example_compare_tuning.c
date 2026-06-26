#include "../include/relay_pid_tuning_rules.h"
#include "../include/relay_feedback_core.h"
#include "../include/relay_process_models.h"
#include <stdio.h>
#include <math.h>
#include <string.h>

/**
 * @example example_compare_tuning.c
 * @brief  Compare 8 PID tuning rules for a FOPDT process via IAE metrics.
 *
 * Demonstrates L5/L6: servo and regulatory tuning comparison using
 * the relay-identified ultimate gain Ku and ultimate period Pu.
 * Each rule implements a different trade-off between performance,
 * robustness, and control effort. Uses the library IAE functions
 * for consistent comparison.
 */

int main(void) {
    puts("======================================================================");
    puts("  PID Tuning Rule Benchmark — Relay Feedback Auto-Tuning");
    puts("  Comparing 8 tuning rules for FOPDT process K=1.0 T=20s L=5s");
    puts("  Ku=2.5 Pu=15.0s (from relay experiment)");
    puts("======================================================================");
    puts("");

    double Ku = 2.5, Pu = 15.0, Ts = 0.5;
    fopdt_model_t model = {1.0, 20.0, 5.0};

    /* Evaluate 8 tuning rules */
    tuning_rule_t rules[] = {
        TUNING_RULE_ZN_CLASSIC,
        TUNING_RULE_ZN_SOME_OVERSHOOT,
        TUNING_RULE_TYREUS_LUYBEN,
        TUNING_RULE_AMIGO,
        TUNING_RULE_CHR_SERVO_0,
        TUNING_RULE_CHR_SERVO_20,
        TUNING_RULE_IMC_MODERATE,
        TUNING_RULE_SIMC
    };
    int n_rules = sizeof(rules) / sizeof(rules[0]);

    /* Header */
    printf("%-4s %-28s %8s %8s %8s %12s %12s\n",
           "#", "Rule", "Kp", "Ti", "Td", "IAE_servo", "IAE_load");
    printf("%s\n", "---- ---------------------------- -------- -------- -------- ------------ ------------");

    int ri;
    for (ri = 0; ri < n_rules; ri++) {
        tuning_rule_t rule = rules[ri];
        tuning_rule_info_t info;
        tuning_rule_get_info(rule, &info);

        pid_params_t p = tuning_rule_apply(rule, Ku, Pu, &model, Ts);
        double iae_s = tuning_rule_iae_servo(&p, &model, Ts, 200.0, 1.0);
        double iae_l = tuning_rule_iae_load(&p, &model, Ts, 200.0, 5.0);

        printf("%-4d %-28s %8.3f %8.2f %8.3f %12.4f %12.4f\n",
               ri + 1, info.name, p.Kp, p.Ti, p.Td, iae_s, iae_l);
    }

    /* Best servo recommendation */
    tuning_rule_t best_rule;
    double best_iae;
    tuning_rule_recommend(rules, n_rules, &model, Ts, false, &best_rule, &best_iae);
    tuning_rule_info_t info_best;
    tuning_rule_get_info(best_rule, &info_best);
    puts("");
    printf("  >> Best servo tracking:  %s (IAE=%.4f)\n", info_best.name, best_iae);

    /* Best load rejection recommendation */
    tuning_rule_recommend(rules, n_rules, &model, Ts, true, &best_rule, &best_iae);
    tuning_rule_get_info(best_rule, &info_best);
    printf("  >> Best load rejection:  %s (IAE=%.4f)\n", info_best.name, best_iae);

    puts("");
    puts("  Note: Lower IAE = better performance. Servo minimizes setpoint error.");
    puts("        Load IAE measures disturbance rejection (step on process input).");
    puts("");
    puts("======================================================================");
    return 0;
}
