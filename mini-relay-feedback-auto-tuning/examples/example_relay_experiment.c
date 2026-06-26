#include "../include/relay_feedback_core.h"
#include "../include/relay_describing_function.h"
#include "../include/relay_process_models.h"
#include "../include/relay_pid_tuning_rules.h"
#include <stdio.h>
#include <math.h>

/**
 * @example example_relay_experiment.c
 * @brief  Simulate a relay feedback experiment on a FOPDT flow process.
 *
 * Demonstrates L2/L4/L5: the relay is placed in the feedback path. The
 * process is perturbed by a relay with hysteresis, producing a stable
 * limit cycle. Ku and Pu are estimated from the oscillation amplitude
 * and period using the describing function approximation.
 *
 * Process: FOPDT (flow loop) with K=1.5, T=8s, L=2s, measurement noise
 */

int main(void) {
    puts("======================================================================");
    puts("  Relay Feedback Auto-Tuning Experiment");
    puts("  Astrom-Hagglund Method (1984)");
    puts("======================================================================");
    puts("  Process: FOPDT K=1.50, T=8.00s, L=2.00s");
    puts("  Relay:  Hysteresis symmetric, amplitude=5.0, hysteresis=0.5");
    puts("  Sample: Ts=0.1s, max duration=120s");
    puts("======================================================================");
    puts("");

    /* Initialize process simulator */
    process_sim_t ps;
    process_sim_init_fopdt(&ps, 1.5, 8.0, 2.0, 0.1, 0.03);

    /* Initialize relay auto-tuner */
    relay_autotuner_t rt;
    relay_autotuner_init(&rt, "FIC-101");
    relay_autotuner_configure(&rt, RELAY_TYPE_IDEAL_SYMMETRIC,
                               5.0, 0.01, 0.05, 200.0, 20.0, 0.05);
    rt.config.lc_config.min_cycles = 3;
    rt.config.lc_config.period_tol = 0.15;
    rt.config.lc_config.amplitude_tol = 0.15;
    relay_autotuner_start(&rt, 0.0);

    puts("  Starting relay experiment...\n");
    printf("  %6s %8s %8s %6s %4s\n", "Time(s)", "PV", "CO", "State", "Cyc");
    printf("  ------ -------- -------- ------ ----\n");

    double pv = 0.0, co = 0.0;
    int i;
    bool experiment_done = false;

    for (i = 0; i < 1500 && !experiment_done; i++) {
        /* Apply previous CO to process, measure PV */
        pv = process_sim_step(&ps, co);

        /* Feed PV to relay auto-tuner, get new CO */
        bool done;
        relay_autotuner_step(&rt, pv, 0.1, &co, &done);

        /* Log every 100 steps (10 seconds) */
        if (i % 100 == 0) {
            printf("  %6.1f %8.3f %8.2f %6d %4u\n",
                   i * 0.1, pv, co, (int)rt.state, (unsigned)rt.cycle_count);
        }

        if (done) {
            printf("  %6.1f %8.3f %8.2f %6d %4u  <-- done\n",
                   i * 0.1, pv, co, (int)rt.state, (unsigned)rt.cycle_count);
            experiment_done = true;
        }
    }

    puts("");

    /* Display results */
    if (rt.results.valid) {
        puts("  ========== Relay Experiment Results ==========");
        printf("  Ultimate Gain Ku        = %.4f\n", rt.results.ultimate_gain);
        printf("  Ultimate Period Pu      = %.4f s\n", rt.results.ultimate_period);
        printf("  Ultimate Frequency w_u  = %.4f rad/s\n", rt.results.oscillation_freq);
        printf("  Oscillation Amplitude   = %.4f\n", rt.results.oscillation_amplitude);
        printf("  Cycles Detected         = %u\n", (unsigned)rt.results.cycles_detected);
        printf("  Period Std Dev          = %.4f s\n", rt.results.cycle_period_std);
        printf("  SNR                     = %.1f\n", rt.results.measurement_snr);
        puts("  ===============================================");
        puts("");

        /* Compute PID parameters using Z-N */
        pid_params_t pid = zn_classic_pid(rt.results.ultimate_gain,
                                           rt.results.ultimate_period, 0.1);
        puts("  === Ziegler-Nichols PID Parameters ===");
        printf("  Kp=%.4f  Ti=%.4f s  Td=%.4f s\n", pid.Kp, pid.Ti, pid.Td);
        printf("  Ki=%.4f  Kd=%.4f  N=%.1f\n", pid.Ki, pid.Kd, pid.N);
        puts("  =======================================");
    } else {
        puts("  No valid results. The experiment may need:");
        puts("  - Larger relay amplitude for higher SNR");
        puts("  - Longer max duration for slow processes");
        puts("  - Adjusted hysteresis band");
    }

    process_sim_free(&ps);
    puts("");
    return 0;
}
