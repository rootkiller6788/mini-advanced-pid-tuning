#include "../include/relay_feedback_core.h"
#include "../include/relay_pid_tuning_rules.h"
#include "../include/relay_auto_tuner.h"
#include "../include/relay_anti_windup.h"
#include "../include/relay_process_models.h"
#include <stdio.h>
#include <math.h>

/**
 * @example example_auto_tune.c
 * @brief  Complete auto-tune-to-PID-control on a flow loop (FOPDT K=1.5 T=3s L=0.5s).
 *
 * Demonstrates L3/L5/L6: relay auto-tuning state machine with PID engagement,
 * anti-windup, and bumpless transfer. Fast process for quick demonstration.
 */

int main(void)
{
    puts("======================================================================");
    puts("  Full Auto-Tune and PID Control - Flow Loop");
    puts("  Astrom-Hagglund Relay Method + Ziegler-Nichols Tuning");
    puts("======================================================================");
    puts("  Process: FOPDT K=1.50, T=3.00s, L=0.50s (flow control)");
    puts("  Step 1: Relay experiment at SP=0 to find Ku, Pu");
    puts("  Step 2: PID engages with Z-N tuning, SP step to 50%");
    puts("======================================================================");

    /* Configure auto-tuner for fast flow loop */
    autotuner_full_t at;
    autotuner_init(&at, "FIC-301");
    autotuner_configure_for_flow(&at);
    at.cfg.setpoint = 0.0;
    at.relay.config.lc_config.min_cycles = 3;
    autotuner_start(&at);

    /* Initialize flow process (FOPDT K=1.5,T=3s,L=0.5s,noise=0.02) */
    process_sim_t ps;
    process_sim_init_fopdt(&ps, 1.5, 3.0, 0.5, 0.1, 0.02);

    /* Initialize PID with conservative defaults (will be re-tuned) */
    pid_aw_state_t pid;
    pid_aw_init(&pid, 1.0, 10.0, 0.0, 10.0, 1.0, 1.0,
                10.0, 0.0, 100.0, 0.1, AW_METHOD_BACK_CALCULATION);

    bool pid_active = false;
    double pv = 0.0, co = 0.0, sp = 0.0;
    int i;

    for (i = 0; i < 900; i++) {
        /* Apply CO to process, measure PV */
        pv = process_sim_step(&ps, co);

        /* Auto-tuner step */
        bool auto_mode = false;
        bool done = autotuner_step(&at, pv, 0.1, &co, &auto_mode);

        /* When tuning completes, engage PID with bumpless transfer */
        if (done && !pid_active) {
            pid_params_t params;
            bool valid;
            autotuner_get_pid_params(&at, &params, &valid);
            puts("");
            printf("  *** Auto-Tuning Complete at t=%.1fs ***\n", i * 0.1);
            printf("  Ku=%.4f  Pu=%.4fs  Amp=%.4f  Cy=%u  SNR=%.1f\n",
                   at.relay.results.ultimate_gain,
                   at.relay.results.ultimate_period,
                   at.relay.results.oscillation_amplitude,
                   (unsigned)at.relay.results.cycles_detected,
                   at.relay.results.measurement_snr);
            if (valid) {
                printf("  Z-N PID: Kp=%.4f  Ti=%.4fs  Td=%.4fs\n",
                       params.Kp, params.Ti, params.Td);
            }
            pid_aw_update_params(&pid, params.Kp, params.Ti, params.Td);
            pid_aw_set_tracking(&pid, co);
            pid_aw_set_auto(&pid);
            sp = 50.0;  /* Setpoint step: 0% -> 50% */
            pid_active = true;
        }

        /* PID control after auto-tuning */
        if (pid_active && auto_mode) {
            co = pid_aw_step(&pid, sp, pv);
        }

        /* Log every 50 steps (5 seconds) */
        if (i % 50 == 0) {
            printf("  t=%5.1f  PV=%6.2f  CO=%6.2f  SP=%4.1f  st=%d  cy=%u\n",
                   i * 0.1, pv, co, sp,
                   (int)at.relay.state,
                   (unsigned)at.relay.cycle_count);
        }
    }

    puts("");
    double err = fabs(sp - pv);
    printf("  === Final: PV=%.2f  SP=%.1f  Error=%.2f ===\n", pv, sp, err);
    if (err < 2.0)
        puts("  SUCCESS: PID tracking within 2% of setpoint");
    else if (err < 5.0)
        puts("  OK: PID tracking within 5% of setpoint");
    else
        puts("  NOTE: Large steady-state error, check tuning params");

    process_sim_free(&ps);
    puts("");
    return 0;
}
