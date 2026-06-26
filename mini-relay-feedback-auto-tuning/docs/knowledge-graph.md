# Knowledge Graph -- mini-relay-feedback-auto-tuning

## L1 -- Definitions (Complete)

| # | Knowledge Point | Location |
|---|----------------|----------|
| 1 | Relay types (6) | relay_feedback_core.h |
| 2 | FSM states (12) | relay_feedback_core.h |
| 3 | PID forms (4) | relay_feedback_core.h |
| 4 | FOPDT/SOPDT/IPDT models | relay_feedback_core.h |
| 5 | Limit cycle config | relay_feedback_core.h |
| 6 | Relay config | relay_feedback_core.h |
| 7 | Experiment results | relay_feedback_core.h |
| 8 | Data buffer | relay_feedback_core.h |
| 9 | Core autotuner struct | relay_feedback_core.h |
| 10 | PID params struct | relay_pid_tuning_rules.h |
| 11 | Tuning rules (15) | relay_pid_tuning_rules.h |
| 12 | Anti-windup methods (6) | relay_anti_windup.h |
| 13 | PID with AW state | relay_anti_windup.h |
| 14 | Process model types (15) | relay_process_models.h |
| 15 | Process simulator | relay_process_models.h |
| 16 | Auto-tuner full state | relay_auto_tuner.h |

## L2 -- Core Concepts (Complete)

| # | Concept | Location |
|---|---------|----------|
| 1 | Relay feedback loop | relay_feedback_core.c |
| 2 | Symmetric/asymmetric relay | relay_feedback_core.c |
| 3 | Hysteresis for noise | relay_feedback_core.c |
| 4 | Limit cycle detection | relay_feedback_core.c |
| 5 | Zero-crossing detection | relay_feedback_core.c |
| 6 | Process model simulation | relay_feedback_core.c |
| 7 | Bumpless transfer | relay_anti_windup.c |
| 8 | Tracking mode | relay_anti_windup.c |
| 9 | Describing function | relay_describing_function.c |