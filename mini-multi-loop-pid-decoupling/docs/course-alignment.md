# Course Alignment — Multi-Loop PID Decoupling

## MIT — 6.302 Feedback Systems / 2.171 Digital Control

| Topic | Alignment | Implementation |
|-------|-----------|---------------|
| MIMO Stability Analysis | Niederlinski Theorem, Grosdidier-Morari-Holt | `interaction_check_stability()` |
| Singular Value Analysis | Condition number, MRI | `matrix_condition_number()`, `matrix_morari_index()` |
| Decoupling Control | SVD-based, IMC-based decoupling | `decoupling_svd_design()`, `decoupling_imc_design()` |

## Stanford — ENGR205 Process Control

| Topic | Alignment | Implementation |
|-------|-----------|---------------|
| RGA Analysis | Bristol RGA computation and pairing | `rga_compute()`, `rga_analyze()` |
| Multivariable PID | BLT tuning, sequential design | `mimo_pid_blt_tune()`, `mimo_pid_sequential_design()` |
| Industrial Case Studies | Wood-Berry column, CSTR reactor | Examples |

## Berkeley — ME233 Advanced Control

| Topic | Alignment | Implementation |
|-------|-----------|---------------|
| Lyapunov Methods | Integral controllability conditions | `decoupling_check_integral_controllability()` |
| Robust Control | μ-interaction measure, condition number | `interaction_mu_measure()` |

## CMU — 24-677 Advanced Control Systems

| Topic | Alignment | Implementation |
|-------|-----------|---------------|
| Multivariable Systems | MIMO TF models, interaction analysis | `mimo_tf_model_t`, `interaction_metrics_t` |
| Decentralized Control | Sequential loop closing, partial decoupling | `mimo_pid_sequential_design()`, `decoupling_partial_design()` |

## Caltech — CDS 110 Introduction to Control

| Topic | Alignment | Implementation |
|-------|-----------|---------------|
| Frequency Domain Methods | Dynamic RGA, diagonal dominance | `interaction_dynamic_rga()`, `interaction_diagonal_dominance()` |
| Singular Value Decomposition | SVD-based decoupling, condition number | `matrix_singular_values()`, `decoupling_svd_design()` |

## Georgia Tech — ECE 6550 Nonlinear Control

| Topic | Alignment | Implementation |
|-------|-----------|---------------|
| Inverted Decoupling | Feedback linearization-like structure (Wade 1997) | `decoupling_inverted_2x2()` |

## Purdue — ME 575 Industrial Control

| Topic | Alignment | Implementation |
|-------|-----------|---------------|
| PID for MIMO | Practical multi-loop PID with decoupling | `mimo_pid_controller_t`, all PID functions |
| Process Control Benchmarks | Wood-Berry, reactors, HVAC | 3 example programs |

## ETH Zurich — 227-0216-00L Control Systems II

| Topic | Alignment | Implementation |
|-------|-----------|---------------|
| MIMO Control Design | Decoupling matrix design, RGA, pairing | Full decoupling pipeline |
| Robustness Analysis | Condition number, MRI, μ-analysis | `interaction_analysis.c` |

## ISA/IEC Standards

| Standard | Alignment | Implementation |
|----------|-----------|---------------|
| ISA-5.1 Instrumentation Symbols | Loop identification in comments | L1-L6 notation |
| IEC 61131-3 PID Function Block | ISA-form PID, velocity form | `mimo_pid_single_loop()` |
| ISA-75.01 (relevant for Wood-Berry) | Distillation column variables | `wood_berry_model_t` |
