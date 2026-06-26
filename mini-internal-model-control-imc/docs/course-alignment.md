# Course Alignment — mini-internal-model-control-imc

Nine-university curriculum mapping for IMC knowledge.

## MIT

| Course | Topic | Implementation |
|--------|-------|----------------|
| 6.302 Feedback Systems | IMC architecture, factorization P=P_+·P_−, equivalent feedback | `imc_core.c:imc_factorize()`, `imc_design.c:imc_design_fopdt()` |
| 2.171 Digital Control | Discrete IMC via ZOH/Tustin, sampling effects | `imc_discrete.c:imc_discretize_fopdt()`, `imc_discretize_tustin()` |
| 2.160 Identification | Recursive least squares for adaptive control | `imc_advanced.c:imc_rls_update()` |

## Stanford

| Course | Topic | Implementation |
|--------|-------|----------------|
| ENGR205 Process Control | IMC-PID equivalence, λ tuning, SIMC rules | `imc_pid.c:imc_pid_fopdt_tune()`, `imc_pid.c:imc_simc_pi_tune()` |
| AA272 GNSS | Dead-time compensation, Pade approximation | `imc_core.c:imc_pade_approx()` |
| EE392 Industrial AI | Adaptive IMC, auto-tuning roadmap | `imc_advanced.c:imc_adaptive_step()` |

## Berkeley

| Course | Topic | Implementation |
|--------|-------|----------------|
| ME233 Advanced Control | H2/H∞ optimal factorization, μ-analysis | `imc_core.c:imc_tf_hinf_norm()`, `imc_robustness.c:imc_mu_lower_bound()` |
| EE C128 Mechatronics | Gain-scheduled control, anti-windup | `imc_advanced.c:imc_gain_scheduled_select()`, `imc_anti_windup_apply()` |

## CMU

| Course | Topic | Implementation |
|--------|-------|----------------|
| 24-677 Advanced Control Systems | Robust stability ‖W_m·T‖_∞ < 1, structured uncertainty | `imc_robustness.c:imc_check_robust_stability()` |
| 18-771 Linear Systems | State-space inner-outer factorization | `imc_advanced.c:imc_inner_outer_factorization()` |

## Georgia Tech

| Course | Topic | Implementation |
|--------|-------|----------------|
| ECE 6550 Nonlinear Control | Unstable process IMC design (Blaschke) | `imc_design.c:imc_design_unstable_fo()` |
| AE 6530 Optimal Estimation | RLS with forgetting factor | `imc_advanced.c:imc_rls_init()` |

## Purdue

| Course | Topic | Implementation |
|--------|-------|----------------|
| ME 575 Industrial Control | Process identification: reaction curve, area method, two-point | `imc_process.c:imc_identify_reaction_curve()`, `imc_identify_area()` |
| ECE 602 Lumped Systems | General transfer function factorization | `imc_core.c:imc_factorize()` |

## RWTH Aachen

| Course | Topic | Implementation |
|--------|-------|----------------|
| Industrial Control Systems | Lambda tuning for industrial practice, robustness margins | `imc_pid.c:imc_lambda_select()`, `imc_robustness.c:imc_gain_margin_fopdt()` |
| PLC/SCADA Engineering | Discrete IMC for PLC scan cycles | `imc_discrete.c:imc_discrete_controller_init()` |

## Tsinghua University

| Course | Topic | Implementation |
|--------|-------|----------------|
| 过程控制工程 (Process Control) | FOPDT/SOPDT multi-model design, integrating process control | `imc_design.c:imc_design_integrating()`, `imc_design.c:imc_design_sopdt()` |
| 工业互联网 (Industrial IoT) | Adaptive IMC for time-varying processes | `imc_advanced.c:imc_adaptive_step()` |

## ISA/IEC Standards

| Standard | Topic | Implementation |
|----------|-------|----------------|
| IEC 61131-3 | Discrete controller structure, scan cycle, velocity PID | `imc_pid.c:imc_pid_step()` (velocity form), `imc_discrete.c` |
| ISA-88 | Batch process model identification (step tests) | `imc_process.c:imc_identify_reaction_curve()` |
| IEC 61508/61511 | Robust stability margins for safety validation | `imc_robustness.c:imc_gain_margin_fopdt()`, `imc_phase_margin_fopdt()` |

## Reference Textbooks

| Textbook | Author(s) | Topics |
|----------|-----------|--------|
| Robust Process Control | Morari & Zafiriou (1989) | IMC architecture, factorization, filter design, robustness |
| PID Controllers: Theory, Design, and Tuning | Astrom & Hagglund (1995) | Process identification, PID equivalence, anti-windup |
| Simple Analytic Rules for Model Reduction and PID Tuning | Skogestad (2003) | SIMC rules, half-rule model reduction |
| Process Dynamics and Control | Seborg, Edgar, Mellichamp (2016) | Process identification methods, reaction curve |
| Multivariable Feedback Control | Skogestad & Postlethwaite (2005) | Robust stability, μ-analysis, uncertainty modeling |
| Adaptive Control | Astrom & Wittenmark (1995) | RLS estimation, adaptive IMC structure |
