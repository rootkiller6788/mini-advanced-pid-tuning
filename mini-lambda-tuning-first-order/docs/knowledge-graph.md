# Knowledge Graph: Lambda Tuning for First-Order Processes

## L1: Definitions

| # | Knowledge Item | Implementation |
|---|---------------|---------------|
| 1 | FOPDT Model: G(s)=K*exp(-L*s)/(T*s+1) | `fopdt_model_t` in lambda_tuning.h |
| 2 | Lambda: desired closed-loop time constant | `lambda_design_t.lambda` |
| 3 | lambda/L ratio: robustness indicator | `lambda_design_t.lambda_ratio` |
| 4 | ISA PID form: Kc*(1+1/(Ti*s)+Td*s) | `pid_params_t.Kc_isa`, `.Ti_isa`, `.Td_isa` |
| 5 | Parallel PID form: Kp+Ki/s+Kd*s | `pid_params_t.Kp`, `.Ki`, `.Kd` |
| 6 | Series PID form: Kc'*(1+1/(Ti'*s))*(1+Td'*s) | `pid_params_t.Kc_series` etc. |
| 7 | Self-regulating process type | `PROCESS_SELF_REGULATING` |
| 8 | Integrating process type | `PROCESS_INTEGRATING` |
| 9 | Process reaction curve (step response) | `step_response_t` |
| 10 | Performance indices: IAE, ISE, ITAE, TV | `sim_result_t` fields |
| 11 | Derivative filter coefficient N | `pid_params_t.N_isa` |
| 12 | Setpoint weights (2DOF control) | `lambda_design_t.setpoint_weight_b/c` |

## L2: Core Concepts

| # | Knowledge Item | Implementation |
|---|---------------|---------------|
| 1 | Feedback control structure | PID computation functions |
| 2 | Anti-windup (clamping, back-calculation) | `anti_windup_method_t`, PID compute functions |
| 3 | Bumpless transfer between modes | `pid_mode_t`, `lambda_pid_set_mode()` |
| 4 | Setpoint weighting for 2DOF | `lambda_pid_set_setpoint_weights()` |
| 5 | Derivative filtering | Tf=Td/N in PID computation |
| 6 | Output rate limiting | `pid_state_t.rate_limit` |
| 7 | Loop performance monitoring | `loop_performance_t`, `lambda_loop_performance()` |
| 8 | Model validation (R-squared, RMSE) | `lambda_validate_model()` |
| 9 | Signal-to-noise ratio estimation | `lambda_estimate_snr()` |
| 10 | Steady-state detection | `lambda_estimate_steady_state()` |

## L3: Engineering Structures

| # | Knowledge Item | Implementation |
|---|---------------|---------------|
| 1 | ISA to Parallel PID conversion | `lambda_convert_isa_to_parallel()` |
| 2 | Parallel to ISA PID conversion | `lambda_convert_parallel_to_isa()` |
| 3 | ISA to Series PID conversion | `lambda_convert_isa_to_series()` |
| 4 | Discrete position form PID | `lambda_discrete_pid_position()` |
| 5 | Discrete incremental (velocity) form | `lambda_discrete_pid_incremental()` |
| 6 | Tustin (bilinear) discretization | `lambda_tustin_discretize()` |
| 7 | Sampling time selection | `lambda_recommend_sampling()` |
| 8 | Honeywell PIDA block mapping | `lambda_to_honeywell_pida()` |
| 9 | Emerson DeltaV PID block mapping | `lambda_to_emerson_deltav()` |
| 10 | Siemens CONT_C block mapping | `lambda_to_siemens_cont_c()` |
| 11 | Rockwell PIDE block mapping | `lambda_to_rockwell_pide()` |

## L4: Engineering Laws

| # | Knowledge Item | Implementation |
|---|---------------|---------------|
| 1 | Lambda PI formula: Kc=T/(K*(lambda+L)), Ti=T | `lambda_tuning_pi()` |
| 2 | Lambda PID formula (half-rule) | `lambda_tuning_pid()` |
| 3 | Skogestad SIMC PI formula | `lambda_skogestad_simc_pi()` |
| 4 | CHR PI/PID formulas | `lambda_chr_tuning()` |
| 5 | Gain margin from frequency response | `lambda_stability_margins()` |
| 6 | Phase margin | `lambda_stability_margins()` |
| 7 | Nyquist stability criterion | `lambda_nyquist_analysis()` |
| 8 | Modulus margin = 1/Ms | `lambda_modulus_margin()` |
| 9 | lambda/L >= 1.5 robustness guideline | `lambda_verify_robustness()` |
| 10 | Ms < 1.7 Astrom robustness criterion | `lambda_estimate_Ms()` |

## L5: Algorithms/Methods

| # | Knowledge Item | Implementation |
|---|---------------|---------------|
| 1 | Lambda PI tuning algorithm | `lambda_tuning_pi()` |
| 2 | Lambda PID tuning algorithm | `lambda_tuning_pid()` |
| 3 | Full lambda tuning with quality assessment | `lambda_tuning_full()` |
| 4 | Skogestad SIMC algorithm | `lambda_skogestad_simc_pi()` |
| 5 | IMC-based PID design | `lambda_imc_pid()` |
| 6 | CHR tuning algorithm | `lambda_chr_tuning()` |
| 7 | 63.2% identification method | `lambda_identify_63p2()` |
| 8 | Area identification method | `lambda_identify_area()` |
| 9 | Two-point identification method | `lambda_identify_two_point()` |
| 10 | Least-squares identification | `lambda_identify_least_squares()` |
| 11 | Method of moments identification | `lambda_identify_moment()` |
| 12 | Ms-constrained lambda (bisection) | `lambda_from_Ms_target()` |
| 13 | Closed-loop dynamics characterization | `lambda_closed_loop_dynamics()` |
| 14 | Frequency response computation | `lambda_fopdt_freq_response()` |
| 15 | Sensitivity function computation | `lambda_sensitivity_response()` |

## L6: Canonical Problems

| # | Knowledge Item | Implementation |
|---|---------------|---------------|
| 1 | Temperature loop tuning | `lambda_create_temperature_loop()`, example |
| 2 | Flow loop tuning | `lambda_create_flow_loop()`, example |
| 3 | Level loop (averaging) tuning | `lambda_create_level_loop()`, example |
| 4 | Pressure loop tuning | `lambda_create_pressure_loop()` |
| 5 | Tuning method comparison | `lambda_compare_tuning_methods()`, example |
| 6 | Closed-loop simulation | `lambda_simulate_closed_loop()` |
| 7 | Performance trade-off curves | `lambda_tradeoff_curve()` |

## L7: Industrial Applications

| # | Knowledge Item | Implementation |
|---|---------------|---------------|
| 1 | Honeywell Experion PKS PIDA configuration | `lambda_to_honeywell_pida()` |
| 2 | Emerson DeltaV PID configuration | `lambda_to_emerson_deltav()` |
| 3 | Siemens SIMATIC S7 CONT_C configuration | `lambda_to_siemens_cont_c()` |
| 4 | Rockwell ControlLogix PIDE configuration | `lambda_to_rockwell_pide()` |
| 5 | Loop performance monitoring | `lambda_loop_performance()` |
| 6 | Limit cycle detection | `lambda_detect_limit_cycle()` |
| 7 | Valve stiction detection | `lambda_detect_stiction()` |
| 8 | Commissioning checklist | `lambda_commissioning_checklist()` |
| 9 | Commissioning report generation | `lambda_commissioning_report()` |
| 10 | Achieved lambda estimation from data | `lambda_estimate_achieved()` |

## L8: Advanced Topics

| # | Knowledge Item | Implementation |
|---|---------------|---------------|
| 1 | Adaptive lambda scheduling | `lambda_adaptive_schedule()` |
| 2 | Throughput-based lambda scheduling | `lambda_schedule_by_throughput()` |
| 3 | Lambda for integrating processes | `lambda_tuning_integrating()` |
| 4 | Lambda for cascade control | `lambda_tuning_cascade()` |
| 5 | Multi-objective lambda optimization | `lambda_multi_objective_optimize()` |
| 6 | Noise-adjusted lambda | `lambda_adjust_for_noise()` |
| 7 | Monte Carlo robustness analysis | `lambda_monte_carlo_robustness()` |
| 8 | Parameter sensitivity analysis | `lambda_parameter_sensitivity()` |
| 9 | IMC filter order optimization | `lambda_recommend_imc_order()` |
| 10 | Valve stiction simulation | `lambda_stiction_model()` |
| 11 | Performance-constrained lambda | `lambda_most_robust_for_performance()` |

## L9: Research Frontiers

| # | Knowledge Item | Status |
|---|---------------|--------|
| 1 | AI-based auto-tuning of lambda | Documented, not implemented |
| 2 | Reinforcement learning for PID adaptation | Documented, not implemented |
| 3 | Digital twin-based lambda optimization | Documented, not implemented |
