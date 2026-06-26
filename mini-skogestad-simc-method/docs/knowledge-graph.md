# Knowledge Graph: mini-skogestad-simc-method

## L1: Definitions (Complete)

| Term | C Type | Lean Structure | Status |
|------|--------|----------------|--------|
| FOPDT Model | simc_fopdt_t | FOPDTModel | Complete |
| SOPDT Model | simc_sopdt_t | - | Complete |
| Integrating Process | simc_integ_t | - | Complete |
| PID Parameters | simc_pid_params_t | PIDParams | Complete |
| SIMC Tuning Spec | simc_tuning_spec_t | SIMCSpec | Complete |
| Process Model Type | simc_model_type_t | ModelType | Complete |
| PID Form | simc_pid_form_t | PIDForm | Complete |

## L2: Core Concepts (Complete)

| Concept | Implementation | Status |
|---------|---------------|--------|
| IMC-based PID design | simc_tune_pi_fopdt() | Complete |
| Feedback control | simc_pid_state_t | Complete |
| Setpoint weighting (2-DOF) | simc_apply_setpoint_weighting() | Complete |
| Anti-windup (back-calculation) | simc_pid_state_t.kaw | Complete |
| Normalized dead time | simc_normalized_dead_time() | Complete |
| Lag-dominance criterion | simc_is_lag_dominant() | Complete |
| Loop transfer function | simc_loop_tf() | Complete |

## L3: Engineering Structures (Complete)

| Structure | Implementation | Status |
|-----------|---------------|--------|
| Discrete PID (positional/velocity) | simc_pid_state_t | Complete |
| Step response simulation | simc_fopdt_step_response() | Complete |
| Frequency response | simc_fopdt_freq_response() | Complete |
| PID form conversion (ideal/series) | simc_ideal_to_series() | Complete |
| Sampling time recommendation | simc_recommended_sampling_time() | Complete |
| Step response identification | simc_identify_fopdt() | Complete |

## L4: Engineering Laws/Standards (Complete)

| Law/Standard | Implementation | Lean Theorem | Status |
|-------------|---------------|-------------|--------|
| Ziegler-Nichols (open-loop) | simc_zn_open_loop_pi/pid() | zn_pi_gain_proportionality | Complete |
| Ziegler-Nichols (closed-loop) | simc_zn_closed_loop_pi/pid() | - | Complete |
| Cohen-Coon method | simc_cohen_coon_pi/pid() | - | Complete |
| SIMC PI formula | simc_tune_pi_fopdt() | simc_kc_positive | Complete |
| Half-rule theorem | simc_half_rule_lag_series() | half_rule_delay_nonneg_nat | Complete |
| Gain margin lower bound | simc_compute_margins() | - | Complete |
| Ms sensitivity peak | simc_compute_ms() | - | Complete |

## L5: Algorithms/Methods (Complete)

| Algorithm | Function | Complexity | Status |
|-----------|----------|------------|--------|
| SIMC PI tuning (FOPDT) | simc_tune_pi_fopdt() | O(1) | Complete |
| SIMC PID tuning (FOPDT) | simc_tune_pid_fopdt() | O(1) | Complete |
| SIMC PI (Integrating) | simc_tune_pi_integrating() | O(1) | Complete |
| SIMC SOPDT (half-rule) | simc_tune_sopdt() | O(1) | Complete |
| Half-rule model reduction | simc_half_rule_lag_series() | O(n) | Complete |
| Ms computation | simc_compute_ms() | O(n_points) | Complete |
| Gain/phase margins | simc_compute_margins() | O(n log n) | Complete |
| IMC-PI/PID | simc_imc_pi/pid() | O(1) | Complete |
| AMIGO PI | simc_amigo_pi() | O(1) | Complete |
| Lambda tuning | simc_lambda_pi() | O(1) | Complete |
| Adaptive RLS | simc_rls_update() | O(1) | Complete |
| Monte Carlo robustness | simc_monte_carlo_robustness() | O(n) | Complete |
| Gain scheduling | simc_gs_interpolate() | O(log n) | Complete |

## L6: Canonical Problems (Complete)

| Problem | Example File | Status |
|---------|-------------|--------|
| Level control (surge tank) | example_level.c | Complete |
| Temperature control (heat exchanger) | example_temp.c | Complete |
| Flow control (orifice plate) | example_flow.c | Complete |

## L7: Industrial Applications (Complete)

| Application | Function | Keywords | Status |
|------------|----------|----------|--------|
| Surge tank level | simc_application_level_surge() | tank area, max flow | Complete |
| Tight level (boiler drum) | simc_application_level_tight() | boiler, carryover | Complete |
| Heat exchanger temp | simc_application_temperature_heat_exchanger() | thermal, Toyota | Complete |
| Reactor temperature | simc_application_temperature_reactor() | exothermic, Bass beer | Complete |
| Flow control | simc_application_flow_control() | orifice, NASA rocket | Complete |
| Gas pressure | simc_application_pressure_gas() | pipeline, compressor | Complete |
| Composition/analyzer | simc_application_composition() | distillation, pH | Complete |
| Cascade master loop | simc_application_cascade_master() | inner-outer loop | Complete |
| Application report | simc_application_report() | summary generator | Complete |

## L8: Advanced Topics (Complete)

| Topic | Implementation | Keywords | Status |
|-------|---------------|----------|--------|
| Adaptive SIMC (RLS) | simc_rls_init/update/to_fopdt() | recursive, forgetting factor | Complete |
| Monte Carlo robustness | simc_monte_carlo_robustness() | stochastic, uncertainty | Complete |
| Gain-scheduled SIMC | simc_gs_add_point/interpolate() | time-varying, nonlinear | Complete |
| Feedforward + SIMC | simc_feedforward_static_gain/lead_lag() | disturbance rejection | Complete |
| Unstable process tuning | simc_tune_unstable_fopdt() | open-loop unstable, runaway | Complete |

## L9: Research Frontiers (Partial)

| Topic | Status | Notes |
|-------|--------|-------|
| Industrial AI auto-tuning | Partial | RLS adaptation provides foundation |
| Reinforcement learning PID | Not implemented | Future work |
| Digital twin integration | Documented only | See course-tree.md |
| IT/OT convergence for SIMC | Documented only | See course-tree.md |
