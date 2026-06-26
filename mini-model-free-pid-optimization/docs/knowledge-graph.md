# Knowledge Graph — mini-model-free-pid-optimization

## L1: Definitions
| # | Knowledge Point | C Implementation | Lean Formalization |
|---|----------------|-----------------|-------------------|
| 1 | PID Parameters (Kp, Ki, Kd) | `mfpo_pid_params_t` in `mfpo_types.h` | `PIDParams` structure in `mfpo_lean.lean` |
| 2 | PID with derivative filter (PIDF) | `mfpo_pidf_params_t` | — |
| 3 | 2-DOF PID (setpoint weighting) | `mfpo_pid_2dof_params_t` | — |
| 4 | Performance Index (ISE, IAE, ITAE, ITSE) | `mfpo_perf_index_t` enum | `PerfIndex` inductive type |
| 5 | Optimization Result | `mfpo_optim_result_t` | `OptimResult` structure |
| 6 | Parameter Bounds | `mfpo_param_bounds_t` | `ParamBounds` structure |
| 7 | Simplex Vertex | `mfpo_nm_vertex_t` | `NMVertex` structure |
| 8 | Simplex (n+1 points) | `mfpo_nm_simplex_t` | `NMSimplex` structure |
| 9 | Optimization History | `mfpo_history_t` | `OptimHistory` type |
| 10 | Step Response Metrics | `mfpo_step_metrics_t` | `StepMetrics` structure |

## L2: Core Concepts
| # | Knowledge Point | Implementation |
|---|----------------|---------------|
| 1 | Model-Free vs Model-Based Optimization | `mfpo_simc_tune()` / `mfpo_zn_tune()` vs all optimizers |
| 2 | Objective Function (cost minimization) | `mfpo_objective_t` callback type |
| 3 | Gradient-Free Optimization | All 6 algorithms (NM, SPSA, BO, SA, PS, PSO) |
| 4 | Stochastic Optimization | SPSA, SA, PSO |
| 5 | Deterministic Direct Search | NM, PS |
| 6 | Exploration vs Exploitation | BO acquisition functions, SA temperature, PSO inertia |
| 7 | Convergence Criteria | Diameter-based, gradient-norm, stagnation, step-size |
| 8 | Anti-Windup | Back-calculation method in `mfpo_pid_step_response()` |
| 9 | Feedback Control Loop | PID simulation in `mfpo_core.c` |
| 10 | FOPDT Modeling | `mfpo_fopdt_model_t`, `mfpo_fopdt_estimate()` |

## L3: Engineering Structures
| # | Knowledge Point | Implementation |
|---|----------------|---------------|
| 1 | Simplex Data Structure (NM) | `mfpo_nm_simplex_t` |
| 2 | SPSA Gain Sequences | `mfpo_spsa_gain_a()`, `mfpo_spsa_gain_c()` |
| 3 | GP Kernel Matrix | `mfpo_gp_t`, `mfpo_kernel_matrix()` |
| 4 | Cholesky Decomposition | `mfpo_cholesky_decompose()` |
| 5 | Cooling Schedule Variants | 5 types in `mfpo_sa_cooling_t` |
| 6 | PSO Swarm/Topology | `mfpo_pso_swarm_t`, star/ring/VN |
| 7 | Pattern Search Directions | `mfpo_ps_directions()` |
| 8 | Discrete-Time PID (parallel form) | in `mfpo_pid_step_response()` |
| 9 | Delay Line (circular buffer) | FOPDT dead-time in simulation |
| 10 | Optimization History Trace | `mfpo_history_t` with append/logging |

## L4: Engineering Laws & Standards
| # | Knowledge Point | Implementation |
|---|----------------|---------------|
| 1 | SIMC Tuning Rule (Skogestad 2003) | `mfpo_simc_tune()` |
| 2 | Ziegler-Nichols Ultimate Gain Method | `mfpo_zn_tune()` |
| 3 | NM Convergence (Lagarias et al. 1998) | `mfpo_nm_check_convergence()` |
| 4 | SPSA Convergence (Spall 1992: α-2γ>0) | Gain sequence design: α=0.602, γ=0.101 |
| 5 | Hajek (1988) SA Convergence | Logarithmic cooling: guaranteed convergence |
| 6 | Clerc & Kennedy (2002) PSO Constriction | `mfpo_pso_inertia_weight()` constriction mode |
| 7 | Torczon (1997) Pattern Search Convergence | `mfpo_ps_check_convergence()` |
| 8 | GP Predictive Distribution (R&W 2006 Ch.2) | `mfpo_gp_predict()` |
| 9 | Metropolis-Hastings Criterion | `mfpo_sa_metropolis_accept()` |
| 10 | IEEE 754 Float Properties | Used in Lean formalization (Float-only fields) |

## L5: Algorithms & Methods
| # | Algorithm | Implementation File |
|---|----------|-------------------|
| 1 | Nelder-Mead Simplex (1965) | `src/mfpo_nelder_mead.c` |
| 2 | SPSA (Spall 1992) | `src/mfpo_spsa.c` |
| 3 | Bayesian Optimization (GP-based) | `src/mfpo_bayesian.c` |
| 4 | Simulated Annealing (Kirkpatrick 1983) | `src/mfpo_simulated_annealing.c` |
| 5 | Pattern Search / Hooke-Jeeves (1961) | `src/mfpo_pattern_search.c` |
| 6 | Particle Swarm Optimization (1995) | `src/mfpo_pso.c` |
| 7 | FOPDT Estimation (Two-Point Method) | `mfpo_fopdt_estimate()` in `mfpo_core.c` |
| 8 | Performance Index Computation | `mfpo_perf_index_name()` etc. |
| 9 | Pseudo-RNG (LCG Park-Miller) | `mfpo_rand_*()` in `mfpo_core.c` |
| 10 | Penalty Method for Constraints | `mfpo_spsa_penalty_cost()` |

## L6: Canonical Problems
| # | Problem | Example File | Plant Model |
|---|--------|-------------|-------------|
| 1 | DC Motor Speed Control | `examples/example_dc_motor.c` | FOPDT (K=150, τ=0.5, θ=0.05) |
| 2 | Temperature Control (Detroit Furnace) | `examples/example_temperature.c` | FOPDT (K=2, τ=120, θ=15) |
| 3 | Flow Control (ISA Benchmark) | `examples/example_flow_control.c` | FOPDT (K=0.8, τ=2, θ=0.1) |
| 4 | FOPDT Step Response | `mfpo_pid_step_response()` | Generic FOPDT |
| 5 | SOPDT Step Response | `mfpo_pid_step_response_sopdt()` | Generic SOPDT |
| 6 | Load Disturbance Rejection | All examples (load disturbance at t_d) | — |

## L7: Industrial Applications
| # | Application | Keywords | Implementation |
|---|------------|----------|---------------|
| 1 | DC Motor PID Tuning | DC motor, NASA, RPM | `example_dc_motor.c` |
| 2 | Thermal Process Control | Detroit, furnace, temperature | `example_temperature.c` |
| 3 | Flow Process Control | ISA, flow, benchmark | `example_flow_control.c` |

## L8: Advanced Topics
| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Stochastic Optimization Theory | SPSA convergence gains, SA logarithmic cooling |
| 2 | Adaptive Step Size | NM adaptive parameters, PS golden section |
| 3 | Multi-Objective via Constraint Penalty | `mfpo_spsa_penalty_cost()` |
| 4 | Gaussian Process Surrogate | Full GP implementation with Cholesky |
| 5 | Swarm Diversity Monitoring | `mfpo_pso_swarm_diversity()` |

## L9: Research Frontiers
| # | Topic | Formalization |
|---|-------|--------------|
| 1 | Edge AI PID Auto-Tuning | `EdgeAITuner` structure in Lean |
| 2 | Safe Tuning Proposals | `SafeTuningProposal` structure in Lean |
| 3 | IT/OT Fusion for PID Optimization | Documented in Lean L9 section |
