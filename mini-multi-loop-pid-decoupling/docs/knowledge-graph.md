# Knowledge Graph — Multi-Loop PID Decoupling

## L1 — Definitions

| # | Term | Definition | C Representation | Lean Representation |
|---|------|-----------|-----------------|-------------------|
| 1 | MIMO System | Multi-Input Multi-Output plant with n_u inputs, n_y outputs | `mimo_tf_model_t` | — |
| 2 | FOPDT Model | First-Order Plus Dead Time: G(s) = K·e^{-θs}/(τs+1) | `fopdt_model_t` | — |
| 3 | SOPDT Model | Second-Order Plus Dead Time | `sopdt_model_t` | — |
| 4 | Gain Matrix | Steady-state gain: K[i][j] = Δy_i/Δu_j | `gain_matrix_t` | — |
| 5 | RGA Matrix | Relative Gain Array: Λ = K.*(K^{-1})^T | `rga_matrix_t` | `Mat2x2.rga` |
| 6 | RGA Element | λ_ij = K[i][j] · (K^{-1})[j][i] | `double lambda[][]` | — |
| 7 | Pairing | Bijection outputs→inputs for decentralized control | `pairing_config_t` | — |
| 8 | Decoupling Matrix | D transforms controller outputs into plant inputs | `decoupling_matrix_t` | `Mat2x2.inv` |
| 9 | Niederlinski Index | NI = det(K)/∏k_{ii} — stability necessary condition | `niederlinski_index` | `Mat2x2.niederlinski_index` |
| 10 | Condition Number | γ(K) = σ_max/σ_min — sensitivity measure | `matrix_condition_number()` | `cond_number_1x1` |
| 11 | Morari Resiliency Index | MRI = σ_min(K) — minimum gain direction | `matrix_morari_index()` | — |
| 12 | Wood-Berry Column | Methanol-water distillation benchmark (1973) | `wood_berry_model_t` | — |
| 13 | Decoupling Type | Static, simplified dynamic, ideal, inverted, SVD, IMC | `decoupling_type_t` | `MimoDecouplingConfig` |
| 14 | Decoupler Placement | Pre-controller, post-controller, feedforward, feedback | `decoupler_placement_t` | — |
| 15 | Pairing Quality | Optimal, acceptable, marginal, infeasible | `pairing_quality_t` | — |
| 16 | PID Velocity Form | Δu[n] = Kp(Δe + Ts/Ti·e + Td/Ts·Δ²y_f) | `mimo_pid_single_loop()` | `pid_velocity_step` |
| 17 | Lead-Lag Filter | C(s) = K·(T1s+1)/(T2s+1)·e^{-θs} | `lead_lag_t` | — |
| 18 | Interaction Index | II = ||offdiag(GD)||_F / ||diag(GD)||_F | `decoupling_evaluate()` | — |
| 19 | BLT Detuning Factor | F multiplies ZN integral times for multi-loop stability | `blt_detuning_factor` | `blt_detuning_factor` |
| 20 | Sequential Loop Closing | Design loops one at a time incorporating closed-loop effects | `sequential_loop_state_t` | — |

## L2 — Core Concepts

| # | Concept | Description | Implementation |
|---|---------|-------------|---------------|
| 1 | Loop Interaction | Cross-coupling between control loops in MIMO systems | `interaction_metrics_t` |
| 2 | Decoupling Principle | Make apparent plant diagonal: G_eff = G·D ≈ diag | `decoupling_matrix_t` |
| 3 | Static vs Dynamic | DC inverse vs frequency-dependent decoupling | `decoupling_type_t` enum |
| 4 | Simplified Decoupling | D_ii=1, D_ij=-G_ij/G_ii for i≠j | `decoupling_static_2x2_simplified()` |
| 5 | Ideal Decoupling | D(s)=G(s)^{-1} — perfect at all frequencies | `decoupling_ideal_2x2()` |
| 6 | Inverted Decoupling | Feedback structure: u=u_c-D_inv·u (Wade 1997) | `decoupling_inverted_2x2()` |
| 7 | One-Way Decoupling | Triangular: decouple only one direction | `DECOUPLING_PARTIAL_ONE_WAY` |
| 8 | IMC Decoupling | Internal Model Control framework + robustness filter | `decoupling_imc_design()` |
| 9 | Bumpless Transfer | Smooth manual→auto transition for MIMO | `mimo_pid_bumpless_transfer()` |
| 10 | Anti-Windup for MIMO | Back-calculation tracking across multiple loops | `mimo_pid_single_loop()` anti-windup |
| 11 | Setpoint Weighting | e[n]=β·r[n]-y[n], β∈[0,1] | `mimo_pid_loop_t.beta` |
| 12 | Feedforward Decoupling | Add decoupling signal to controller output | `DECOUPLER_FEEDFORWARD` |

## L3 — Engineering Structures

| # | Structure | Description | Implementation |
|---|-----------|-------------|---------------|
| 1 | MIMO PID Architecture | Parallel PID loops + decoupling matrix | `mimo_pid_controller_t` |
| 2 | ISA PID Form | Kp(1 + 1/Ti·s + Td·s) — non-interacting | `PID_FORM_ISA_STANDARD` |
| 3 | Parallel PID Form | Kp + Ki/s + Kd·s | `PID_FORM_PARALLEL` |
| 4 | Velocity PID Form | Incremental: Δu[n] avoids integral windup accumulation | `pid_velocity_step` |
| 5 | Pre-compensator | D before plant: u=D·u_c → G_app=G·D | `DECOUPLER_PRE_CONTROLLER` |
| 6 | Post-compensator | D after measurement: y_c=D·y → G_app=D·G | `DECOUPLER_POST_CONTROLLER` |
| 7 | Back-Calculation AW | I[n]+=(Ts/Tt)·(u_sat-u) — Åström-Hägglund §3.5 | `AW_METHOD_BACK_CALC` |
| 8 | Discrete FOPDT | y[k]=a·y[k-1]+K·(1-a)·u[k-d], a=e^{-Ts/τ} | `decoupling_fopdt_step()` |
| 9 | Derivative Filter | First-order: D_f[n]=α·D_f[n-1]+(1-α)·raw, α=Td/(Td+N·Ts) | `mimo_pid_single_loop()` N=8 |
| 10 | MIMO Runtime State | Per-sample storage for each PID loop | `mimo_pid_runtime_t` |

## L4 — Engineering Laws / Standards

| # | Theorem/Law | Statement | C Verification | Lean Theorem |
|---|-------------|-----------|---------------|-------------|
| 1 | RGA Definition | Λ=K.*(K^{-1})^T (Bristol 1966) | `rga_compute()` | — |
| 2 | RGA Row Sum | Σ_j λ_ij = 1 ∀i | `rga_check_consistency()` | `rga_row_sum_one` |
| 3 | RGA Column Sum | Σ_i λ_ij = 1 ∀j | `rga_check_consistency()` | `rga2x2_col_sum_one` |
| 4 | RGA Identity | K diagonal → Λ = I | — | `rga_diagonal_is_identity` |
| 5 | RGA Scaling | RGA(αK) = RGA(K) for α≠0 | — | `rga_scaling_invariant_2x2` |
| 6 | Niederlinski Theorem | NI<0 → instability with integral action (1971) | `rga_niederlinski_index()` | `ni_sign_equals_rga_sign` |
| 7 | Grosdidier-Morari-Holt Rule | λ_ii<0 → instability if any loop fails (1985) | `rga_evaluate_pair()` | `grosdidier_morari_holt_2x2` |
| 8 | Matrix Inverse Identity | K·K^{-1}=I | `matrix_inverse()` test | `decoupling_identity_2x2` |
| 9 | Condition Number | κ_1(K)=||K||_1·||K^{-1}||_1 | `matrix_condition_number()` | — |
| 10 | Morari Resiliency | MRI=σ_min(K) → controllability bound | `matrix_morari_index()` | — |
| 11 | ZN Ratio for MIMO | Kc_eff = Kc / √λ_ii (interaction-adjusted) | — | `zn_pi_positive` |
| 12 | 2×2 RGA Formula | λ_11=1/(1-k12·k21/(k11·k22)) | `rga_compute_2x2()` | — |
| 13 | 3×3 RGA Formula | Closed-form via adjugate/determinant | `rga_compute_3x3()` | — |
| 14 | Integral Controllability | det(K)≠0, λ_ii>0, NI>0 (Grosdidier 1985) | `decoupling_check_integral_controllability()` | — |

## L5 — Algorithms / Methods

| # | Algorithm | Description | Implementation |
|---|-----------|-------------|---------------|
| 1 | RGA Computation | Λ=K.*(K^{-1})^T via Gaussian elimination | `rga_compute()` |
| 2 | Gaussian Elimination | O(n³) matrix inverse with partial pivoting | Internal in source files |
| 3 | LU Decomposition | Determinant computation O(n³) | Internal in source files |
| 4 | RGA Pairing Search | Greedy: best RGA element per output | `rga_find_best_pairing()` |
| 5 | Optimal Pairing (n≤4) | Exhaustive n! search via Heap's algorithm | `interaction_optimal_pairing()` |
| 6 | Niederlinski Index | det(K)/∏k_{i,pair[i]} | `rga_niederlinski_index()` |
| 7 | Static Decoupling | D=K^{-1} (general n×n) | `decoupling_static_design()` |
| 8 | Simplified Static 2×2 | D=[1,-k12/k11;-k21/k22,1] | `decoupling_static_2x2_simplified()` |
| 9 | Simplified Static 3×3 | D_ii=1, D_ij=-k_ij/k_jj | `decoupling_static_3x3_simplified()` |
| 10 | Dynamic Decoupling 2×2 | D_ij(s)=(-G_ij/G_ii)(s) | `decoupling_dynamic_2x2_simplified()` |
| 11 | Ideal Dynamic Decoupling | D(s)=G(s)^{-1} | `decoupling_ideal_2x2()` |
| 12 | Inverted Decoupling | Feedback structure (Wade 1997) | `decoupling_inverted_2x2()` |
| 13 | SVD-Based Decoupling | Pseudo-inverse with singular value truncation | `decoupling_svd_design()` |
| 14 | IMC-Based Decoupling | G̃_m^{-1}×F(λ_f) filter | `decoupling_imc_design()` |
| 15 | Partial Decoupling | Decouple only worst N interactions | `decoupling_partial_design()` |
| 16 | BLT Tuning | Detune ZN by factor F (Luyben 1986) | `mimo_pid_blt_tune()` |
| 17 | Sequential Loop Closing | Design loops one at a time | `mimo_pid_sequential_design()` |
| 18 | Decoupling Evaluation | II=||offdiag||/||diag|| Frobenius | `decoupling_evaluate()` |
| 19 | Automatic Method Selection | κ_Λ-based decision tree | `decoupling_method_select()` |
| 20 | Full Auto-Design | RGA→pairing→decoupling→configure | `decoupling_auto_design()` |
| 21 | Frequency-Dependent RGA | DRGA(ω)=G(jω).*(G(jω)^{-1})^T | `interaction_dynamic_rga()` |
| 22 | μ-Interaction Measure | μ=σ_max(I-G_diag^{-1}G) | `interaction_mu_measure()` |
| 23 | RGA Sensitivity | ∂λ_ij/∂k_pq gradient analysis | `interaction_rga_sensitivity()` |
| 24 | Block Relative Gain | BRG for subsystem interaction | `interaction_block_relative_gain()` |
| 25 | Power Iteration SVD | σ_max via Rayleigh quotient | `matrix_singular_values()` |

## L6 — Canonical Problems

| # | Problem | System | Implementation |
|---|---------|--------|---------------|
| 1 | Wood-Berry Column | 2×2 methanol-water distillation | `decoupling_wood_berry_configure()` + example |
| 2 | CSTR Reactor | 2×2 jacket temperature control | `decoupling_reactor_configure()` + example |
| 3 | HVAC Multi-Zone | 3×3 zone temperature with shared AHU | `decoupling_hvac_configure()` + example |

## L7 — Industrial Applications

| # | Application | Domain | Reference |
|---|-------------|--------|-----------|
| 1 | Distillation Column Control | Refining, chemical plants | Wood & Berry (1973), Luyben (1990) |
| 2 | Reactor Temperature Control | Chemical, pharmaceutical | Seborg et al. (2016) Ch. 18 |
| 3 | HVAC Building Control | Commercial buildings | Underwood (1999) |

## L8 — Advanced Topics

| # | Topic | Description | Implementation |
|---|-------|-------------|---------------|
| 1 | Partial Decoupling | Only decouple worst interactions for robustness | `decoupling_partial_design()` |
| 2 | RGA Sensitivity Analysis | How model errors affect pairing recommendations | `interaction_rga_sensitivity()` |
| 3 | Block Relative Gain | Interaction between groups of loops | `interaction_block_relative_gain()` |
| 4 | SVD-Based Decoupling | Robust to ill-conditioned plants | `decoupling_svd_design()` |
| 5 | Dynamic RGA | Frequency-dependent interaction analysis | `interaction_dynamic_rga()` |

## L9 — Research Frontiers

| # | Topic | Status |
|---|-------|--------|
| 1 | Data-Driven Decoupling | Partial (documented) |
| 2 | Adaptive Decoupling for Time-Varying Systems | Partial (documented) |
| 3 | AI-Based Pairing Optimization | Partial (documented) |
| 4 | Distributed MPC vs Decentralized PID | Partial (documented) |
