# Knowledge Graph — mini-internal-model-control-imc

Complete knowledge coverage map per SKILL.md nine-level framework.

---

## L1: Core Definitions

| # | Term | Symbol/Formula | Type | Location |
|---|------|---------------|------|----------|
| 1.1 | FOPDT Model | G(s) = K·exp(−θs)/(τs+1) | `imc_fopdt_model_t` | `imc_core.h:10` |
| 1.2 | SOPDT Model | G(s) = K·exp(−θs)/[(τ₁s+1)(τ₂s+1)] or K·exp(−θs)/(τ²s²+2ζτs+1) | `imc_sopdt_model_t` | `imc_core.h:11` |
| 1.3 | General Transfer Function | G(s) = K·Π(s+zᵢ)/Π(s+pⱼ)·exp(−θs) | `imc_tf_model_t` | `imc_core.h:12` |
| 1.4 | State-Space Model | ẋ=Ax+Bu, y=Cx+Du | `imc_ss_model_t` | `imc_core.h:13` |
| 1.5 | Discrete Model | G(z) = z⁻ᵈ·B(z)/A(z) | `imc_discrete_model_t` | `imc_core.h:14` |
| 1.6 | IMC Factorization | P(s) = P₊(s)·P₋(s) | `imc_factor_type_t` | `imc_core.h:15` |
| 1.7 | IMC Filter | F(s) = 1/(λs+1)ⁿ | `imc_filter_type_t` | `imc_core.h:16` |
| 1.8 | IMC Controller | Q(s) = P₋⁻¹(s)·F(s) | `imc_controller_t` | `imc_core.h:17` |
| 1.9 | Equivalent Feedback | C(s) = Q/(1−P·Q) | `imc_controller_t.C_equivalent` | `imc_core.h:17` |
| 1.10 | Sensitivity | S(s) = 1/(1+P·C) = 1−P₊·F | `imc_closed_loop_t` | `imc_core.h:18` |
| 1.11 | Complementary Sensitivity | T(s) = P·C/(1+P·C) = P₊·F | `imc_closed_loop_t` | `imc_core.h:18` |
| 1.12 | Performance Metrics | IAE, ISE, ITAE, ITSE, TV, Ms, Mt | `imc_performance_t` | `imc_core.h:19` |
| 1.13 | Uncertainty Types | Output/input multiplicative, additive, inverse, coprime, structured | `imc_uncertainty_type_t` | `imc_core.h:20` |
| 1.14 | Lambda Rules | Rivera, Chien-Fruehauf, Skogestad, Horn, Lee, Optimal, Robust | `imc_lambda_rule_t` | `imc_core.h:25` |
| 1.15 | PID Parameters | Kc, Ti, Td, N (derivative filter) | `imc_pid_params_t` | `imc_core.h:27` |
| 1.16 | MIMO Model | G(s) ∈ ℂ^{p×m} | `imc_mimo_model_t` | `imc_core.h:95` |
| 1.17 | Adaptive IMC State | RLS estimator + controller + lambda bounds | `imc_adaptive_ctrl_t` | `imc_core.h:104` |
| 1.18 | Anti-Windup | Saturation limits + tracking gain | `imc_anti_windup_t` | `imc_core.h:108` |
| 1.19 | Gain-Scheduled IMC | Multiple controllers + interpolation | `imc_gain_scheduled_t` | `imc_core.h:126` |
| 1.20 | PID State | Velocity/position form + integral tracking | `imc_pid_state_t` | `imc_core.h:119` |

## L2: Core Concepts

| # | Concept | Principle | Implementation |
|---|---------|-----------|----------------|
| 2.1 | Internal Model Principle | Perfect control if model=P and Q=P⁻¹ | `imc_design_fopdt()` |
| 2.2 | Factorization | Separate invertible (min-phase) from non-invertible (delay+RHP zeros) | `imc_factorize()` |
| 2.3 | Filter Design | Make Q proper + provide robustness | `imc_filter_standard()` |
| 2.4 | Equivalent Classical Feedback | IMC ↔ PID equivalence via Pade | `imc_pid_fopdt_tune()` |
| 2.5 | Two-Degree-of-Freedom | Setpoint tracking vs disturbance rejection | IMC structure + `imc_lambda_select()` |
| 2.6 | Nominal Stability | Closed-loop stable if Q and P stable | `imc_compute_closed_loop()` |
| 2.7 | Robust Stability | ‖W_m·T‖_∞ < 1 | `imc_check_robust_stability()` |
| 2.8 | Robust Performance | ‖|W_p·S|+|W_m·T|‖_∞ < 1 | `imc_check_robust_performance()` |
| 2.9 | Lambda Trade-off | λ small → fast/aggressive, λ large → slow/robust | `imc_lambda_select()` |
| 2.10 | Dead-Time Compensation | P₊ carries all delay, P₋ is delay-free | `imc_factorize()` |

## L3: Engineering Structures

| # | Structure | Description | Implementation |
|---|-----------|-------------|----------------|
| 3.1 | IMC Block Diagram | r → Q → P → y, with internal model P̃ | Architecture in `imc_discrete_step()` |
| 3.2 | All-Pass Factorization | P₊ = exp(−θs)·Π(s−aᵢ)/(s+aᵢ) for RHP zeros | `imc_factorize(IMC_FACTOR_ALLPASS)` |
| 3.3 | Pade Approximation | exp(−θs) ≈ Nₙ(θs)/Nₙ(−θs) | `imc_pade_approx()` |
| 3.4 | Blaschke Product | B(s) = (a−s)/(a+s) for RHP zero at s=a | `imc_blaschke_product()` |
| 3.5 | ZOH Discretization | G(z) = (1−z⁻¹)·Z{L⁻¹[G(s)/s]} | `imc_discretize_fopdt()`, `imc_discretize_zoh()` |
| 3.6 | Tustin/Bilinear Discretization | s → (2/Ts)·(z−1)/(z+1) | `imc_discretize_tustin()` |
| 3.7 | Velocity PID Form | Δu = Kc·[Δe + (Ts/Ti)·e + (Td/Ts)·Δ²e] | `imc_pid_step()` (velocity mode) |
| 3.8 | Position PID Form | u = Kc·[e + (1/Ti)·∫e + Td·de/dt] | `imc_pid_step()` (position mode) |
| 3.9 | Skogestad Half-Rule | Model reduction to FOPDT | `imc_skogestad_half_rule()` |
| 3.10 | Design State Machine | Step-by-step IMC design workflow | `imc_design_step_t` enum |
| 3.11 | H2-Optimal Filter Structure | Numerator from delay Taylor expansion | `imc_filter_h2_optimal()` |
| 3.12 | Lead-Lag Filter | F(s) = (αλs+1)/(λs+1)ⁿ | `imc_filter_lead_lag()` |

## L4: Engineering Laws / Theorems

| # | Theorem/Law | Formula | Status | Implementation |
|---|------------|---------|--------|----------------|
| 4.1 | Rivera IMC-PID Equivalence | Kc=(τ+θ/2)/[K(λ+θ/2)], Ti=τ+θ/2 | Complete | `imc_pid_fopdt_tune()` |
| 4.2 | Skogestad SIMC PI Rule | Kc=τ/[K(τ_c+θ)], Ti=min(τ,4(τ_c+θ)) | Complete | `imc_simc_pi_tune()` |
| 4.3 | Skogestad SIMC PID Rule | +Td=τ₂ | Complete | `imc_simc_pid_tune()` |
| 4.4 | Morari Robust Stability | ‖W_m·T‖_∞ < 1 ⇒ RS | Complete | `imc_check_robust_stability()` |
| 4.5 | Doyle Robust Performance | ‖|W_p·S|+|W_m·T|‖_∞ < 1 ⇒ RP | Complete | `imc_check_robust_performance()` |
| 4.6 | IMC Gain Margin | GM = π(λ+θ/2)/θ | Complete | `imc_gain_margin_fopdt()` |
| 4.7 | IMC Phase Margin | PM = 3π/4 − θ/λ | Complete | `imc_phase_margin_fopdt()` |
| 4.8 | Nominal Complementary Sensitivity | |T(jω)| = 1/(1+(ωλ)²)^{n/2} | Complete | `imc_complementary_sensitivity_bound()` |
| 4.9 | H∞ Norm Definition | ‖G‖_∞ = sup_ω |G(jω)| | Complete | `imc_tf_hinf_norm()` |
| 4.10 | H2 Norm Definition | ‖G‖₂² = (1/2π)·∫|G(jω)|² dω | Complete | `imc_tf_h2_norm()` |
| 4.11 | Skogestad Half-Rule | τ₁=τ₁+τ₂/2, θ=θ+τ₂/2+Σ_{i≥3}τᵢ | Complete | `imc_skogestad_half_rule()` |
| 4.12 | Mu Lower Bound | μ(M) ≥ ρ(MQ) for Q∈Q | Complete | `imc_mu_lower_bound()` |
| 4.13 | Filter Bandwidth | ω_bw = (1/λ)·√(2^{1/n}−1) | Complete | `imc_filter_bandwidth()` |
| 4.14 | Erlang Step Response | h_n(t) = 1−e^{−t/λ}·Σₖ₌₀^{n−1}(t/λ)ᵏ/k! | Complete | `imc_filter_step_response()` |
| 4.15 | FOPDT Ultimate Gain | Solved via bisection on ω | Complete | `imc_fopdt_ultimate()` |

## L5: Algorithms / Methods

| # | Algorithm | Complexity | Reference | Implementation |
|---|-----------|------------|-----------|----------------|
| 5.1 | IMC Design (FOPDT) | O(1) | Rivera et al. (1986) | `imc_design_fopdt()` |
| 5.2 | IMC Design (SOPDT) | O(1) | Morari & Zafiriou (1989) | `imc_design_sopdt()` |
| 5.3 | IMC Design (Integrating) | O(1) | Chien & Fruehauf (1990) | `imc_design_integrating()` |
| 5.4 | IMC Design (Integrating+FO) | O(1) | Horn et al. (1996) | `imc_design_integrating_fo()` |
| 5.5 | IMC Design (Unstable) | O(1) | Morari & Zafiriou (1989) | `imc_design_unstable_fo()` |
| 5.6 | IMC Design (General TF) | O(np+nz) | Garcia & Morari (1985) | `imc_design_general()` |
| 5.7 | All-Pass Factorization | O(np+nz) | Morari & Zafiriou (1989) | `imc_factorize()` |
| 5.8 | Lambda Selection (7 rules) | O(1) each | Multiple | `imc_lambda_select()` |
| 5.9 | Lambda Optimization (GSS) | O(log(1/ε)) | Golden-section | `imc_lambda_optimize()` |
| 5.10 | PID Velocity Form Step | O(1) | IEC 61131-3 | `imc_pid_step()` |
| 5.11 | Standard Filter Design | O(n) | Morari & Zafiriou (1989) | `imc_filter_standard()` |
| 5.12 | H2-Optimal Filter Design | O(1) | Morari & Zafiriou (1989) | `imc_filter_h2_optimal()` |
| 5.13 | Robust Lambda (Bisection) | O(nω·log(1/ε)) | Robust control | `imc_filter_robust_lambda()` |
| 5.14 | ZOH Discretization (FOPDT) | O(1) | Digital control | `imc_discretize_fopdt()` |
| 5.15 | Tustin Discretization | O(np+nz) | Digital control | `imc_discretize_tustin()` |
| 5.16 | Discrete IMC Design | O(n) | Garcia & Morari (1985) | `imc_discrete_design()` |
| 5.17 | Discrete IMC Step | O(L) per sample | Real-time control | `imc_discrete_step()` |
| 5.18 | Two-Point Identification | O(1) | Seborg et al. (2016) | `imc_identify_two_point()` |
| 5.19 | Area Method ID | O(n) | Astrom & Hagglund (1995) | `imc_identify_area()` |
| 5.20 | Least-Squares ID | O(n·nθ) | System identification | `imc_identify_ls()` |
| 5.21 | Reaction Curve ID | O(n) | Ziegler-Nichols | `imc_identify_reaction_curve()` |
| 5.22 | Model Validation (R²) | O(n) | Statistics | `imc_validate_model()` |
| 5.23 | Uncertainty Weight Fitting | O(8·nω) | Skogestad (2005) | `imc_uncertainty_from_bounds()` |
| 5.24 | Robust Stability Check | O(nω) | Morari (1989) | `imc_check_robust_stability()` |
| 5.25 | Robust Performance Check | O(nω) | Doyle (1982) | `imc_check_robust_performance()` |
| 5.26 | μ Lower Bound (Power Iter) | O(k·n²) | Packard et al. (1988) | `imc_mu_lower_bound()` |
| 5.27 | Worst-Case ISE | O(n_samples) | Monte Carlo | `imc_worst_case_ise()` |
| 5.28 | Stability Region Grid | O(nλ·nratio) | Grid search | `imc_stability_region()` |
| 5.29 | MIMO IMC (Decentralized) | O(p·(np+nz)) | Garcia & Morari (1985) | `imc_mimo_design()` |
| 5.30 | Inner-Outer Factorization | O(n³) | Doyle (1984) | `imc_inner_outer_factorization()` |
| 5.31 | RLS Estimation | O(p²) per sample | Astrom & Wittenmark (1995) | `imc_rls_update()` |
| 5.32 | Adaptive IMC Step | O(L+p²) per sample | Astrom & Wittenmark (1995) | `imc_adaptive_step()` |
| 5.33 | Anti-Windup (Back-Calc) | O(1) | Astrom & Hagglund (1995) | `imc_anti_windup_apply()` |
| 5.34 | Gain-Scheduled Interpolation | O(log n) | Rugh & Shamma (2000) | `imc_gain_scheduled_select()` |

## L6: Canonical Problems

| # | Problem | Process Type | Solution | Example |
|---|---------|-------------|----------|---------|
| 6.1 | Lag-Dominant FOPDT Control | τ/θ > 5 | IMC-PID with λ=τ | `example_fopdt_tuning.c` |
| 6.2 | Balanced FOPDT Control | 1 < τ/θ < 5 | IMC-PID with λ=θ | `example_fopdt_tuning.c` |
| 6.3 | Delay-Dominant FOPDT Control | τ/θ < 1 | SIMC-PI with τ_c=θ | `example_simc_comparison.c` |
| 6.4 | Lambda Performance Trade-off | Any FOPDT | Sweep λ, measure IAE/ISE/GM/PM | `example_closed_loop.c` |
| 6.5 | Integrating Process (Level) | G=K·e^{-θs}/s | IMC with n=2 filter | `imc_design_integrating()` |
| 6.6 | Unstable Process (Reactor) | G=K·e^{-θs}/(τs−1) | Blaschke + IMC | `imc_design_unstable_fo()` |
| 6.7 | SOPDT Distillation Column | τ₁,τ₂ ≫ θ | IMC-PID with Td=τ₂ | `imc_pid_sopdt_tune()` |
| 6.8 | MIMO Decoupling | G(s) ∈ ℂ^{2×2} | Decentralized IMC | `imc_mimo_design()` |
| 6.9 | Time-Varying Process | Parameters drift | Adaptive IMC (RLS) | `imc_adaptive_step()` |
| 6.10 | Actuator Saturation | u ∈ [u_min, u_max] | Anti-windup IMC | `imc_anti_windup_apply()` |

## L7: Industrial Applications

| # | Application | Domain | IMC Role | Keywords |
|---|------------|--------|----------|----------|
| 7.1 | DC Motor Speed Control | Mechatronics | FOPDT model, IMC-PID tuning | DC motor |
| 7.2 | Distillation Column Composition | Process control | MIMO IMC, decoupling | Distillation |
| 7.3 | Reactor Temperature Control | Chemical | Unstable process IMC, Blaschke | Reactor, exothermic |
| 7.4 | pH Neutralization | Chemical | Gain-scheduled IMC (nonlinear gain) | pH, titration |
| 7.5 | Boiler Drum Level | Power | Integrating process IMC | Boiler, three-element |
| 7.6 | HVAC Temperature | Building | FOPDT IMC with robustness | HVAC, building |
| 7.7 | Flow Control Loop | General process | IMC-PID, lambda=tuning parameter | Flow, orifice |
| 7.8 | Boeing 747 Autopilot | Aerospace | Robust IMC, gain scheduling | Boeing, 747 |
| 7.9 | Toyota Engine Idle Speed | Automotive | Adaptive IMC, RLS | Toyota, engine |
| 7.10 | GPS Clock Synchronization | Navigation | Dead-time compensation | GPS, clock |

## L8: Advanced Topics

| # | Topic | Description | Implementation |
|---|-------|-------------|----------------|
| 8.1 | Adaptive IMC | Online model update via RLS, controller redesign | `imc_adaptive_step()` |
| 8.2 | MIMO IMC | Decentralized IMC for multivariable systems | `imc_mimo_design()` |
| 8.3 | Gain-Scheduled IMC | Multiple controllers interpolated by operating point | `imc_gain_scheduled_select()` |
| 8.4 | Anti-Windup IMC | Back-calculation saturation handling | `imc_anti_windup_apply()` |
| 8.5 | μ-Analysis (SSV) | Structured singular value for robust performance | `imc_mu_lower_bound()` |
| 8.6 | H2-Optimal IMC | Optimal filter for ISE minimization | `imc_filter_h2_optimal()` |
| 8.7 | H∞-Optimal Factorization | Minimize peak sensitivity | `imc_factorize(IMC_FACTOR_HINF_OPTIMAL)` |
| 8.8 | Inner-Outer Factorization | State-space coprime factorization | `imc_inner_outer_factorization()` |
| 8.9 | Robust Lambda Selection | Find λ satisfying ‖W_m·T‖_∞ < 1 | `imc_filter_robust_lambda()` |
| 8.10 | Monte Carlo Worst-Case ISE | Sample parameter space for worst-case | `imc_worst_case_ise()` |

## L9: Research Frontiers

| # | Topic | Status | Notes |
|---|-------|--------|-------|
| 9.1 | Nonlinear IMC | Documented | Structure based on feedback linearization + IMC, not fully implemented |
| 9.2 | AI Auto-Tuning (λ) | Documented | Reinforcement learning for optimal λ selection, roadmap defined |
| 9.3 | Digital Twin IMC | Documented | Real-time model update from digital twin, co-simulation architecture |
| 9.4 | IT/OT Converged IMC | Documented | Cloud-based lambda optimization with edge deployment |
| 9.5 | Edge AI IMC Adaptation | Documented | Lightweight neural network for process gain prediction |
