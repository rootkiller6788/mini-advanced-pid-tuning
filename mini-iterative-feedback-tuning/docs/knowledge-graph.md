# Knowledge Graph — mini-iterative-feedback-tuning

## L1: Definitions

| # | Term | Definition | Code Location |
|---|------|-----------|---------------|
| 1 | **IFT** | Iterative Feedback Tuning — data-driven controller optimization using closed-loop experiments | `ift_core.h` |
| 2 | **Cost Function J(rho)** | J = 1/(2N) Σ(y_t² + λ·u_t²) — quadratic tracking error + control penalty | `ift_core.h:L75` |
| 3 | **Parameter Vector rho** | rho = [Kp, Ki, Kd] — controller parameters to be optimized | `ift_core.h:L160` |
| 4 | **Gradient dJ/drho** | Vector of partial derivatives of J w.r.t. each parameter | `ift_core.h:L168` |
| 5 | **Unbiased Gradient Estimate** | est_grad that satisfies E[est_grad] = true_grad | `ift_gradient.h:L38` |
| 6 | **Step-size gamma** | Learning rate for gradient descent update: rho_{k+1} = rho_k - γ·grad | `ift_convergence.h:L47` |
| 7 | **Normal Experiment** | Standard closed-loop test with reference r(t) → records y^(1)(t), u^(1)(t) | `ift_experiment.h:L35` |
| 8 | **Gradient Experiment** | Special test with filtered reference → records y^(2)(t), u^(2)(t) | `ift_experiment.h:L43` |
| 9 | **PID Controller (Parallel)** | C(s) = Kp + Ki/s + Kd·s — standard industrial PID form | `ift_controller.h:L56` |
| 10 | **Convergence** | Stationary point satisfying ||grad_J|| < tolerance | `ift_convergence.h:L48` |
| 11 | **Persistent Excitation** | Reference signal with sufficient spectral richness for identification | `ift_experiment.h:L92` |
| 12 | **Anti-Windup** | Integrator clamping via back-calculation when control saturates | `ift_controller.h:L127` |

## L2: Core Concepts

| # | Concept | Description | Code Location |
|---|---------|-------------|---------------|
| 1 | **Closed-Loop Experiment Design** | Two experiments per iteration: normal + gradient | `ift_experiment.c` |
| 2 | **Gradient Approximation** | est_grad_j = (1/N)·Σ[y^(1)·y^(2)_j + λ·u^(1)·u^(2)_j] | `ift_gradient.c:L55` |
| 3 | **Iterative Improvement** | rho_{k+1} = rho_k - γ_k·grad_J(rho_k) | `ift_convergence.c` |
| 4 | **Model-Free Optimization** | No plant model required — purely data-driven | `ift_core.h:L16` |
| 5 | **Sensitivity Filtering** | (1/C)·(dC/drho_j) filter for gradient reference generation | `ift_controller.c:L230` |
| 6 | **Cost Function Selection** | ISE, ITAE, ITSE, GMV, H2 cost variants | `ift_core.h:L81` |
| 7 | **Parameter Constraints** | Box constraints [rho_min, rho_max] with projection | `ift_convergence.c` |
| 8 | **Signal Statistics** | Mean, variance, min/max for experiment validation | `ift_experiment.c` |

## L3: Engineering Structures

| # | Structure | Description | Code Location |
|---|-----------|-------------|---------------|
| 1 | **ift_config_t** | Complete IFT configuration bundle | `ift_core.h:L200` |
| 2 | **ift_state_t** | Runtime state with experiment buffers and current parameters | `ift_core.h:L225` |
| 3 | **ift_result_t** | Final results with cost history and convergence info | `ift_core.h:L255` |
| 4 | **ift_pid_controller_t** | Discrete PID with pre-computed coefficients | `ift_controller.h:L145` |
| 5 | **ift_pid_state_t** | Per-sample PID state with anti-windup tracking | `ift_controller.h:L127` |
| 6 | **ift_experiment_t** | Experiment data container with statistics | `ift_experiment.h:L60` |
| 7 | **ift_gradient_t** | Gradient vector with norm | `ift_core.h:L168` |
| 8 | **ift_convergence_t** | Multi-criterion convergence monitor | `ift_core.h:L185` |
| 9 | **ift_spectrum_t** | Frequency spectrum for spectral analysis | `ift_frequency.h:L50` |
| 10 | **ift_frequency_config_t** | Frequency-domain IFT configuration | `ift_frequency.h:L60` |
| 11 | **ift_complex_t** | Complex number for FFT operations | `ift_frequency.h:L42` |
| 12 | **ift_generic_controller_t** | Generic linear parameterized controller | `ift_controller.h:L175` |

## L4: Engineering Laws / Theorems

| # | Theorem / Law | Statement | Code Location |
|---|---------------|-----------|---------------|
| 1 | **Unbiased Gradient Theorem (Hjalmarsson 1998)** | E[est_grad_J] = grad_J(rho) — the IFT gradient estimate is unbiased | `ift_gradient.h:L38` |
| 2 | **Gradient Consistency** | Var(est_grad) = O(1/N) — variance decays with experiment length | `ift_gradient.h:L50` |
| 3 | **Robbins-Monro Conditions** | Σγ_k = ∞, Σγ_k² < ∞ → convergence with probability 1 | `ift_convergence.h:L48` |
| 4 | **Gauss-Newton Hessian Approximation** | H_GN[j][k] = (1/N)·Σ[y^(2)_j·y^(2)_k + λ·u^(2)_j·u^(2)_k] | `ift_gradient.h:L155` |
| 5 | **Armijo Sufficient Decrease** | J(rho+γd) ≤ J(rho) + c·γ·∇Jᵀd with c∈(0,1) | `ift_convergence.h:L130` |
| 6 | **Parseval's Theorem for Frequency-Domain IFT** | Time-domain correlation ↔ frequency-domain cross-spectrum | `ift_frequency.h:L30` |
| 7 | **Barzilai-Borwein Step-size** | γ_k = ||s_{k-1}||² / (s_{k-1}ᵀ·y_{k-1}) | `ift_convergence.h:L160` |
| 8 | **Cramér-Rao Parameter Uncertainty** | Cov(rho*) ≈ (σ²/N)·H⁻¹ under Gaussian assumptions | `ift_convergence.h:L235` |
| 9 | **Nernst PID Sensitivity** | ∂C/∂Kp=1, ∂C/∂Ki=1/s, ∂C/∂Kd=s for parallel PID | `ift_controller.h:L45` |
| 10 | **Welch Spectral Variance Reduction** | Var(P_Welch) = Var(P_single) / K (K = number of segments) | `ift_frequency.h:L170` |

## L5: Algorithms / Methods

| # | Algorithm | Description | Code Location |
|---|-----------|-------------|---------------|
| 1 | **Basic IFT (Hjalmarsson 1998)** | 3-experiment IFT with unbiased gradient | `ift_core.c:ift_run_iteration` |
| 2 | **Extended IFT** | IFT with user pre-filters L_y, L_u for variance reduction | `ift_gradient.c:ift_estimate_gradient_extended` |
| 3 | **Normalized IFT** | Per-component variance normalization for ill-conditioned problems | `ift_gradient.c:ift_estimate_gradient_normalized` |
| 4 | **Frequency-Domain IFT** | Band-limited gradient with Butterworth filtering | `ift_gradient.c:ift_estimate_gradient_frequency` |
| 5 | **Full Frequency-Domain IFT** | Parseval-based gradient with spectral weighting | `ift_frequency.c:ift_estimate_gradient_frequency_domain` |
| 6 | **FFT (Cooley-Tukey)** | Radix-2 complex FFT for spectral analysis | `ift_frequency.c:ift_fft_real` |
| 7 | **Welch Periodogram** | Averaged periodogram for PSD estimation | `ift_frequency.c:ift_welch_periodogram` |
| 8 | **Magnitude-Squared Coherence** | C_xy(f) = |P_xy|²/(P_xx·P_yy) for signal quality | `ift_frequency.c:ift_coherence` |
| 9 | **Armijo Line Search** | Backtracking line search with sufficient decrease condition | `ift_convergence.c:ift_stepsize_armijo` |
| 10 | **Tustin/Bilinear PID Discretization** | s → 2/Ts·(z-1)/(z+1) for discrete PID | `ift_controller.c:ift_pid_init` |
| 11 | **Incremental PID Algorithm** | Velocity-form PID with anti-windup | `ift_controller.c:ift_pid_compute` |
| 12 | **Multi-Parameter OLS Gradient** | Multi-dimensional correlation for gradient | `ift_gradient.c:ift_estimate_gradient_basic` |
| 13 | **Cholesky Hessian Inversion** | L·Lᵀ decomposition for Newton-type updates | `ift_gradient.c:ift_hessian_invert_cholesky` |
| 14 | **PRBS Signal Generation** | Maximum-length LFSR for excitation | `ift_experiment.c:IFT_REF_PRBS` |
| 15 | **Multi-Sine with Schroeder Phase** | Crest-factor-optimized multi-sine | `ift_experiment.c:IFT_REF_SINE` |

## L6: Canonical Problems

| # | Problem | Description | Code Location |
|---|---------|-------------|---------------|
| 1 | **DC Motor Speed Control** | First-order + delay plant with IFT-tuned PID | `examples/example_dc_motor_ift.c` |
| 2 | **Temperature Control** | Second-order thermal process with PI tuning | `examples/example_temperature_ift.c` |
| 3 | **Level Control (Integrating)** | Tank level with integrator + lag, IFT-tuned PI | `examples/example_level_control_ift.c` |

## L7: Industrial Applications

| # | Application | Description | Code Location |
|---|-------------|-------------|---------------|
| 1 | **Motor Drive Tuning** | DC motor speed regulation — typical servo/motion control | `examples/example_dc_motor_ift.c` |
| 2 | **Process Temperature Control** | Furnace/heat exchanger with slow dynamics | `examples/example_temperature_ift.c` |
| 3 | **Tank Level Control** | Integrating process common in chemical/petrochem | `examples/example_level_control_ift.c` |

## L8: Advanced Topics

| # | Topic | Description | Code Location |
|---|-------|-------------|---------------|
| 1 | **Frequency-Domain IFT** | Spectral gradient with H-infinity weighting | `ift_frequency.h` / `ift_frequency.c` |
| 2 | **Welch Spectral Analysis** | Averaged periodogram for variance reduction | `ift_frequency.c:ift_welch_periodogram` |
| 3 | **Coherence-Based Data Quality** | Magnitude-squared coherence for gradient reliability | `ift_frequency.c:ift_coherence` |
| 4 | **Robustness Constraint** | Sensitivity peak Ms constraint enforcement | `ift_frequency.c:ift_constrain_robustness` |
| 5 | **Parameter Uncertainty Quantification** | Hessian-based confidence intervals | `ift_convergence.c:ift_parameter_uncertainty` |

## L9: Industry Frontiers

| # | Topic | Description |
|---|-------|-------------|
| 1 | **IT/OT Integration** | IFT as automated tuning service in industrial IoT platforms |
| 2 | **Reinforcement Learning + IFT** | Combining model-free RL exploration with IFT gradient efficiency |
| 3 | **Autonomous Operation (L4)** | Fully automated controller commissioning and maintenance |
| 4 | **Digital Twin Integration** | Using digital twin for IFT experiment rehearsal before plant execution |
