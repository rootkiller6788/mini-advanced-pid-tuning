# Course Tree — mini-internal-model-control-imc

## Prerequisite Dependency Graph

```
                      ┌──────────────────────────┐
                      │   IMC (Internal Model     │
                      │   Control)               │
                      │   ← This Module           │
                      └──────────┬───────────────┘
                                 │
          ┌──────────────────────┼──────────────────────┐
          │                      │                      │
    ┌─────▼─────┐         ┌──────▼──────┐        ┌─────▼─────┐
    │  Laplace   │         │ PID Control  │        │  Robust   │
    │  Transform │         │ Fundamentals │        │  Control  │
    └─────┬─────┘         └──────┬──────┘        │  (H∞/μ)  │
          │                      │                └─────┬─────┘
    ┌─────▼─────┐         ┌──────▼──────┐              │
    │ Complex   │         │  Classical  │              │
    │ Analysis  │         │  Feedback   │              │
    │ (e^jω,    │         │  (Bode,     │              │
    │  Blaschke)│         │   Nyquist)  │              │
    └───────────┘         └──────┬──────┘              │
                                 │                     │
                          ┌──────▼──────┐        ┌─────▼─────┐
                          │ System      │        │ Linear     │
                          │ Identification│     │ Algebra    │
                          │ (step tests)│        │ (SVD, μ)  │
                          └─────────────┘        └───────────┘
```

## Module-Internal Dependency Tree

```
imc_core.h ─────────────────────────────────────────────
│  Model types (FOPDT/SOPDT/TF/SS/discrete)
│  Factorization (allpass/H2/H∞)
│  Pade approximation, Blaschke product
│  H2/H∞ norm computation
│
├── imc_core.c ────────────────────────────────────────
│   └─ FOPDT/SOPDT step/freq/ultimate response
│      Skogestad half-rule, TF evaluation
│      Factorization, Pade approximation
│
├── imc_design.c ──────────────────────────────────────
│   └─ Depends on: imc_core (factorization)
│      IMC design: FOPDT, SOPDT, integrating,
│      integrating+FO, unstable FO, general TF
│      Closed-loop computation, margins, performance
│
├── imc_pid.c ─────────────────────────────────────────
│   └─ Depends on: imc_core, imc_design
│      IMC-PID tuning (Rivera), SIMC (Skogestad)
│      7 lambda selection rules
│      Lambda optimization (golden-section)
│      PID state machine (velocity/position)
│
├── imc_filter.c ─────────────────────────────────────
│   └─ Depends on: imc_core
│      Standard filter, H2-optimal filter
│      Lead-lag filter, robust lambda search
│      Filter frequency/step/impulse response
│
├── imc_discrete.c ───────────────────────────────────
│   └─ Depends on: imc_core
│      ZOH/Tustin discretization
│      Discrete IMC controller design and stepping
│
├── imc_process.c ────────────────────────────────────
│   └─ Depends on: imc_core
│      Process identification: two-point, area,
│      least-squares, reaction curve
│      Model validation (R²)
│
├── imc_robustness.c ─────────────────────────────────
│   └─ Depends on: imc_core, imc_design
│      Uncertainty weight from parametric bounds
│      Robust stability/performance checks
│      μ lower bound (power iteration)
│      Worst-case ISE, stability regions
│      GM/PM theorems
│
└── imc_advanced.c ───────────────────────────────────
    └─ Depends on: imc_core, imc_design, imc_discrete
       MIMO IMC design (decentralized)
       Inner-outer factorization (state-space)
       Adaptive IMC (RLS estimator)
       Anti-windup with back-calculation
       Gain-scheduled IMC with interpolation
```

## Upstream Dependencies (what this module needs)

| Dependency | Module | Knowledge Used |
|------------|--------|----------------|
| Laplace Transform | `1. mini-pid-control-engineering` | TF representation, s-domain analysis |
| PID Fundamentals | `1. mini-pid-control-engineering` | PID structure, Ziegler-Nichols, discrete PID |
| Classical Feedback | `1. mini-pid-control-engineering` | Bode plots, gain/phase margin, Nyquist |
| System Identification | `0. mini-industrial-measurement-actuator` | Step tests, reaction curve, least-squares |
| Complex Analysis | Mathematics prerequisite | exp(jω), Blaschke products, contour integration |
| Linear Algebra | Mathematics prerequisite | Matrix ops, SVD, eigenvalues for μ-analysis |

## Downstream Dependencies (what depends on this module)

| Consumer Module | How IMC Is Used |
|-----------------|-----------------|
| `3. mini-feedforward-cascade-ratio` | IMC-based feedforward design |
| `12. mini-advanced-process-control-apc` | IMC as baseline for APC comparison |
| `13. mini-industrial-mpc-implementation` | IMC as unconstrained MPC special case |
| `18. mini-industrial-ai-control-fusion` | IMC as baseline for AI tuning benchmarks |

## Learning Path

### Beginner Path
1. Understand FOPDT model → `imc_fopdt_step_response()`
2. Grasp IMC concept: Q = P_minus⁻¹·F → `imc_design_fopdt()`
3. Convert to PID: Rivera formula → `imc_pid_fopdt_tune()`
4. Tune lambda: trade-off understanding → `imc_lambda_select()`
5. Simulate closed-loop → `imc_simulate_performance()`

### Intermediate Path
6. Handle integrating/unstable processes → `imc_design_integrating()`, `imc_design_unstable_fo()`
7. Model reduction: Skogestad half-rule → `imc_skogestad_half_rule()`
8. Robustness analysis → `imc_check_robust_stability()`
9. Discrete implementation → `imc_discrete_step()`

### Advanced Path
10. MIMO IMC → `imc_mimo_design()`
11. Adaptive IMC with RLS → `imc_adaptive_step()`
12. μ-analysis for structured uncertainty → `imc_mu_lower_bound()`
13. Gain scheduling for nonlinear processes → `imc_gain_scheduled_select()`
