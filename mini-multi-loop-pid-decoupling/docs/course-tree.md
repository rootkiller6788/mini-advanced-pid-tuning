# Course Tree — Multi-Loop PID Decoupling

## Prerequisites

```
mini-pid-control-engineering (1.)
  ├── PID fundamentals (Kp, Ti, Td, ISA form)
  ├── Anti-windup (clamping, back-calculation)
  └── Setpoint weighting, derivative filtering
      │
      ▼
mini-multi-loop-pid-decoupling (2. this module)
  ├── RGA Analysis ── requires: linear algebra (matrix inverse, determinant)
  ├── Decoupling Design ── requires: PID foundations, transfer functions
  ├── MIMO PID Control ── requires: discrete-time PID, anti-windup
  └── Interaction Analysis ── requires: Nyquist, stability theory
      │
      ▼
mini-advanced-process-control-apc (12.)
  ├── Model Predictive Control (MIMO extension)
  ├── DMC/GPC for multivariable systems
  └── Decentralized vs centralized MPC
      │
      ▼
mini-industrial-mpc-implementation (13.)
  └── Industrial MPC (DMCplus, PACE, RMPCT)
```

## Internal Dependency Tree

```
decoupling_core.h/c (L1-L2)
  ├── relative_gain_array.h/c (L4-L5)
  │     └── depends on: matrix inverse (internal)
  ├── decoupling_matrix.h/c (L3-L5)
  │     └── depends on: matrix ops, inverse, determinant
  ├── mimo_pid_controller.h/c (L2-L5)
  │     └── depends on: decoupling_core, decoupling_matrix
  ├── interaction_analysis.h/c (L4-L5)
  │     └── depends on: decoupling_core, relative_gain_array
  └── decoupling_methods.h/c (L5-L7)
        └── depends on: all above modules

tests/test_mimo_decoupling.c
  └── depends on: all include files, all src files

examples/example_wood_berry.c ── depends on: all modules
examples/example_reactor.c     ── depends on: all modules
examples/example_hvac.c        ── depends on: all modules
```

## Knowledge Prerequisites by Topic

| To understand... | You need... |
|-----------------|-------------|
| RGA computation | Linear algebra: matrix inverse, determinant, Hadamard product |
| Niederlinski Index | Determinant, stability theory, integral action |
| Static decoupling | Matrix inversion, gain matrix |
| Dynamic decoupling | Transfer functions, FOPDT models, lead-lag filters |
| BLT tuning | Ziegler-Nichols tuning, frequency response |
| Sequential loop closing | Schur complement, effective transfer function |
| SVD decoupling | Singular value decomposition, pseudo-inverse |
| Condition number | Matrix norms, sensitivity analysis |
| μ-interaction measure | Structured singular value, small gain theorem |
| Integral controllability | Grosdidier-Morari-Holt conditions, Niederlinski Theorem |

## Course Sequence Recommendation

1. **Foundations**: SISO PID (module 1) → transfer functions → state space
2. **MIMO Analysis**: RGA → pairing → Niederlinski → condition number
3. **MIMO Design**: Static decoupling → dynamic decoupling → BLT tuning
4. **Advanced**: SVD decoupling → IMC decoupling → partial decoupling
5. **Applications**: Wood-Berry → Reactor → HVAC (increasing dimension)
