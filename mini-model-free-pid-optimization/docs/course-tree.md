# Course Tree — mini-model-free-pid-optimization

## Prerequisites (Dependencies on other modules)

```
mini-pid-control-engineering (Module 1)
  ├── PID parameters (Kp, Ki, Kd)
  ├── Parallel form PID equation
  ├── Anti-windup concepts
  └── Step response analysis
        ↓
mini-model-free-pid-optimization (Module 2.5)
  ├── [REQUIRES] PID fundamentals from Module 1
  ├── [REQUIRES] Basic optimization concepts
  ├── [EXTENDS] Adds model-free optimization methods
  └── [PROVIDES] → mini-advanced-process-control (Module 12)
                     mini-industrial-mpc (Module 13)
                     mini-industrial-ai-control-fusion (Module 18)
```

## Knowledge Dependency Tree Within This Module

```
L1 Definitions
  ├── PID params, bounds, performance indices
  └── L2 Core Concepts
        ├── Objective function
        ├── Gradient-free optimization
        └── L3 Engineering Structures
              ├── Simplex (NM)
              ├── GP + Cholesky (BO)
              ├── Gain sequences (SPSA)
              ├── Cooling schedules (SA)
              ├── Swarm topology (PSO)
              └── L4 Engineering Laws
                    ├── NM convergence theory
                    ├── SPSA convergence conditions
                    ├── SA logarithmic guarantee
                    ├── PSO constriction factor
                    └── L5 Algorithms (complete implementations)
                          └── L6 Canonical Problems
                                ├── DC motor control
                                ├── Temperature control
                                └── Flow control

L7 Industrial Applications (parallel to L6)
  └── Uses L5 algorithms on L6 problems

L8 Advanced Topics (orthogonal)
  ├── Stochastic theory
  ├── Adaptive step size
  └── Swarm diversity

L9 Research Frontiers (leaf)
  └── Edge AI auto-tuning
```

## Course Mapping Flow

```
MIT 6.302 ──→ L1 (performance indices) ──→ L4 (convergence)
Stanford ──→ L2 (BO surrogate) ──→ L5 (BO implementation)
Berkeley ──→ L5 (SPSA, PSO) ──→ L6 (applications)
CMU ──────→ L3 (structures) ──→ L4 (proofs) ──→ L5 (NM, PS)
GaTech ───→ L4 (SA theory) ──→ L5 (SA implementation)
Purdue ───→ L6 (industrial problems) ──→ L7 (applications)
RWTH ─────→ L7 (German industrial context)
Tsinghua ─→ L5 (PSO) ──→ L8 (swarm diversity)
ISA/IEC ──→ L1 (standard parameterization)
```
