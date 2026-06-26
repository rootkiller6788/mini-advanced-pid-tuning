# Prerequisite Dependency Tree — mini-iterative-feedback-tuning

## Knowledge Dependencies

```
mini-iterative-feedback-tuning
│
├── mini-pid-structure-p-i-pi-pd-pid (L1-L2)
│   └── PID forms, parallel/series/ideal, controller parameterization
│
├── mini-ziegler-nichols-tuning (L4)
│   └── Classical PID tuning (provides initial parameters for IFT)
│
├── mini-pid-robustness-stability-margin (L4)
│   └── Ms/Mt sensitivity peaks, robustness constraints
│
├── mini-sampling-rate-discretization (L3)
│   └── Tustin/Euler discretization, z-transform
│
├── mini-field-tuning-practical-methods (L5)
│   └── Practical experiment design, PRBS excitation
│
├── mini-anti-windup-bumpless-transfer (L2-L3)
│   └── Back-calculation anti-windup, state management
│
└── mini-pid-performance-metrics (L2-L3)
    └── ISE/ITAE/IAE cost functions, control performance indices
```

## Mathematical Prerequisites

| Topic | Required For |
|-------|-------------|
| **Gradient descent** | Parameter update, convergence analysis |
| **Stochastic approximation** | Robbins-Monro schedule, convergence theory |
| **Discrete Fourier Transform** | Frequency-domain IFT, spectral analysis |
| **Matrix algebra (Cholesky)** | Hessian inversion, Newton-type methods |
| **Statistical estimation** | Unbiased gradient, variance estimation |
| **Linear systems theory** | Sensitivity functions, closed-loop analysis |

## Forward Dependencies (modules that depend on this)

```
mini-iterative-feedback-tuning
│
├── mini-model-free-pid-optimization (sibling module)
│   └── VRFT as alternative data-driven method
│
├── mini-vrmft-data-driven-pid (sibling module)
│   └── Virtual Reference Feedback Tuning
│
└── mini-industrial-ai-control-fusion (future L8 module)
    └── RL + IFT hybrid approaches
```
