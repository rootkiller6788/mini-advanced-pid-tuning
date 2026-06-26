# Course Tree -- mini-relay-feedback-auto-tuning

## Prerequisites

```
mini-relay-feedback-auto-tuning
  |
  +-- [1. mini-pid-control-engineering] PID fundamentals
  |     +-- PID forms (parallel, series, ISA)
  |     +-- Integral windup
  |     +-- D-on-PV vs D-on-error
  |
  +-- [0. mini-industrial-measurement-actuator]
  |     +-- Process measurement noise characteristics
  |     +-- Actuator saturation limits
  |
  +-- Control Theory Fundamentals
        +-- Nyquist stability criterion
        +-- Describing function analysis
        +-- Fourier series
        +-- FOPDT/SOPDT process modeling
```

## Dependents (modules that build on this)

```
mini-relay-feedback-auto-tuning
  |
  +-- [3. mini-feedforward-cascade-ratio]
  |     +-- Feedforward from auto-tuned PID
  |     +-- Cascade outer loop auto-tuning
  |
  +-- [12. mini-advanced-process-control-apc]
  |     +-- IMC from relay-identified model
  |     +-- MPC model from relay experiment
  |
  +-- [18. mini-industrial-ai-control-fusion]
        +-- AI-enhanced auto-tuning
        +-- Reinforcement learning init from Ku/Pu
```