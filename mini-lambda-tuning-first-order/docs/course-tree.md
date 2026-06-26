# Course Tree: Lambda Tuning for First-Order Processes

## Prerequisites (this module depends on)

### From mini-pid-control-engineering (Module 1)
- Basic PID controller structure
- FOPDT process model fundamentals
- PID parameter interpretation (Kc, Ti, Td)

### From mini-industrial-measurement-actuator (Module 0)
- Process variable measurement concepts
- Control valve characteristics
- Signal-to-noise considerations

## Internal Dependency Graph

```
L1 Definitions
  |-> L2 Core Concepts
       |-> L3 Engineering Structures
       |     |-> L5 Algorithms (PID forms)
       |     |-> L7 Industrial Applications (DCS config)
       |
       |-> L4 Engineering Laws
             |-> L5 Algorithms (tuning formulas)
                   |-> L6 Canonical Problems (loop-specific tuning)
                   |     |-> L7 Industrial Applications (commissioning)
                   |
                   |-> L8 Advanced Topics
                         |-> L9 Research Frontiers
```

## Postrequisites (modules that depend on this one)

### mini-feedforward-cascade-ratio (Module 3)
- Lambda tuning for cascade primary/secondary loops

### mini-advanced-process-control-apc (Module 12)
- Lambda tuning compared with MPC for FOPDT processes

### mini-industrial-mpc-implementation (Module 13)
- FOPDT model identification as prerequisite for MPC
- Lambda tuning as baseline for MPC performance comparison

### mini-safety-instrumented-system (Module 10)
- Lambda concepts for robust safety loop tuning
