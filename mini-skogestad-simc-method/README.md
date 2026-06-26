# mini-skogestad-simc-method

> **Skogestad SIMC (Simple Internal Model Control) PID Tuning Method**

## Module Status: COMPLETE

- L1 Definitions: Complete
- L2 Core Concepts: Complete
- L3 Engineering Structures: Complete
- L4 Engineering Laws: Complete
- L5 Algorithms/Methods: Complete
- L6 Canonical Problems: Complete
- L7 Industrial Applications: Complete
- L8 Advanced Topics: Complete
- L9 Research Frontiers: Partial

Line count: >5700 lines (include/ + src/)

## Core Definitions

| Structure | Description |
|-----------|-------------|
| simc_fopdt_t | First-Order Plus Dead Time model |
| simc_sopdt_t | Second-Order Plus Dead Time model |
| simc_integ_t | Integrating process model |
| simc_pid_params_t | PID controller parameters |
| simc_tuning_spec_t | SIMC tuning specification |

## SIMC Tuning Rules

### FOPDT PI:
```
Kc   = tau / (k * (tau_c + theta))
tauI = min(tau, 4 * (tau_c + theta))
```

### FOPDT PID (lag-dominant):
```
Kc   = tau / (k * (tau_c + theta))
tauI = tau
tauD = theta / 2
```

### Integrating PI:
```
Kc   = 1 / (k_prime * (tau_c + theta))
tauI = 4 * (tau_c + theta)
```

## tau_c Selection

| tau_c | Ms | Characteristic |
|-------|-----|----------------|
| theta | 1.6-1.7 | Default tight |
| 1.5*theta | 1.4 | Moderate |
| 3.0*theta | 1.2-1.3 | Smooth/robust |

## Classic Problems (L6)

1. Level Control: Surge tank integrating process
2. Temperature Control: Heat exchanger lag-dominant PID
3. Flow Control: Fast flow loop with 2-DOF weighting

## Building

```
make          # Build library + tests
make test     # Run test suite
make examples # Build examples
make clean    # Clean
```

## References

1. Skogestad, S. (2003). JPC, 13(4), 291-309.
2. Skogestad & Grimholt (2012). PID Control in the Third Millennium.
3. Astrom & Hagglund (2006). Advanced PID Control. ISA.
4. Rivera, Morari, Skogestad (1986). I&EC Proc Des Dev, 25(1).
5. Seborg, Edgar, Mellichamp (2016). Process Dynamics and Control.
6. Myke King (2016). Process Control: A Practical Approach.
