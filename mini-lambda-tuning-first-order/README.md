# mini-lambda-tuning-first-order

## Lambda Tuning for First-Order Processes

Lambda tuning (Dahlin, 1968) is a model-based PID tuning method that
specifies the desired closed-loop time constant lambda. For first-order-plus-dead-time
(FOPDT) processes, the controller parameters are derived analytically.

---

## Module Status: COMPLETE ✅

- **L1 Definitions**: Complete (FOPDT model, lambda design, PID parameter forms, process types)
- **L2 Core Concepts**: Complete (feedback structure, anti-windup, bumpless transfer, 2DOF, setpoint weighting)
- **L3 Engineering Structures**: Complete (ISA/Parallel/Series PID forms, discrete position/incremental forms, DCS/PLC mappings)
- **L4 Engineering Laws**: Complete (Dahlin lambda formulas, Skogestad SIMC, CHR rules, stability margins)
- **L5 Algorithms**: Complete (lambda PI/PID, SIMC, IMC-based PID, identification: 63.2%, area, two-point, least-squares, moments, Ms bisection)
- **L6 Canonical Problems**: Complete (temperature loop, flow loop, level loop, pressure loop, method comparison)
- **L7 Industrial Applications**: Complete (Honeywell Experion PIDA, Emerson DeltaV PID, Siemens CONT_C, Rockwell PIDE, loop performance monitoring, stiction detection)
- **L8 Advanced Topics**: Complete (adaptive scheduling, integrating processes, cascade tuning, Monte Carlo robustness, sensitivity analysis)
- **L9 Research Frontiers**: Partial (documented, not implemented)

### Score: 17/18 (Complete)

---

## Core Definitions (L1)

| Term | Definition |
|------|-----------|
| FOPDT Model | G(s) = K * exp(-L*s) / (T*s + 1) |
| Lambda (lambda) | Desired closed-loop time constant [seconds] |
| lambda/L Ratio | Robustness indicator (>1.5 recommended) |
| ISA PID Form | C(s) = Kc * (1 + 1/(Ti*s) + Td*s) |
| Parallel PID Form | C(s) = Kp + Ki/s + Kd*s |
| Series PID Form | C(s) = Kc' * (1 + 1/(Ti'*s)) * (1 + Td'*s) |
| Self-Regulating Process | Reaches steady state after step input |
| Integrating Process | Ramps indefinitely without feedback |

## Core Theorems and Formulas (L4)

### Lambda Tuning PI (Dahlin, 1968)
```
Kc = T / (K * (lambda + L))
Ti = T
```

### Lambda Tuning PID (Dahlin, 1968)
```
Kc = (T + L/2) / (K * (lambda + L/2))
Ti = T + L/2
Td = (T * L) / (2*T + L)
```

### Skogestad SIMC PI (2003)
```
Kc = (1/K) * T / (tau_c + L)
Ti = min(T, 4*(tau_c + L))
```

### Stability Margins
```
Gain Margin:  GM = 1 / |L(j*w_pc)|
Phase Margin: PM = 180 + angle(L(j*w_gc))
Ms = max_omega |1/(1+L(j*omega))|
```

## Core Algorithms (L5)

1. **Lambda PI Tuning** - Closed-form computation of Kc, Ti from FOPDT + lambda
2. **Lambda PID Tuning** - Half-rule dead time apportionment for PID
3. **Skogestad SIMC** - IMC-based PI with integral time capping
4. **IMC-Based PID** - Internal Model Control with configurable filter order
5. **CHR Tuning** - Chien-Hrones-Reswick for comparison baseline
6. **Ms-Constrained Lambda** - Bisection search for lambda achieving target Ms
7. **63.2% Identification** - Tangent/slope method (Ziegler-Nichols)
8. **Area Method** - Integral-based FOPDT identification
9. **Two-Point Method** - 28.3%/63.2% response time method
10. **Least Squares Identification** - Separable LS optimization
11. **Method of Moments** - Harriott impulse response moment matching
12. **ISA PID Computation** - 2DOF with anti-windup (back-calculation)
13. **Parallel PID Computation** - Independent gains form
14. **Series PID Computation** - Cascade PI*PD implementation
15. **Discrete PID (Position)** - Pre-computed coefficient form
16. **Discrete PID (Incremental)** - Velocity form with inherent AW
17. **Dahlin Discrete Design** - z-domain lambda tuning
18. **Tustin Discretization** - Bilinear transform for PID

## Canonical Problems (L6)

1. **Temperature Loop** - Jacketed reactor (K=1.2, T=180s, L=30s)
2. **Flow Loop** - Fast flow control (K=1.5, T=5s, L=1s)
3. **Level Loop** - Averaging level control (K=0.8, T=300s, L=5s)
4. **Pressure Loop** - Gas pressure control (K=2.0, T=10s, L=2s)
5. **Method Comparison** - Lambda vs SIMC vs CHR on standard process

## Nine-School Curriculum Mapping

| School | Course | Coverage |
|--------|--------|----------|
| **MIT** | 6.302 Feedback Systems | Lambda tuning = IMC special case |
| **Stanford** | ENGR205 Process Control | FOPDT model + PID tuning |
| **Berkeley** | ME233 Advanced Control | Frequency domain analysis |
| **CMU** | 24-677 Adv Ctrl Systems | Robustness analysis (Ms, GM, PM) |
| **Georgia Tech** | ECE 6550 Nonlinear | Gain scheduling (L8) |
| **Purdue** | ME 575 Industrial Control | DCS/PLC PID configuration |
| **RWTH Aachen** | Industrial Control Systems | Siemens CONT_C, process identification |
| **Tsinghua** | Process Control Engineering | Temperature/flow/level canonical loops |
| **ISA/IEC** | ISA-88/95/101, IEC 61131-3 | ISA PID form, lambda tuning standards |

## File Structure

```
mini-lambda-tuning-first-order/
  Makefile              # make test passes all tests
  README.md             # This file
  include/
    lambda_tuning.h     # Core definitions, lambda formulas (629 lines)
    lambda_pid.h        # PID controller state and API (317 lines)
    lambda_identification.h  # FOPDT identification methods (412 lines)
    lambda_analysis.h   # Frequency response, stability, simulation (434 lines)
    lambda_discrete.h   # Discrete-time PID, Dahlin design (318 lines)
    lambda_industrial.h # DCS/PLC vendor mappings, loop monitoring (361 lines)
    lambda_simulation.h # Simulation utilities (54 lines)
  src/
    lambda_tuning.c     # Core lambda tuning implementation (848 lines)
    lambda_pid.c        # PID controller (ISA/Parallel/Series) (481 lines)
    lambda_identification.c  # 5 identification algorithms (885 lines)
    lambda_analysis.c   # Frequency analysis, simulation, Monte Carlo (888 lines)
    lambda_discrete.c   # Discrete PID, Dahlin, Tustin (489 lines)
    lambda_simulation.c # Process models, method comparison (379 lines)
    lambda_advanced.c   # Adaptive, integrating, cascade (424 lines)
    lambda_industrial.c # DCS config, loop monitoring, stiction (603 lines)
  tests/
    test_lambda_tuning.c  # 18 core tuning tests
    test_lambda_pid.c     # 15 PID controller tests
  examples/
    example_temperature_loop.c  # Temperature loop tuning
    example_flow_loop.c         # Flow loop tuning
    example_level_loop.c        # Level loop tuning
    example_compare_methods.c   # Method comparison
  docs/
    knowledge-graph.md
    coverage-report.md
    gap-report.md
    course-alignment.md
    course-tree.md
```

## Build and Test

```bash
make          # Build library, tests, and examples
make test     # Run all tests (33 tests, all passing)
make examples # Build example programs
make clean    # Remove build artifacts
```

## References

1. Dahlin, E.B. (1968) "Designing and Tuning Digital Controllers", Instruments and Control Systems, 41(6), pp. 77-83.
2. Skogestad, S. (2003) "Simple Analytic Rules for Model Reduction and PID Controller Tuning", J. Process Control, 13, 291-309.
3. Astrom, K.J. and Hagglund, T. (1995) "PID Controllers: Theory, Design, and Tuning", ISA.
4. Morari, M. and Zafiriou, E. (1989) "Robust Process Control", Prentice Hall.
5. Seborg, D.E., Edgar, T.F., Mellichamp, D.A. (2016) "Process Dynamics and Control", 4th ed., Wiley.
6. Chien, K.L., Hrones, J.A., Reswick, J.B. (1952) "On the Automatic Control of Generalized Passive Systems", Trans. ASME, 74, pp. 175-185.
