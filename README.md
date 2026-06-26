# Mini Advanced PID Tuning

A collection of **from-scratch, zero-dependency C implementations** of advanced PID controller tuning and optimization methods. Each module maps to MIT and other top-tier university courses, bridging theory and practice by translating textbook algorithms into runnable C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|------------|--------|-------------|
| [mini-internal-model-control-imc](mini-internal-model-control-imc/) | Internal Model Control (IMC), FOPDT/SOPDT model factorization, H2/H-infinity filter design, lambda tuning rules, robustness analysis, equivalent PID transformation | MIT 2.171, Stanford ENGR205 |
| [mini-iterative-feedback-tuning](mini-iterative-feedback-tuning/) | Iterative Feedback Tuning (IFT), gradient estimation from closed-loop experiments, data-driven cost minimization, convergence analysis, frequency-domain criteria | MIT 6.302, Stanford ENGR205 |
| [mini-lambda-tuning-first-order](mini-lambda-tuning-first-order/) | Lambda tuning for first-order processes, ISA/Parallel/Series PID forms, anti-windup, bumpless transfer, 2DOF setpoint weighting, derivative filtering | MIT 2.171, Purdue ME575 |
| [mini-model-free-pid-optimization](mini-model-free-pid-optimization/) | Nelder-Mead simplex, pattern search, PSO, simulated annealing, Bayesian optimization — gradient-free PID parameter optimization | MIT 6.302, Stanford ENGR205, CMU 24-677 |
| [mini-multi-loop-pid-decoupling](mini-multi-loop-pid-decoupling/) | MIMO decoupling strategies, RGA analysis, Niederlinski theorem, static/dynamic decoupling, feedback/feedforward decoupling, singular value analysis | MIT 6.302, Stanford ENGR205 |
| [mini-relay-feedback-auto-tuning](mini-relay-feedback-auto-tuning/) | Astrom-Hagglund relay feedback method, limit cycle detection, describing function analysis, automatic PID switching, anti-windup, noise-robust identification | MIT 2.171, Stanford ENGR205 |
| [mini-skogestad-simc-method](mini-skogestad-simc-method/) | Skogestad SIMC tuning rules, FOPDT/SOPDT/integrating model handling, model reduction, robustness margins, method comparison | MIT 2.171, Stanford ENGR205, Purdue ME575 |
| [mini-vrmft-data-driven-pid](mini-vrmft-data-driven-pid/) | Virtual Reference Feedback Tuning (VRFT), one-shot data-driven PID design, instrumental variable prefiltering, recursive VRFT, validation | MIT 6.302, Stanford ENGR205 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `demos/`, `tests/`
- **Theory-to-code mapping** — every module includes `docs/` with course-alignment notes and knowledge-level annotations (L1-L6)
- **Practical demos** — closed-loop simulations, auto-tuning sequences, optimization benchmarks, and comparison studies

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-internal-model-control-imc
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-advanced-pid-tuning/
├── mini-internal-model-control-imc/   # IMC-based PID design with lambda tuning & robustness
├── mini-iterative-feedback-tuning/    # Data-driven IFT gradient optimization for PID
├── mini-lambda-tuning-first-order/    # Lambda tuning rules for first-order process models
├── mini-model-free-pid-optimization/  # Nelder-Mead, PSO, SA — gradient-free PID parameter search
├── mini-multi-loop-pid-decoupling/    # MIMO PID decoupling with RGA & Niederlinski methods
├── mini-relay-feedback-auto-tuning/   # Astrom-Hagglund relay auto-tuner with describing functions
├── mini-skogestad-simc-method/        # Skogestad SIMC analytical PID tuning rules
└── mini-vrmft-data-driven-pid/        # VRFT one-shot data-driven PID from I/O data
```

## License

MIT
