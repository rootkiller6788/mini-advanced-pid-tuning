# Course Alignment — mini-iterative-feedback-tuning

## 9-School Curriculum Mapping

| School | Course | Coverage | IFT Topics |
|--------|--------|----------|------------|
| **MIT** | 6.302 Feedback Systems | Gradient descent theory, convergence analysis | Robbins-Monro schedule, Armijo condition, Hessian approximation |
| **MIT** | 2.171 Digital Control | Discrete-time implementation | Tustin PID discretization, incremental algorithm, anti-windup |
| **Stanford** | ENGR205 Process Control | Data-driven optimization | Model-free IFT algorithm, closed-loop experiment design |
| **Stanford** | EE392 Industrial AI | ML-inspired optimization | Barzilai-Borwein step-size, bold driver heuristic |
| **Berkeley** | ME233 Advanced Control | Optimal control theory | Cost function design (ISE, ITAE, GMV, H2), gradient descent |
| **Berkeley** | EE C128 Mechatronics | Embedded implementation | Real-time PID, signal processing, FFT |
| **CMU** | 24-677 Adv Ctrl Systems | System identification | Persistent excitation, PRBS design, spectral analysis |
| **Georgia Tech** | ECE 6550 Nonlinear Control | Convergence theory | Robbins-Monro stochastic approximation, convergence rate estimation |
| **Georgia Tech** | AE 6530 Optimal Estimation | Statistical signal processing | Welch periodogram, coherence, variance estimation |
| **Purdue** | ME 575 Industrial Control | Process control practice | Temperature control, level control, motor drive tuning |
| **RWTH Aachen** | Industrial Control Systems | German automation standards | IEC 61131 PID structures, industrial experiment procedures |
| **Tsinghua** | Process Control Engineering | Chinese manufacturing | Integrating processes, industrial PID tuning practice |
| **ISA/IEC** | ISA-88/ISA-101/IEC 61131-3 | International standards | Standard PID forms, controller parameterization |

## Key Textbook Alignment

| Textbook | Author | Topics Covered |
|----------|--------|----------------|
| PID Controllers: Theory, Design, and Tuning | Åström & Hägglund (1995) | PID structures, discretization, anti-windup |
| Iterative Feedback Tuning (IEEE CSM 1998) | Hjalmarsson et al. | IFT algorithm, unbiased gradient, convergence |
| System Identification | Ljung (1999) | Experiment design, PRBS, persistent excitation |
| Model Predictive Control | Rawlings, Mayne, Diehl (2017) | Cost function design, gradient-based optimization |
| Numerical Optimization | Nocedal & Wright (2006) | Line search, trust region, Hessian approximation |

## Prerequisites

Students should have completed:
- Classical control (transfer functions, PID, stability margins)
- Basic optimization (gradient descent, convexity)
- Digital signal processing (sampling, z-transform, FFT)
- C programming (pointers, memory management, callbacks)
