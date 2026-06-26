# Knowledge Graph - mini-vrmft-data-driven-pid

## L1: Definitions
| Entry | C Type | Description |
|-------|--------|-------------|
| PID parallel form | VRMFTPIDParams | u = Kp*e + Ki*integral(e) dt + Kd*de/dt |
| PID ISA form | VRMFTISAPIDParams | u = Kc*(e + (1/Ti)*integral(e) dt + Td*de/dt) |
| PID state | VRMFTPIDState | Velocity-form PID history |
| I/O Dataset | VRMFTDataset | {u(t), y(t)} from one experiment |
| Virtual Reference | VRMFTVirtualRef | r_v(t) = C^{-1}*u(t) + y(t) |
| VRFT Config | VRMFTConfig | Tuning specification |
| VRFT Result | VRMFTResult | Optimized PID + statistics |
| Diagnosis | VRMFTDiagnosis | Covariance, R^2, AIC |
| Discrete TF | VRMFTDiscreteTF | H(z) = B(z)/A(z) |
| Continuous TF | VRMFTContinuousTF | H(s) = num(s)/den(s) |
| Butterworth Filter | VRMFTButterworth2 | 2nd-order Butterworth |
| State-Space Filter | VRMFTStateSpaceFilter | Controllable canonical form |
| IV Method | VRMFTIVMethod | Enum: repeated/aux/delay/optimal |
| IV Aux Model | VRMFTIVAuxModel | Auxiliary model for IV generation |
| IV Result | VRMFTIVResult | IV estimate + diagnostics |
| CV Config | VRMFTCVConfig | K-fold cross-validation config |
| CV Fold | VRMFTCVFold | Per-fold training + validation |
| CV Result | VRMFTCVResult | Aggregated CV statistics |
| Monte Carlo Config | VRMFTMonteCarloConfig | MC simulation params |
| MC Result | VRMFTMonteCarloResult | Distribution of estimates |
| RLS State | VRMFTRLSState | Recursive least squares state |
| Recursive Config | VRMFTRecursiveConfig | R-VRFT configuration |
| Recursive Tracker | VRMFTRecursiveTracker | Online PID tracker |
| Iterative Result | VRMFTIterativeResult | Batch-to-batch refinement |

**Status: Complete** (24 independent struct/enum definitions >=5 required)

## L2: Core Concepts
| Concept | Implementation |
|---------|---------------|
| Model-free tuning | vrmft_tune() |
| Virtual reference signal | vrmft_compute_virtual_reference() |
| One-shot experiment | vrmft_tune() processes single dataset |
| Bias-variance tradeoff | L-filter + IV methods |
| Pre-filter design | vrmft_filter_design_L(), _C(), _optimal() |
| Closed-loop identification | vrmft_closed_loop_*() functions |
| Cross-validation | vrmft_cross_validate() |
| Uncertainty quantification | vrmft_monte_carlo(), vrmft_bootstrap_ci() |
| Anti-windup | vrmft_pid_velocity_update_antiwindup() |
| Derivative-on-measurement | vrmft_pid_velocity_update_dom() |
| Bumpless transfer | Velocity-form PID |
| Persistently exciting input | PRBS generation |
| Instrument relevance | vrmft_iv_relevance_check() |
| Over-identification test | vrmft_iv_sargan_test() |
| Change detection | vrmft_detect_change() |
| Outlier detection | vrmft_detect_outliers() |
| Residual whiteness testing | vrmft_residual_acf(), vrmft_ljung_box_test() |
| Sensitivity & complementary sens. | vrmft_sensitivity_functions() |
| Controller fragility | vrmft_controller_fragility() |
| Performance benchmarking | vrmft_harris_index() |

**Status: Complete** (20 core concepts with implementations)

## L3: Engineering Structures
| Structure | Implementation |
|-----------|---------------|
| Discrete PID velocity form | vrmft_pid_velocity_update() |
| PID incremental algorithm | 3 variants: standard, PI-D, anti-windup |
| Direct-Form I filter | vrmft_filter_apply() |
| State-space filter | vrmft_filter_to_state_space(), _step_ss() |
| Bilinear transform | vrmft_filter_bilinear() |
| Butterworth cascade | vrmft_filter_butterworth() orders 1-4 |
| Regression matrix | vrmft_build_regression() |
| 2x2/3x3 linear solvers | solve_2x2(), solve_3x3() |
| Normal equations | form_normal_equations() |
| Delay buffer (FOPDT) | Circular buffer in simulate_fopdt() |
| PRBS LFSR | 15-bit LFSR, polynomial x^15+x^14+1 |
| Levinson-Durbin recursion | vrmft_harris_index() AR model fitting |

**Status: Complete** (12 engineering structures)

## L4: Engineering Laws
| Law/Standard | Implementation |
|-------------|---------------|
| VRFT optimality (Campi 2002) | vrmft_tune() minimizes J(theta) |
| Least squares consistency | vrmft_solve_ls() with regularization |
| IV consistency (Soderstrom 1983) | vrmft_iv_tune() |
| Sargan over-identification test | vrmft_iv_sargan_test() |
| Bode stability margins | vrmft_compute_margins() |
| Tikhonov regularization | lambda parameter in vrmft_solve_ls() |
| CUSUM change detection | vrmft_detect_change() (Basseville 1993) |
| Bessel correction (unbiased var) | vrmft_variance() uses N-1 |
| Central limit theorem (MC) | vrmft_monte_carlo() |
| S + T = 1 identity (Bode) | vrmft_sensitivity_functions() |
| Ljung-Box portmanteau test | vrmft_ljung_box_test() (Ljung & Box 1978) |
| Durbin-Watson autocorrelation | vrmft_durbin_watson() (Durbin & Watson 1950) |
| Harris minimum variance benchmark | vrmft_harris_index() (Harris 1989) |
| Controller fragility analysis | vrmft_controller_fragility() (Keel & Bhattacharyya 1997) |

**Status: Complete** (14 laws/standards verified in code)

## L5: Algorithms/Methods
| Algorithm | Implementation |
|-----------|---------------|
| Basic VRFT | vrmft_tune() |
| Filtered VRFT | L-filter in compute_el_bar() |
| IV-VRFT | vrmft_iv_tune() |
| Auxiliary model IV | vrmft_iv_generate_aux_model() |
| Delayed input IV | vrmft_iv_generate_delayed_input() |
| Repeated experiment IV | vrmft_iv_generate_repeated() |
| Recursive VRFT (R-VRFT) | vrmft_recursive_update() |
| Iterative VRFT (I-VRFT) | vrmft_iterative_tune() |
| RLS with forgetting | vrmft_rls_update() |
| K-fold cross-validation | vrmft_cross_validate() |
| Monte Carlo simulation | vrmft_monte_carlo() |
| Bootstrap confidence intervals | vrmft_bootstrap_ci() |
| Butterworth design | vrmft_filter_butterworth() |
| Optimal pre-filter | vrmft_filter_design_optimal() |
| Step response evaluation | vrmft_evaluate_step_response() |
| PRBS generation | vrmft_prbs() |
| Gaussian noise (Box-Muller) | In vrmft_dataset_synthetic_fopdt() |
| Levinson-Durbin AR fitting | In vrmft_harris_index() |
| Residual ACF computation | vrmft_residual_acf() |
| Cross-correlation test | vrmft_cross_correlation_test() |

**Status: Complete** (20 algorithms implemented)

## L6: Canonical Problems
| Problem | Example/Solution |
|---------|-----------------|
| FOPDT PID tuning | example_fopdt.c |
| Temperature control | example_temperature.c |
| DC motor speed control | example_dc_motor.c |
| Closed-loop step response | vrmft_evaluate_step_response() |
| Stability margin analysis | vrmft_compute_margins() |
| Virtual reference computation | vrmft_compute_virtual_reference() |

**Status: Complete** (6 canonical problems solved)

## L7: Industrial Applications
| Application | File |
|------------|------|
| Temperature process | example_temperature.c (chemical reactor) |
| DC motor | example_dc_motor.c (servo/motion) |
| CSV data import | vrmft_dataset_load_csv() |

**Status: Partial+** (3 industrial application examples)

## L8: Advanced Topics
| Topic | Implementation |
|-------|---------------|
| Recursive VRFT (online) | src/vrmft_recursive.c |
| Iterative VRFT (batch-to-batch) | vrmft_iterative_tune() |
| Change detection (CUSUM) | vrmft_detect_change() |
| Closed-loop IV pre-filter | vrmft_closed_loop_prefilter() |
| Two-stage closed-loop VRFT | vrmft_closed_loop_two_stage() |
| Monte Carlo uncertainty | vrmft_monte_carlo() |
| Bootstrap non-parametric CI | vrmft_bootstrap_ci() |
| Performance benchmarking (Harris) | vrmft_harris_index() |
| Controller fragility analysis | vrmft_controller_fragility() |

**Status: Complete** (9 advanced topics)

## L9: Research Frontiers
| Topic | Status |
|-------|--------|
| Autonomous PID tuning | Documented in course-tree.md |
| IT/OT convergence for VRFT | Conceptual framework in README |
| Edge AI for industrial VRFT | Future work |

**Status: Partial** (documented, not fully implemented)
