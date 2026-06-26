# Course Alignment ¡ª mini-vrmft-data-driven-pid

## MIT
- **6.302 Feedback Systems**: PID control theory, stability margins
- **2.171 Digital Control**: Discrete PID, sampling effects
- Alignment: vrmft_pid_velocity_update(), vrmft_compute_margins()

## Stanford
- **ENGR205 Process Control**: Model-free tuning, data-driven methods
- **EE392 Industrial AI**: VRFT as data-driven optimization
- Alignment: vrmft_tune(), vrmft_monte_carlo()

## Berkeley
- **ME233 Advanced Control**: System identification, least squares
- **EE C128 Mechatronics**: DC motor control example
- Alignment: vrmft_solve_ls(), example_dc_motor.c

## CMU
- **24-677 Adv Ctrl Systems**: Instrumental variables, closed-loop ID
- Alignment: vrmft_iv_tune(), vrmft_closed_loop_*()

## Georgia Tech
- **ECE 6550 Nonlinear Control**: Adaptive control foundations
- Alignment: vrmft_recursive_update(), vrmft_iterative_tune()

## Purdue
- **ECE 602 Lumped Systems**: FOPDT modeling, process identification
- **ME 575 Industrial Control**: PID tuning, anti-windup
- Alignment: vrmft_dataset_synthetic_fopdt(), anti-windup PID

## RWTH Aachen
- **Industrial Control Systems**: PLC-based PID, data-driven methods
- Alignment: ISA form PID, CSV data import

## Tsinghua
- **Process Control Engineering**: Temperature, chemical reactor control
- Alignment: example_temperature.c, FOPDT benchmark

## ISA/IEC Standards
- **ISA-5.1**: Instrumentation symbols (PID forms)
- **IEC 61131-3**: PLC programming (velocity form PID)
- Alignment: VRMFTISAPIDParams, VRMFTPIDState
