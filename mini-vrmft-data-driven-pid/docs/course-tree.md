# Course Tree ¡ª mini-vrmft-data-driven-pid

## Prerequisites
- mini-pid-control-engineering (PID fundamentals, discrete PID)
- mini-industrial-measurement-actuator (sensors, FOPDT models)
- Linear Algebra (least squares, matrix operations)
- Probability & Statistics (variance, correlation, hypothesis testing)

## Dependencies


## Knowledge Flow
1. **PID parameterization** ¡ú Controller basis functions C_0, C_1, C_2
2. **Reference model** ¡ú Desired closed-loop behavior T_d(z)
3. **Virtual error** ¡ú e_L_bar(t) = L(z)*(T_d^{-1}(z)*y - y)
4. **Regression** ¡ú Phi matrix from filtered virtual error
5. **Least squares** ¡ú theta* = (Phi^T Phi)^{-1} Phi^T u
6. **PID conversion** ¡ú theta ¡ú Kp, Ki, Kd (parallel + ISA)

## Research Frontiers (L9)
- **Autonomous PID tuning**: Closed-loop VRFT with safety supervisor
- **IT/OT convergence**: OPC UA data source for VRFT
- **Edge AI**: Lightweight VRFT on embedded controllers
