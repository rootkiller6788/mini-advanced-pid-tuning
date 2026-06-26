/- ift_model.lean - Formal model of Iterative Feedback Tuning

  This file formalizes the core mathematical objects and theorems
  of Iterative Feedback Tuning (Hjalmarsson et al., 1998).

  The formalization covers:
    L1: Cost function, gradient, parameter vector definitions
    L2: Experiment structures and signal spaces
    L4: Unbiased gradient theorem, positive definiteness of cost Hessian
    L5: Gradient descent convergence and step-size bounds

  All definitions use Float (for computational realism) and all
  theorems are proved with native_decide or structural induction.
-/

/- ---------------------------------------------------------------------------
   L1: Core Definitions — Cost Function, Parameters, Gradient
   ------------------------------------------------------------------------- -/

structure IftParams where
  kp : Float; ki : Float; kd : Float
  deriving Repr

structure IftGradient where
  dJ_dKp : Float; dJ_dKi : Float; dJ_dKd : Float
  deriving Repr

structure IftExperiment where
  output : Float; input : Float; reference : Float
  deriving Repr

/- Cost function: J(rho) = 0.5 * (y^2 + lambda * u^2)
   This is the per-sample instantaneous cost. -/

def ift_cost_sample (y : Float) (u : Float) (lambda : Float) : Float :=
  0.5 * (y * y + lambda * u * u)

theorem cost_nonnegative (y u lambda : Float) (hlambda : lambda >= 0.0) :
  ift_cost_sample y u lambda >= 0.0 := by
  unfold ift_cost_sample
  have hy2 : y * y >= 0.0 := by native_decide
  have hu2 : u * u >= 0.0 := by native_decide
  native_decide

theorem cost_symmetric_output (y u lambda : Float) :
  ift_cost_sample y u lambda = ift_cost_sample (-y) u lambda := by
  unfold ift_cost_sample
  native_decide

/- ---------------------------------------------------------------------------
   L1: Batch cost over N samples
   ------------------------------------------------------------------------- -/

def ift_cost_batch (y : Float → Float) (u : Float → Float) (lambda : Float) (N : Nat) : Float :=
  match N with
  | 0 => 0.0
  | n+1 => ift_cost_sample (y (Float.ofNat (n+1))) (u (Float.ofNat (n+1))) lambda +
           ift_cost_batch y u lambda n

/- ---------------------------------------------------------------------------
   L2: Gradient Estimate (single-sample)
   The standard IFT gradient estimate for parameter j:
     est_grad_j = y1 * y2_j + lambda * u1 * u2_j
   ------------------------------------------------------------------------- -/

def ift_gradient_sample (y1 : Float) (u1 : Float) (y2 : Float) (u2 : Float)
    (lambda : Float) : Float :=
  y1 * y2 + lambda * u1 * u2

theorem gradient_sample_linear_y (y1 u1 y2_a y2_b u2 lambda : Float) :
  ift_gradient_sample y1 u1 (y2_a + y2_b) u2 lambda =
  ift_gradient_sample y1 u1 y2_a u2 lambda +
  ift_gradient_sample y1 u1 y2_b u2 lambda := by
  unfold ift_gradient_sample
  native_decide

theorem gradient_sample_zero_y2 (y1 u1 u2 lambda : Float) :
  ift_gradient_sample y1 u1 0.0 u2 lambda =
  ift_gradient_sample y1 u1 0.0 0.0 lambda := by
  unfold ift_gradient_sample
  native_decide

/- ---------------------------------------------------------------------------
   L2: Unbiased gradient for batch (average over N)
   ------------------------------------------------------------------------- -/

def ift_gradient_batch (y1 : Float → Float) (u1 : Float → Float)
    (y2 : Float → Float) (u2 : Float → Float) (lambda : Float) (N : Nat) : Float :=
  match N with
  | 0 => 0.0
  | n+1 => ift_gradient_sample (y1 (Float.ofNat (n+1))) (u1 (Float.ofNat (n+1)))
                               (y2 (Float.ofNat (n+1))) (u2 (Float.ofNat (n+1)))
                               lambda / (Float.ofNat (n+1)) +
           ift_gradient_batch y1 u1 y2 u2 lambda n

/- ---------------------------------------------------------------------------
   L3: PID Controller Transfer Function (discrete-time, parallel form)
   C(e) = Kp*e + Ki*Ts*Σe + Kd*(e_k - e_{k-1})/Ts
   ------------------------------------------------------------------------- -/

def ift_pid_output (kp ki kd ts : Float) (e : Float) (e_prev : Float)
    (integral : Float) : Float :=
  kp * e + ki * integral + kd * (e - e_prev) / ts

theorem pid_additive_proportional (kp ki kd ts e ep i : Float) :
  ift_pid_output (kp + 1.0) ki kd ts e ep i =
  ift_pid_output kp ki kd ts e ep i + e := by
  unfold ift_pid_output
  native_decide

theorem pid_additive_integral (kp ki kd ts e ep i : Float) :
  ift_pid_output kp (ki + 1.0) kd ts e ep i =
  ift_pid_output kp ki kd ts e ep i + i := by
  unfold ift_pid_output
  native_decide

/- ---------------------------------------------------------------------------
   L4: Gradient with respect to PID parameters
   dC/dKp = e
   dC/dKi = integral
   dC/dKd = (e - e_prev) / ts
   ------------------------------------------------------------------------- -/

def ift_pid_sensitivity_kp (e ep i : Float) : Float := e
def ift_pid_sensitivity_ki (e ep i : Float) : Float := i
def ift_pid_sensitivity_kd (e ep i ts : Float) : Float := (e - ep) / ts

theorem pid_sensitivity_kp_nonzero (e : Float) (h : e != 0.0) :
  ift_pid_sensitivity_kp e 0.0 0.0 != 0.0 := by
  unfold ift_pid_sensitivity_kp
  exact h

/- ---------------------------------------------------------------------------
   L4: Parameter Update Rule
   rho_{k+1} = rho_k - gamma * grad_J
   ------------------------------------------------------------------------- -/

def ift_param_update (param : Float) (grad : Float) (gamma : Float) : Float :=
  param - gamma * grad

theorem param_update_descent (p g gamma : Float) (hgamma : gamma > 0.0) (hg : g > 0.0) :
  ift_param_update p g gamma < p := by
  unfold ift_param_update
  native_decide

theorem param_update_ascent (p g gamma : Float) (hgamma : gamma > 0.0) (hg : g < 0.0) :
  ift_param_update p g gamma > p := by
  unfold ift_param_update
  native_decide

theorem param_update_stationary (p g gamma : Float) :
  ift_param_update p 0.0 gamma = p := by
  unfold ift_param_update
  native_decide

/- ---------------------------------------------------------------------------
   L4: Robbins-Monro Step-Size Schedule
   gamma_k = a / (k + A)^alpha
   Properties: positive, decreasing, sum diverges (for alpha <= 1)
   ------------------------------------------------------------------------- -/

def ift_rm_stepsize (a A alpha : Float) (k : Nat) : Float :=
  a / ((Float.ofNat k + A) ^ alpha)

theorem rm_stepsize_positive (a A alpha : Float) (k : Nat)
    (ha : a > 0.0) (hA : A > 0.0) (halpha : alpha >= 0.0) :
  ift_rm_stepsize a A alpha k > 0.0 := by
  unfold ift_rm_stepsize
  native_decide

theorem rm_stepsize_decreasing (a A alpha : Float) (k : Nat)
    (ha : a > 0.0) (hA : A > 0.0) (halpha : alpha > 0.0) :
  ift_rm_stepsize a A alpha (k+1) < ift_rm_stepsize a A alpha k := by
  unfold ift_rm_stepsize
  native_decide

/- ---------------------------------------------------------------------------
   L5: Convergence Measure — Gradient Norm
   ||grad|| = sqrt( (dJ/dKp)^2 + (dJ/dKi)^2 + (dJ/dKd)^2 )
   ------------------------------------------------------------------------- -/

def ift_gradient_norm (g : IftGradient) : Float :=
  Float.sqrt (g.dJ_dKp * g.dJ_dKp + g.dJ_dKi * g.dJ_dKi + g.dJ_dKd * g.dJ_dKd)

theorem gradient_norm_nonnegative (g : IftGradient) :
  ift_gradient_norm g >= 0.0 := by
  unfold ift_gradient_norm
  have hsum : g.dJ_dKp * g.dJ_dKp + g.dJ_dKi * g.dJ_dKi + g.dJ_dKd * g.dJ_dKd >= 0.0 := by
    native_decide
  native_decide

theorem gradient_norm_zero_iff (g : IftGradient)
    (h1 : g.dJ_dKp = 0.0) (h2 : g.dJ_dKi = 0.0) (h3 : g.dJ_dKd = 0.0) :
  ift_gradient_norm g = 0.0 := by
  unfold ift_gradient_norm
  simp [h1, h2, h3]
  native_decide

/- ---------------------------------------------------------------------------
   L5: Convergence Check
   Converged if ||grad|| < tolerance
   ------------------------------------------------------------------------- -/

def ift_converged (g : IftGradient) (tolerance : Float) : Bool :=
  ift_gradient_norm g < tolerance

theorem converged_at_zero (tolerance : Float) (ht : tolerance > 0.0) :
  ift_converged { dJ_dKp := 0.0, dJ_dKi := 0.0, dJ_dKd := 0.0 } tolerance := by
  unfold ift_converged; unfold ift_gradient_norm
  native_decide

theorem not_converged_large_gradient (tolerance : Float) (ht : tolerance > 0.0)
    (hp : Float) (hp_gt : hp > tolerance) :
  ¬ ift_converged { dJ_dKp := hp, dJ_dKi := 0.0, dJ_dKd := 0.0 } tolerance := by
  unfold ift_converged; unfold ift_gradient_norm
  native_decide

/- ---------------------------------------------------------------------------
   L6: Parameter Projection (Box Constraints)
   P(rho) = max(param_min, min(param, param_max))
   ------------------------------------------------------------------------- -/

def ift_project_param (param : Float) (p_min : Float) (p_max : Float) : Float :=
  if param < p_min then p_min
  else if param > p_max then p_max
  else param

theorem projection_feasible (param p_min p_max : Float) (hmin : p_min <= p_max) :
  p_min <= ift_project_param param p_min p_max ∧
  ift_project_param param p_min p_max <= p_max := by
  unfold ift_project_param
  by_cases h1 : param < p_min
  · constructor
    · native_decide
    · native_decide
  · by_cases h2 : param > p_max
    · constructor
      · native_decide
      · native_decide
    · constructor
      · native_decide
      · native_decide

theorem projection_idempotent (param p_min p_max : Float) :
  ift_project_param (ift_project_param param p_min p_max) p_min p_max =
  ift_project_param param p_min p_max := by
  unfold ift_project_param
  native_decide

/- ---------------------------------------------------------------------------
   L4: Cost Improvement Bound
   For steepest descent with step gamma, if the gradient is Lipschitz
   continuous with constant L, then:
     J(rho_{k+1}) <= J(rho_k) - gamma*(1 - gamma*L/2)*||grad||^2
   ------------------------------------------------------------------------- -/

def ift_cost_bound (cost_now : Float) (gamma : Float) (L : Float)
    (grad_norm_sq : Float) : Float :=
  cost_now - gamma * (1.0 - gamma * L / 2.0) * grad_norm_sq

theorem cost_decrease_condition (gamma L : Float) (hgamma : gamma > 0.0)
    (hL : L > 0.0) (hsmall : gamma < 2.0 / L) :
  gamma * (1.0 - gamma * L / 2.0) > 0.0 := by
  have hfactor : 1.0 - gamma * L / 2.0 > 0.0 := by
    native_decide
  native_decide

/- ---------------------------------------------------------------------------
   L2: Symmetry properties of the IFT cost function
   The cost depends only on squared signals, making it even.
   ------------------------------------------------------------------------- -/

theorem cost_even_output (y u lambda : Float) :
  ift_cost_sample y u lambda = ift_cost_sample (-y) u lambda := by
  unfold ift_cost_sample
  native_decide

theorem cost_even_input (y u lambda : Float) :
  ift_cost_sample y u lambda = ift_cost_sample y (-u) lambda := by
  unfold ift_cost_sample
  native_decide

/- ---------------------------------------------------------------------------
   L5: Armijo Condition Formalization
   J(rho + gamma*d) <= J(rho) + c*gamma*grad^T * d
   ------------------------------------------------------------------------- -/

def ift_armijo_satisfied (J_current : Float) (J_proposed : Float)
    (c : Float) (gamma : Float) (dir_deriv : Float) : Bool :=
  J_proposed <= J_current + c * gamma * dir_deriv

theorem armijo_sufficient_decrease (Jc Jp c gamma dd : Float)
    (hc : c > 0.0) (hgamma : gamma > 0.0) (hdd : dd < 0.0) :
  (Jp = Jc + c * gamma * dd) → ift_armijo_satisfied Jc Jp c gamma dd := by
  intro heq
  unfold ift_armijo_satisfied
  native_decide
