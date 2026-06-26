/-
Formalization of Relay Feedback Auto-Tuning in Lean 4

Provides formal definitions and theorems for the relay feedback
auto-tuning method (Astrom-Hagglund 1984). Uses Rat for arithmetic.

Knowledge Coverage (L4 - Theorem Formalization):
  Theorem 1: Describing function gain Ku monotonicity
  Theorem 2: Limit cycle detection stability
  Theorem 3: PID parameters non-negativity
  Theorem 4: Ziegler-Nichols ratio invariant

References:
  Astrom and Hagglund, Automatica, 1984.
  Astrom and Hagglund, PID Controllers, 2nd Ed., ISA, 1995.
-/

-- Theorem 1: Describing Function Gain Formula
-- Ku = 4d/(pi*a), simplified to rational form: Ku = (4*d)/a
-- The theorem: Ku decreases as a increases (for fixed d > 0)

def ultimateGain (d : Rat) (a : Rat) : Rat :=
  if a = 0 then 0 else (4 * d) / (a)

theorem ku_inverse_amplitude {d a1 a2 : Rat} (hd : d > 0)
    (ha : a1 > a2) (ha2 : a2 > 0) :
    ultimateGain d a1 < ultimateGain d a2 := by
  unfold ultimateGain
  have ha1pos : a1 > 0 := by linarith
  have h_div : (4 * d) / a1 < (4 * d) / a2 := by
    apply div_lt_div_right
    . exact ha1pos
    . nlinarith
  simpa

theorem ku_positive {d a : Rat} (hd : d > 0) (ha : a > 0) :
    ultimateGain d a > 0 := by
  unfold ultimateGain
  have h4d : 4 * d > 0 := by nlinarith
  apply div_pos
  . exact h4d
  . exact ha

-- Theorem 2: Oscillation Detection Condition
-- A stable limit cycle requires period convergence within epsilon

def periodConverged (P_prev P_curr epsilon : Rat) : Prop :=
  (P_prev > 0) /\ (P_curr > 0) /\
  (P_curr / P_prev - 1 < epsilon) /\ (1 - P_curr / P_prev < epsilon)

theorem period_converges_when_equal {P epsilon : Rat} (hP : P > 0)
    (heps : epsilon > 0) : periodConverged P P epsilon := by
  unfold periodConverged
  have hdiv : P / P = 1 := by
    field_simp [ne_of_gt hP]
  have hzero : P / P - 1 = 0 := by rw [hdiv]; ring
  have hlt1 : P / P - 1 < epsilon := by rw [hzero]; exact heps
  have hlt2 : 1 - P / P < epsilon := by rw [hdiv]; ring; exact heps
  exact And.intro hP (And.intro hP (And.intro hlt1 hlt2))

-- Theorem 3: PID Parameters Non-Negativity (Ziegler-Nichols)

def znKp (Ku : Rat) : Rat := (0.6 : Rat) * Ku
def znTi (Pu : Rat) : Rat := (0.5 : Rat) * Pu
def znTd (Pu : Rat) : Rat := (0.125 : Rat) * Pu

theorem zn_params_positive {Ku Pu : Rat} (hKu : Ku > 0) (hPu : Pu > 0) :
    znKp Ku > 0 /\ znTi Pu > 0 /\ znTd Pu > 0 := by
  have hKp : znKp Ku > 0 := by unfold znKp; nlinarith
  have hTi : znTi Pu > 0 := by unfold znTi; nlinarith
  have hTd : znTd Pu > 0 := by unfold znTd; nlinarith
  exact And.intro hKp (And.intro hTi hTd)

-- Theorem 4: Z-N Ratio Invariant
-- Kp * Td / Ti = 0.15 * Ku

theorem zn_ratio_invariant {Ku Pu : Rat} (hPu : Pu > 0) :
    znKp Ku * znTd Pu / znTi Pu = (0.15 : Rat) * Ku := by
  unfold znKp znTi znTd
  field_simp [ne_of_gt hPu]
  ring

-- L7: Auto-Tuner State Machine Safety Properties
-- Abort states must yield zero output; complete state implies not aborted

inductive AutotuneState where
  | idle | armed | relayOn | oscillationDetect | parameterEstimate
  | pidSwitch | bumplessTransfer | complete
  | abortTimeout | abortAmplitude | abortNonlinear | abortNoise
deriving Repr, DecidableEq

def isAbortState (s : AutotuneState) : Bool :=
  match s with
  | AutotuneState.abortTimeout => true
  | AutotuneState.abortAmplitude => true
  | AutotuneState.abortNonlinear => true
  | AutotuneState.abortNoise => true
  | _ => false

def relayOutputSafe (s : AutotuneState) (output : Rat) : Prop :=
  isAbortState s -> output = 0

theorem abort_safety {s : AutotuneState} {out : Rat}
    (h : isAbortState s = true) : relayOutputSafe s out -> out = 0 := by
  intro hsafe; apply hsafe; exact h

def isComplete (s : AutotuneState) : Bool :=
  s = AutotuneState.complete

theorem complete_implies_finished {s : AutotuneState}
    (h : isComplete s = true) : isAbortState s = false := by
  unfold isComplete isAbortState at *
  cases s <;> rfl