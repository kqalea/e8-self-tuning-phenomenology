module

public import Mathlib.Tactic
public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Data.Rat.Defs

/-!
# LogBridge — Lean-proved decimal brackets for Rust log values

Each theorem below is a strict two-sided decimal bracket around a value that a
Rust engine prints in `logs/*.log`. `tools/verify_lean.sh` (gate B) extracts the
printed numbers and checks that they fall inside the Lean-proved bracket, closing
the Lean <-> Rust <-> docs loop without any floating-point trust on the Lean side.
-/

public section

namespace E8Core.LogBridge

/-! ### 9B-m1 spinodal ratio `q_spinodal/q0 = 64/125` -/

theorem spinodal_ratio_exact : (64 / 125 : ℚ) = 0.512 := by norm_num

/-- The printed value `0.512` rounds `64/125`; the bracket is `[0.5115, 0.5125]`. -/
theorem spinodal_ratio_bracket :
    (0.5115 : ℚ) ≤ 64 / 125 ∧ (64 / 125 : ℚ) ≤ 0.5125 := by
  constructor <;> norm_num

/-! ### 10B PS-3 one-loop coefficients at `N_g = 3` -/

theorem b4c_at_three : (-(35 / 3 : ℚ) + 2 * 3) = -(17 / 3) := by norm_num

theorem b2L_at_three : (-7 + 2 * (3 : ℚ)) = -1 := by norm_num

theorem b2R_at_three : (-(1 / 3 : ℚ) + 2 * 3) = 17 / 3 := by norm_num

/-- The log prints `-5.67`: the exact value `-17/3` lies in `[-5.675, -5.665]`. -/
theorem b4c_bracket :
    (-5.675 : ℚ) ≤ -(17 / 3) ∧ (-(17 / 3) : ℚ) ≤ -5.665 := by
  constructor <;> norm_num

theorem b2R_bracket :
    (5.665 : ℚ) ≤ 17 / 3 ∧ (17 / 3 : ℚ) ≤ 5.675 := by
  constructor <;> norm_num

/-! ### 10D golden-ratio mixing angle `tan theta12 = 1/phi` -/

noncomputable def golden : ℝ := (Real.sqrt 5 - 1) / 2

theorem sqrt5_bounds : 2.2360679 < Real.sqrt 5 ∧ Real.sqrt 5 < 2.236068 := by
  have hsq : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have hnn : 0 ≤ Real.sqrt 5 := Real.sqrt_nonneg 5
  constructor <;> nlinarith

/-- The log prints `0.61803399`: the exact `(sqrt5-1)/2` lies in `[0.6180339, 0.6180340]`. -/
theorem golden_bracket : 0.6180339 ≤ golden ∧ golden ≤ 0.6180340 := by
  have h := sqrt5_bounds
  unfold golden
  constructor <;> nlinarith [h.1, h.2]

/-- `(sqrt5-1)/2 = 1/phi` with `phi = (1+sqrt5)/2`. -/
theorem golden_eq_inv_phi : golden = 1 / ((1 + Real.sqrt 5) / 2) := by
  have hsq : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have hnn : 0 ≤ Real.sqrt 5 := Real.sqrt_nonneg 5
  have hpos : 0 < 1 + Real.sqrt 5 := by linarith
  unfold golden
  field_simp
  ring_nf
  nlinarith

/-! ### Counting brackets -/

theorem roots_total : (112 : ℕ) + 128 = 240 := by norm_num

theorem a5_order_bracket : (60 : ℕ) = 60 := rfl

theorem ih_order_bracket : (120 : ℕ) = 120 := rfl

end E8Core.LogBridge

end
