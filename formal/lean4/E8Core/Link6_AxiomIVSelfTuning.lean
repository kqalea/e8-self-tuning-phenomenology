module

public import Mathlib.Tactic
public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Analysis.Calculus.Deriv.Pow
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Comp
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv

/-!
# Link 6 — Axiom IV: vacuum condensation and the Jordan/Einstein frame identity

Part 1: the self-bound zero-pressure condensation of 9B-m1 (v5), in exact real
arithmetic. Here `x = q^(1/3)`, the single-cell binding energy is
`e(x) = -A x + B x^2`, the effective vacuum energy is
`rho_vac(x) = x^4 (A - 2 B x)/3` and the compression modulus is
`chi_q^{-1}(x) = 2 x^4 (5 B x - 2 A)/9`.
-/

public section

namespace E8Core.Link6

/-- Effective vacuum energy density (zero-pressure Legendre transform). -/
noncomputable def rhoVac (A B x : ℝ) : ℝ := x ^ 4 * (A - 2 * B * x) / 3

/-- Single-cell binding energy. -/
def eVac (A B x : ℝ) : ℝ := -A * x + B * x ^ 2

/-- Compression modulus `chi_q^{-1}`. -/
noncomputable def chiInv (A B x : ℝ) : ℝ := 2 * x ^ 4 * (5 * B * x - 2 * A) / 9

/-- The zero-pressure equilibrium density implied by `rho_vac = 0`. -/
noncomputable def xZero (A B : ℝ) : ℝ := A / (2 * B)

/-- **Link 6, Theorem 6.1(1): exact-supersymmetry collapse.**
If `A <= 0` (in particular `N_F = N_B`, i.e. `A = 0`), then `rho_vac < 0` for all
`x > 0`: no positive-density zero-pressure equilibrium exists. -/
theorem rhoVac_neg_of_nonpos {A B x : ℝ} (hA : A ≤ 0) (hB : 0 < B) (hx : 0 < x) :
    rhoVac A B x < 0 := by
  unfold rhoVac
  have hx4 : 0 < x ^ 4 := by positivity
  have hlin : A - 2 * B * x < 0 := by nlinarith
  have h : x ^ 4 * (A - 2 * B * x) < 0 := mul_neg_of_pos_of_neg hx4 hlin
  linarith

/-- For `A > 0`, `rho_vac` vanishes exactly at `x0 = A/(2B)`. -/
theorem rhoVac_eq_zero_iff {A B x : ℝ} (hB : 0 < B) (hx : 0 < x) :
    rhoVac A B x = 0 ↔ x = xZero A B := by
  unfold rhoVac xZero
  have hx4 : 0 < x ^ 4 := by positivity
  constructor
  · intro h
    have h2 : A - 2 * B * x = 0 := by
      have h9 : (9:ℝ) ≠ 0 := by norm_num
      have h3 : x ^ 4 * (A - 2 * B * x) = 0 := by
        field_simp at h ⊢
        linarith
      exact (mul_eq_zero.1 h3).resolve_left (ne_of_gt hx4)
    field_simp
    linarith
  · intro h
    rw [h]
    field_simp
    ring

/-- **Link 6, Theorem 6.1(2): unique stable condensation.**
The zero-pressure point is unique; at it the binding energy is the global strict
minimum and the compression modulus is strictly positive. -/
theorem condensation_unique {A B : ℝ} (hA : 0 < A) (hB : 0 < B) :
    (∃! x0 : ℝ, 0 < x0 ∧ rhoVac A B x0 = 0) := by
  refine ⟨xZero A B, ⟨?_, ?_⟩, ?_⟩
  · unfold xZero; positivity
  · unfold rhoVac xZero
    field_simp
    ring
  · intro y hy
    have hypos : 0 < y := hy.1
    have hzero : rhoVac A B y = 0 := hy.2
    exact (rhoVac_eq_zero_iff (A := A) (B := B) (x := y) hB hypos).1 hzero

/-- The binding energy at the zero-pressure point. -/
theorem eVac_at_xZero {A B : ℝ} (hB : 0 < B) :
    eVac A B (xZero A B) = -(A ^ 2) / (4 * B) := by
  unfold eVac xZero
  field_simp
  ring

/-- **Link 6, Theorem 6.1(2): global strict minimum** at `x0 = A/(2B)`. -/
theorem eVac_strict_min {A B x : ℝ} (hB : 0 < B) (hx : x ≠ xZero A B) :
    eVac A B (xZero A B) < eVac A B x := by
  have hfac : eVac A B x - eVac A B (xZero A B) = B * (x - xZero A B) ^ 2 := by
    unfold eVac xZero
    field_simp
    ring
  have hsq : 0 < (x - xZero A B) ^ 2 := by
    have hne : x - xZero A B ≠ 0 := sub_ne_zero.2 hx
    positivity
  nlinarith [hfac, mul_pos hB hsq]

/-- **Link 6, Theorem 6.1(2): positive compression modulus at the condensate.** -/
theorem chiInv_at_xZero_pos {A B : ℝ} (hA : 0 < A) (hB : 0 < B) :
    0 < chiInv A B (xZero A B) := by
  unfold chiInv xZero
  have hx0 : 0 < A / (2 * B) := by positivity
  have h4 : 0 < (A / (2 * B)) ^ 4 := by positivity
  have hlin : 0 < 5 * B * (A / (2 * B)) - 2 * A := by
    field_simp
    ring_nf
    positivity
  have h : 0 < 2 * (A / (2 * B)) ^ 4 * (5 * B * (A / (2 * B)) - 2 * A) := by positivity
  linarith


/-- `sqrt 6 = 3 * sqrt (2/3)`. -/
theorem sqrt_six_eq : Real.sqrt 6 = 3 * Real.sqrt (2 / 3) := by
  have h : (6:ℝ) = 9 * (2/3) := by norm_num
  rw [h, Real.sqrt_mul (by norm_num : (0:ℝ) ≤ 9)]
  norm_num

/-- `2 / sqrt 6 = sqrt (2/3)`. -/
theorem two_div_sqrt_six : (2:ℝ) / Real.sqrt 6 = Real.sqrt (2 / 3) := by
  have hw : (Real.sqrt (2/3))^2 = 2/3 := Real.sq_sqrt (by norm_num)
  rw [sqrt_six_eq]
  field_simp
  nlinarith [hw]

/-- **Link 6, Theorem 6.1(3): spinodal line.**
`chi_q^{-1}(x) > 0` iff `x` is above `(4/5) x0`. -/
theorem chiInv_pos_iff {A B x : ℝ} (_hA : 0 < A) (hB : 0 < B) (hx : 0 < x) :
    0 < chiInv A B x ↔ (4 / 5) * xZero A B < x := by
  unfold chiInv xZero
  have hx4 : 0 < x ^ 4 := pow_pos hx 4
  constructor
  · intro h
    have hlin : 0 < 5 * B * x - 2 * A := by
      by_contra hc
      push Not at hc
      have hnonpos : 2 * x ^ 4 * (5 * B * x - 2 * A) / 9 ≤ 0 := by
        apply div_nonpos_of_nonpos_of_nonneg
        · nlinarith [hx4, hc]
        · norm_num
      linarith
    field_simp
    nlinarith
  · intro h
    have hlin : 0 < 5 * B * x - 2 * A := by
      field_simp at h
      nlinarith
    have hpos : 0 < 2 * x ^ 4 * (5 * B * x - 2 * A) := by positivity
    exact div_pos hpos (by norm_num)

/-- **Link 6, Theorem 6.1(3): spinodal line in `q` language**
`x > (4/5) x0` iff `x^3 > (64/125) x0^3`. -/
theorem spinodal_cube_iff {x x0 : ℝ} (_hx : 0 < x) (hx0 : 0 < x0) :
    (4 / 5) * x0 < x ↔ (64 / 125) * x0 ^ 3 < x ^ 3 := by
  have hy : 0 < (4/5) * x0 := by positivity
  have hfac : x ^ 3 - ((4/5) * x0) ^ 3 =
      (x - (4/5) * x0) * (x ^ 2 + x * ((4/5) * x0) + ((4/5) * x0) ^ 2) := by ring
  have hpos : 0 < x ^ 2 + x * ((4/5) * x0) + ((4/5) * x0) ^ 2 := by
    nlinarith [sq_nonneg (x + (4/5) * x0), sq_pos_of_pos hy, sq_pos_of_pos _hx]
  have hcube : ((4/5) * x0) ^ 3 = (64/125) * x0 ^ 3 := by ring
  constructor
  · intro h
    have h2 : 0 < x - (4/5) * x0 := by linarith
    have h3 : 0 < x ^ 3 - ((4/5) * x0) ^ 3 := by
      rw [hfac]
      exact mul_pos h2 hpos
    rw [hcube] at h3
    linarith
  · intro h
    have h3 : 0 < x ^ 3 - ((4/5) * x0) ^ 3 := by
      rw [hcube]
      linarith
    rw [hfac] at h3
    have h2 : 0 < x - (4/5) * x0 := by
      by_contra hc
      push Not at hc
      have : (x - (4/5) * x0) * (x ^ 2 + x * ((4/5) * x0) + ((4/5) * x0) ^ 2) ≤ 0 := by
        apply mul_nonpos_of_nonpos_of_nonneg hc (le_of_lt hpos)
      linarith
    linarith

/-- The conformal factor value `Omega(t) = exp(sigma(t)/sqrt 6)`. -/
noncomputable def omegaAt (σ : ℝ → ℝ) (t : ℝ) : ℝ := Real.exp (σ t / Real.sqrt 6)

/-- Auxiliary scalar identity behind the frame equivalence. -/
theorem bracket (Ht σd : ℝ) :
    3 * (Ht - σd / Real.sqrt 6) ^ 2 + 3 * Real.sqrt (2/3) * σd * (Ht - σd / Real.sqrt 6)
      = 3 * Ht ^ 2 - σd ^ 2 / 2 := by
  have h6 : Real.sqrt 6 ^ 2 = 6 := Real.sq_sqrt (by norm_num)
  have hw_eq : Real.sqrt (2/3) = Real.sqrt 6 / 3 := by rw [sqrt_six_eq]; ring
  have h63 : Real.sqrt 6 ^ 3 = 6 * Real.sqrt 6 := by
    rw [show (3:ℕ) = 2 + 1 by norm_num, pow_succ, h6]
  rw [hw_eq]
  field_simp
  ring_nf
  rw [h63, h6]
  ring

/-- **Link 6, Lemma 6.2a (HasDerivAt chain rule).**
With `Omega = exp(sigma/sqrt 6)`, `K = Omega^2` and `dt_E/dt_J = Omega`, the
Jordan-time derivative of `K` is exactly `sqrt(2/3) * Omega^3 * dsigma/dt_E`. -/
theorem frame_Kdot (σE σJ : ℝ → ℝ) (tE : ℝ → ℝ) (a t : ℝ)
    (hσJ : ∀ s, σJ s = σE (tE s))
    (htE : HasDerivAt tE (omegaAt σJ t) t)
    (hσE : HasDerivAt σE a (tE t)) :
    HasDerivAt (fun s => omegaAt σJ s ^ 2) (Real.sqrt (2/3) * (omegaAt σJ t) ^ 3 * a) t := by
  have hfun : σJ = fun s => σE (tE s) := funext hσJ
  rw [hfun] at htE ⊢
  have hσJ' : HasDerivAt (fun s => σE (tE s))
      (a * omegaAt (fun s => σE (tE s)) t) t := by
    have h := hσE.comp t htE
    simpa only [Function.comp_def] using h
  have hdiv : HasDerivAt (fun s => σE (tE s) / Real.sqrt 6)
      (a * omegaAt (fun s => σE (tE s)) t / Real.sqrt 6) t := hσJ'.div_const _
  have hexp : HasDerivAt (fun s => Real.exp (σE (tE s) / Real.sqrt 6))
      (Real.exp (σE (tE t) / Real.sqrt 6) * (a * omegaAt (fun s => σE (tE s)) t / Real.sqrt 6)) t :=
    hdiv.exp
  have hK := hexp.pow 2
  convert hK using 1
  · ext s
    simp [omegaAt]
  · simp only [omegaAt]
    rw [← two_div_sqrt_six]
    ring

/-- **Link 6, Theorem 6.2b (Jordan/Einstein Hamiltonian constraint identity).**
With `K = Omega^2`, `H_J = Omega (H - sigma_dot/sqrt 6)` and
`Kdot_J = sqrt(2/3) Omega^3 sigma_dot`, the two constraint expressions are equal. -/
theorem jordan_einstein_constraint {Ω Ht σd ρ : ℝ} (hΩ : Ω ≠ 0) :
    3 * Ω ^ 2 * (Ω * (Ht - σd / Real.sqrt 6)) ^ 2
        + 3 * (Ω * (Ht - σd / Real.sqrt 6)) * (Real.sqrt (2/3) * Ω ^ 3 * σd) - ρ
      = Ω ^ 4 * (3 * Ht ^ 2 - σd ^ 2 / 2 - ρ / Ω ^ 4) := by
  have hbr := bracket Ht σd
  have heq : 3 * Ω ^ 2 * (Ω * (Ht - σd / Real.sqrt 6)) ^ 2
        + 3 * (Ω * (Ht - σd / Real.sqrt 6)) * (Real.sqrt (2/3) * Ω ^ 3 * σd) - ρ
      = Ω ^ 4 * (3 * (Ht - σd / Real.sqrt 6) ^ 2
        + 3 * Real.sqrt (2/3) * σd * (Ht - σd / Real.sqrt 6)) - ρ := by ring
  rw [heq, hbr]
  field_simp

end E8Core.Link6
end
