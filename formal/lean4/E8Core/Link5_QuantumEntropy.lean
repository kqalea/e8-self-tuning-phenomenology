module

public import Mathlib.Tactic
public import Mathlib.Data.Rat.Defs

/-!
# Link 5 — Quantum-gravity entropy bridge (Axiom II)

Flat-space four-spin logarithmic anomalies and the curved Schwarzschild
Sen/Astra one-loop heat-kernel coefficient family, all in exact rational
arithmetic (no floating point).

Source engines: `e8_phase8_2_m3_multispin_microstate_entropy.rs`,
`e8_phase8_2_m4_bh_106_45_bridge.rs`, `e8_phase9a_m2b_dirac_log_entropy.rs`.
-/

public section

namespace E8Core.Link5

/-- Flat-space log coefficients `gamma_log` for spin `s = 0, 1/2, 1, 2`. -/
@[expose] def flatScalar : ℚ := -(1 / 90)
@[expose] def flatDirac : ℚ := -(11 / 90)
@[expose] def flatWeyl : ℚ := -(11 / 180)
@[expose] def flatVectorNoEdge : ℚ := 2 * (-(1 / 90)) - 2 * (1 / 6)
@[expose] def flatVector : ℚ := flatVectorNoEdge - 1 / 3
@[expose] def flatGraviton : ℚ := 2 * (-(1 / 90)) - 8 * (1 / 6)

theorem flat_scalar_value : flatScalar = -(1 / 90) := rfl

theorem flat_dirac_value : flatDirac = -(11 / 90) := rfl

/-- Weyl fermion is half a Dirac fermion: `-11/180`. -/
theorem flat_weyl_value : flatWeyl = flatDirac / 2 := by
  unfold flatWeyl flatDirac; norm_num

/-- Maxwell: two polarizations of the scalar coefficient minus the `l = 0` mode. -/
theorem flat_vector_two_pol : flatVectorNoEdge = -(16 / 45) := by
  unfold flatVectorNoEdge; norm_num

/-- Including the `S^2` edge mode `-1/3` gives `-31/45`. -/
theorem flat_vector_with_edge : flatVector = -(31 / 45) := by
  unfold flatVector flatVectorNoEdge; norm_num

/-- Linearized graviton: two polarizations, eight `l = 0,1` modes removed. -/
theorem flat_graviton_value : flatGraviton = -(61 / 45) := by
  unfold flatGraviton; norm_num

/-- The curved-Schwarzschild coefficient family
`C_BH(nS,nF,nV) = (2 nS + 7 nF - 26 nV + 424)/180`. -/
@[expose] def cBH (nS nF nV : ℚ) : ℚ := (2 * nS + 7 * nF - 26 * nV + 424) / 180

/-- Pure gravity ensemble: `+106/45`. -/
theorem cBH_pure_gravity : cBH 0 0 0 = 106 / 45 := by
  unfold cBH; norm_num

/-- Fixed-`J = 0` singlet: subtract the three `SO(3)` zero modes: `+77/90`. -/
theorem cBH_singlet : cBH 0 0 0 - 3 / 2 = 77 / 90 := by
  unfold cBH; norm_num

/-- Scalar increment `+1/90`. -/
theorem cBH_increment_scalar : cBH 1 0 0 = 106 / 45 + 1 / 90 := by
  unfold cBH; norm_num

/-- Dirac increment `+7/180`. -/
theorem cBH_increment_dirac : cBH 0 1 0 = 106 / 45 + 7 / 180 := by
  unfold cBH; norm_num

/-- Maxwell increment `-13/90`. -/
theorem cBH_increment_vector : cBH 0 0 1 = 106 / 45 - 13 / 90 := by
  unfold cBH; norm_num

/-- Astrophysical black hole (gravity + photon): `+199/90`. -/
theorem cBH_astrophysical : cBH 0 0 1 = 199 / 90 := by
  unfold cBH; norm_num

/-- Full massless Standard Model black hole: `+37/24`. -/
theorem cBH_standard_model : cBH 4 (45 / 2) 12 = 37 / 24 := by
  unfold cBH; norm_num

/-- **General field-content increments** (stronger than the five benchmarks):
adding one real scalar raises `C_BH` by exactly `1/90`. -/
theorem cBH_add_scalar (nS nF nV : ℚ) :
    cBH (nS + 1) nF nV - cBH nS nF nV = 1 / 90 := by
  unfold cBH; ring

/-- Adding one Dirac fermion raises `C_BH` by exactly `7/180`. -/
theorem cBH_add_dirac (nS nF nV : ℚ) :
    cBH nS (nF + 1) nV - cBH nS nF nV = 7 / 180 := by
  unfold cBH; ring

/-- Adding one Maxwell field lowers `C_BH` by exactly `13/90`. -/
theorem cBH_add_vector (nS nF nV : ℚ) :
    cBH nS nF (nV + 1) - cBH nS nF nV = -(13 / 90) := by
  unfold cBH; ring

/-- The pure-gravity value is strictly positive (the sign used in the bridge). -/
theorem cBH_pure_gravity_pos : 0 < (106 / 45 : ℚ) := by norm_num

theorem flat_order : flatGraviton < flatVector ∧ flatVector < flatScalar ∧
    flatScalar < 0 := by
  unfold flatGraviton flatVector flatVectorNoEdge flatScalar
  norm_num

end E8Core.Link5

end