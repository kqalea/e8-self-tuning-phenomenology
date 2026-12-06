module

public import Mathlib.Tactic
public import Mathlib.Data.Rat.Defs

/-!
# Link 7 — Axiom V: Machacek–Vaughn β matrices and the PS-3 generation sandwich

Generic 1-loop / 2-loop gauge β generator mirroring
`e8_phase10b_electroweak_higgs_and_rg.rs` (`compute_1loop_2loop_gauge`),
evaluated exactly over ℚ on the Standard Model and on PS-3.
-/

public section

namespace E8Core.Link7

abbrev Q := ℚ

/-- A length-3 vector, written so that evaluation is definitional. -/
def vec3 (a b c : Q) : Fin 3 → Q
  | 0 => a
  | 1 => b
  | 2 => c

/-- A single matter representation of `G_0 x G_1 x G_2`. -/
structure Rep where
  weyl : Bool
  mult : Q
  dim : Fin 3 → Q
  tIdx : Fin 3 → Q
  c2 : Fin 3 → Q

def dtot (r : Rep) : Q := r.dim 0 * r.dim 1 * r.dim 2

def f1 (r : Rep) : Q := if r.weyl then 2 / 3 else 1 / 3
def f2c (r : Rep) : Q := if r.weyl then 2 else 4
def f2g (r : Rep) : Q := if r.weyl then 10 / 3 else 2 / 3

/-- Generic 1-loop coefficient `b_a`. -/
def b1Of (c2g : Fin 3 → Q) (reps : List Rep) (a : Fin 3) : Q :=
  -(11 / 3) * c2g a
    + (reps.map (fun r => f1 r * r.mult * r.tIdx a * (dtot r / r.dim a))).sum

/-- Generic 2-loop Machacek–Vaughn matrix `B_{ab}`. -/
def b2Of (c2g : Fin 3 → Q) (reps : List Rep) (a b : Fin 3) : Q :=
  (if a = b then -(34 / 3) * (c2g a) ^ 2 else 0)
    + (reps.map (fun r =>
        let dOther := dtot r / r.dim a
        let w := r.mult * r.tIdx a * dOther
        if a = b then (f2c r * r.c2 a + f2g r * c2g a) * w
        else f2c r * r.c2 b * w)).sum

def nFerm (reps : List Rep) : Q :=
  (reps.map (fun r => if r.weyl then 2 * r.mult * dtot r else 0)).sum

def nScal (reps : List Rep) : Q :=
  (reps.map (fun r => if r.weyl then 0 else 2 * r.mult * dtot r)).sum

/-! ### Standard Model -/

def smGauge : Fin 3 → Q := vec3 0 2 3

def smQ : Rep := ⟨true, 3, vec3 1 2 3, vec3 (0.6 / 36) 0.5 0.5, vec3 (0.6 / 36) 0.75 (4 / 3)⟩
def smU : Rep := ⟨true, 3, vec3 1 1 3, vec3 (0.6 * 4 / 9) 0 0.5, vec3 (0.6 * 4 / 9) 0 (4 / 3)⟩
def smD : Rep := ⟨true, 3, vec3 1 1 3, vec3 (0.6 / 9) 0 0.5, vec3 (0.6 / 9) 0 (4 / 3)⟩
def smL : Rep := ⟨true, 3, vec3 1 2 1, vec3 (0.6 * 0.25) 0.5 0, vec3 (0.6 * 0.25) 0.75 0⟩
def smE : Rep := ⟨true, 3, vec3 1 1 1, vec3 0.6 0 0, vec3 0.6 0 0⟩
def smH : Rep := ⟨false, 1, vec3 1 2 1, vec3 (0.6 * 0.25) 0.5 0, vec3 (0.6 * 0.25) 0.75 0⟩

def smReps : List Rep := [smQ, smU, smD, smL, smE, smH]

theorem sm_nF : nFerm smReps = 90 := by
  simp [nFerm, smReps, smQ, smU, smD, smL, smE, smH, dtot, vec3]
  norm_num

theorem sm_nScal : nScal smReps = 4 := by
  simp [nScal, smReps, smQ, smU, smD, smL, smE, smH, dtot, vec3]
  norm_num

theorem sm_b1 : b1Of smGauge smReps 0 = 41 / 10 := by
  simp [b1Of, smGauge, smReps, smQ, smU, smD, smL, smE, smH, dtot, f1, vec3]
  norm_num

theorem sm_b2 : b1Of smGauge smReps 1 = -(19 / 6) := by
  simp [b1Of, smGauge, smReps, smQ, smU, smD, smL, smE, smH, dtot, f1, vec3]
  norm_num

theorem sm_b3 : b1Of smGauge smReps 2 = -7 := by
  simp [b1Of, smGauge, smReps, smQ, smU, smD, smL, smE, smH, dtot, f1, vec3]
  norm_num

theorem sm_B11 : b2Of smGauge smReps 0 0 = 199 / 50 := by
  simp [b2Of, smGauge, smReps, smQ, smU, smD, smL, smE, smH, dtot, f2c, f2g, vec3]
  norm_num

theorem sm_B12 : b2Of smGauge smReps 0 1 = 27 / 10 := by
  simp [b2Of, smReps, smQ, smU, smD, smL, smE, smH, dtot, f2c, vec3]
  norm_num

theorem sm_B13 : b2Of smGauge smReps 0 2 = 44 / 5 := by
  simp [b2Of, smReps, smQ, smU, smD, smL, smE, smH, dtot, f2c, vec3]
  norm_num

theorem sm_B21 : b2Of smGauge smReps 1 0 = 9 / 10 := by
  simp [b2Of, smReps, smQ, smU, smD, smL, smE, smH, dtot, f2c, vec3]
  norm_num

theorem sm_B22 : b2Of smGauge smReps 1 1 = 35 / 6 := by
  simp [b2Of, smGauge, smReps, smQ, smU, smD, smL, smE, smH, dtot, f2c, f2g, vec3]
  norm_num

theorem sm_B23 : b2Of smGauge smReps 1 2 = 12 := by
  simp [b2Of, smReps, smQ, smU, smD, smL, smE, smH, dtot, f2c, vec3]
  norm_num

theorem sm_B31 : b2Of smGauge smReps 2 0 = 11 / 10 := by
  simp [b2Of, smReps, smQ, smU, smD, smL, smE, smH, dtot, f2c, vec3]
  norm_num

theorem sm_B32 : b2Of smGauge smReps 2 1 = 9 / 2 := by
  simp [b2Of, smReps, smQ, smU, smD, smL, smE, smH, dtot, f2c, vec3]
  norm_num

theorem sm_B33 : b2Of smGauge smReps 2 2 = -26 := by
  simp [b2Of, smGauge, smReps, smQ, smU, smD, smL, smE, smH, dtot, f2c, f2g, vec3]
  norm_num

/-! ### PS-3 (E6 complete 27_F) -/

def psGauge : Fin 3 → Q := vec3 4 2 2

def psPsiL (g : Q) : Rep :=
  ⟨true, g, vec3 4 2 1, vec3 0.5 0.5 0, vec3 (15 / 4) 0.75 0⟩
def psPsiR (g : Q) : Rep :=
  ⟨true, g, vec3 4 1 2, vec3 0.5 0 0.5, vec3 (15 / 4) 0 0.75⟩
def psPhi : Rep := ⟨false, 1, vec3 1 2 2, vec3 0 0.5 0.5, vec3 0 0.75 0.75⟩
def psDelta : Rep := ⟨false, 1, vec3 10 1 3, vec3 3 0 2, vec3 (9 / 2) 0 2⟩
def psF611 (g : Q) : Rep := ⟨true, g, vec3 6 1 1, vec3 1 0 0, vec3 2.5 0 0⟩
def psF122 (g : Q) : Rep := ⟨true, g, vec3 1 2 2, vec3 0 0.5 0.5, vec3 0 0.75 0.75⟩
def psF111 (g : Q) : Rep := ⟨true, g, vec3 1 1 1, vec3 0 0 0, vec3 0 0 0⟩

def ps3Reps (g : Q) : List Rep :=
  [psPsiL g, psPsiR g, psPhi, psDelta, psF611 g, psF122 g, psF111 g]

theorem ps3_nF (g : Q) : nFerm (ps3Reps g) = 54 * g := by
  simp [nFerm, ps3Reps, psPsiL, psPsiR, psPhi, psDelta, psF611, psF122, psF111, dtot, vec3]
  ring

theorem ps3_nScal (g : Q) : nScal (ps3Reps g) = 68 := by
  simp [nScal, ps3Reps, psPsiL, psPsiR, psPhi, psDelta, psF611, psF122, psF111, dtot, vec3]
  norm_num

theorem ps3_b4c (g : Q) : b1Of psGauge (ps3Reps g) 0 = -(35 / 3) + 2 * g := by
  simp [b1Of, psGauge, ps3Reps, psPsiL, psPsiR, psPhi, psDelta, psF611, psF122, psF111,
    dtot, f1, vec3]
  ring

theorem ps3_b2L (g : Q) : b1Of psGauge (ps3Reps g) 1 = -7 + 2 * g := by
  simp [b1Of, psGauge, ps3Reps, psPsiL, psPsiR, psPhi, psDelta, psF611, psF122, psF111,
    dtot, f1, vec3]
  ring

theorem ps3_b2R (g : Q) : b1Of psGauge (ps3Reps g) 2 = -(1 / 3) + 2 * g := by
  simp [b1Of, psGauge, ps3Reps, psPsiL, psPsiR, psPhi, psDelta, psF611, psF122, psF111,
    dtot, f1, vec3]
  ring

theorem ps3_nF_three : nFerm (ps3Reps 3) = 162 := by
  rw [ps3_nF]; norm_num

theorem ps3_nB : 42 + nScal (ps3Reps 3) = 110 := by
  rw [ps3_nScal]; norm_num

/-- **Link 7, Theorem 7.2: the double sandwich.** -/
theorem generation_sandwich (g : ℕ) :
    ((54 : Q) * (g : Q) > 110 ∧ -(35 / 3 : Q) + 2 * (g : Q) < 0
        ∧ (-7 : Q) + 2 * (g : Q) < 0) ↔ g = 3 := by
  constructor
  · rintro ⟨h1, h2, h3⟩
    have h1' : 110 < 54 * g := by exact_mod_cast h1
    have h3' : 2 * g < 7 := by
      have : (2 * g : Q) < 7 := by linarith
      exact_mod_cast this
    omega
  · rintro rfl
    norm_num

/-- PS-2 (minimal seesaw, `N_F = 32 N_g`) at `N_g = 3` violates `N_F > N_B = 110`. -/
theorem ps2_excluded : ¬ ((32 : Q) * 3 > 110) := by norm_num

/-- MSSM (`N_F = N_B = 124`) violates `N_F > N_B`. -/
theorem mssm_excluded : ¬ ((124 : Q) > 124) := by norm_num

end E8Core.Link7

end