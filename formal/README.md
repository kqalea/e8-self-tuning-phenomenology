# Lean 4 formalisation (Paper 4 modules)

This directory contains the machine-checked algebraic layer of Paper 4, embedded in
the full `E8Core` import chain of the *E8 Planck-lattice emergent universe* program.

## Paper 4 modules (74 theorems)

| Module | Theorems | Content |
|---|---:|---|
| `E8Core/Link6_AxiomIVSelfTuning.lean` | 13 | Vacuum sign for $N_F \le N_B$, unique condensation at $q_0$, $\chi_q^{-1}(q_0) > 0$, exact spinodal ratio $64/125$, Jordan–Einstein constraint |
| `E8Core/Link7_PS3Generation.lean` | 24 | Exact SM 1- and 2-loop Machacek–Vaughn matrices, \texttt{PS-3} $b_{422}$, real dof counts, symbolic generation inequalities |
| `E8Core/Link8_A5AndDualWall.lean` | 24 | Neutral-sector algebra, $\mathbb{Z}_3$ center-sum rules, UCN kick/drift invariance, exact $A_5$ \texttt{GR1} generator algebra ($\tan\theta_{12} = \phi^{-1}$) |
| `E8Core/LogBridge.lean` | 13 | Certified rational interval brackets used by the Rust audits |

The full chain also includes `Link1`–`Link5`, `Rings/GoldenInt.lean`, `Audit.lean`
(183 audited theorems), and the `E8Core.lean` master entry point. `Audit.lean`
runs `#print axioms` on all 183 theorems; Paper 4's 74 are a subset.

## Static gate (CI)

No Lean toolchain is required:

```bash
./tools/verify_lean.sh --static
```

It rejects `sorry`, `admit`, custom `axiom`, `native_decide`, `trustCompiler`, and
`ofReduceBool` anywhere in `E8Core/` or `E8Core.lean`, and prints the explicit
`sorry` / `native_decide` counts (both zero).

## Full gate (optional)

With elan/Lean 4.36 and a mathlib cache available:

```bash
./tools/verify_lean.sh
```

This performs `lake build` (0 error / 0 warning) and checks that every audited
theorem depends only on `{propext, Classical.choice, Quot.sound}`.

```bash
cd formal/lean4
lake exe cache get   # first run: fetch the mathlib build cache
lake build
```

The mother repository's cross-paper Lean ↔ Paper 1/5/6 log bracket gate is not part
of this standalone Paper 4 repository.
