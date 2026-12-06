# Paper 4 v1.0.0 — Phenomenological Benchmarks, Vacuum Stiffness Bounds, E6 Pati–Salam Unification, Internal A5⊥ Mixing, and Mirror-Wall Constraints under Cut-and-Project E8 Boundary Conditions

First public release of the Paper 4 reproducibility artifact: the 23-page manuscript, seven single-file zero-dependency Rust engines, the eight unmodified execution logs, four pgfplots figures, the official NuFIT 6.0 four-table data with pinned SHA-256 sums, the Lean 4 modules, the 191-check provenance tool, and the CI that builds and verifies all of it.

**Archived at Zenodo:** `10.5281/zenodo.24889293` (all versions: `10.5281/zenodo.24889292`).

## Highlights

- **Three-tier discipline.** Tier 1 algebraic/RGE/thermodynamic identities, Tier 2 conditional effective branches, Tier 3 direct experimental bounds — kept explicitly separate.
- **Canonical D6 vacuum stiffness.** `κ_SM = 3.566`, `M_lat = 3.424×10^18 GeV`, `χ_q⁻¹/M_P⁴ = 0.048081`; breathing frequency `2.90–4.80 M_lat` (integrated out above the cutoff; Cassini immunity `m_φ r_AU ~ 10^46`).
- **Two-loop Pati–Salam.** `PS-3` gives `M_PS = 1.11×10^11 GeV`, `M_GUT = 9.39×10^15 GeV`, `α_GUT⁻¹ = 41.4`; exact `(π/4)` d=6 proton decay with Aoki 2017 `W₀ = −0.131 GeV²` gives central `τ_p = 3.83 / 2.42×10^35 yr` (SU(5)/SO(10)) or `3.02 / 1.91×10^35 yr` (BChPT), `1.5–2.9×` above Hyper-K.
- **Strict NuFIT 6.0 bounds.** Under `max-of-marginals`, the four lower-branch `U₁₂` groups are neither excluded nor ranked; the `GR1+U₁₂` upper branch is excluded at `Δχ² ≥ 24.20` (`4.54σ` two-sided / `4.39σ` one-sided, 2 dof), degrading to `4.25σ / 3.96σ / 3.20σ` under the 5°-refined NLO envelopes.
- **Exact mirror thermodynamics.** `D > 12.28–22.68` layers (PSI/ILL); exact Fermi–Dirac bounds `x < 0.4654` (0.7 MeV), `0.4487` (0.1 MeV/CMB), `0.3000` (CMB-S4).
- **Provenance.** `tools/verify_paper4_numbers.py`: 191 checks, **175 manuscript claims PASS, 0 FAIL, 16 log-only**.

## What is in this release

```
paper/      23-page manuscript and four pgfplots figures (tex + pdf)
src/        seven single-file, zero-dependency Rust engines
logs/       eight unmodified authoritative execution logs
data/       NuFIT 6.0 official four-table release, SHA-256 pinned
formal/     Lean 4 modules (Link6/7/8, LogBridge; 74 theorems, 0 sorry, 0 native_decide)
tools/      verify_paper4_numbers.py and the Lean static gate
provenance/ engine-log map, artefact hashes and the cross-paper handoff table
```

## Verification

- Seven engines: `rustc -O`, 0 errors / 0 warnings for P4-T1–T5 (Phase 6.2 carries two recorded warnings).
- Manuscript: 23 pages, 0 errors / 0 overfull / 0 undefined references.
- Provenance: 191 checks, 175 PASS / 0 FAIL / 16 log-only.
- CI: fast job builds/runs the five P4 engines and runs the checker; a separate lean-action job builds E8Core.

## Known open issues

Stated in the README and §7: the UV breathing mode is an integrated-out auxiliary, not a propagating 4D particle; the weak-field Collins/PPN/SME problem is not solved; the `E₆` Higgs completion and `351′_H` thresholds are not constructed; the mirror sector is an optional extension; and the `N_g` scan is a consistency check, not a prediction.

## Citation

```bibtex
@article{chen_paper4_2026,
  author = {Chen, Yen-Fu},
  title  = {Phenomenological Benchmarks, Vacuum Stiffness Bounds, E6 Pati--Salam Unification,
            Internal A5-perp Mixing, and Mirror-Wall Constraints under Cut-and-Project E8 Boundary Conditions},
  year   = {2026},
  doi    = {10.5281/zenodo.24889293},
  url    = {https://github.com/kqalea/e8-self-tuning-phenomenology}
}
```

## License

Code: MIT. Manuscript, figures, logs: CC BY 4.0. The logs are unmodified execution outputs.
