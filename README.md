# e8-self-tuning-phenomenology

[![CI](https://github.com/kqalea/e8-self-tuning-phenomenology/actions/workflows/ci.yml/badge.svg)](https://github.com/kqalea/e8-self-tuning-phenomenology/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24889292.svg)](https://doi.org/10.5281/zenodo.24889292)

Seven dependency-free Rust engines that audit the low-energy phenomenology of a
cut-and-project **E8 → H3** boundary: canonical vacuum stiffness and its cosmological
dilution, two-loop **E6 Pati–Salam** unification and proton decay, internal **A5⊥**
neutrino mixing against the official NuFIT 6.0 tables, an optional mirror wall, and a
closed-S3 null test against Planck 2018 TT.

Reproducibility artifact for *Phenomenological Benchmarks, Vacuum Stiffness Bounds,
E6 Pati–Salam Unification, Internal A5⊥ Mixing, and Mirror-Wall Constraints under
Cut-and-Project E8 Boundary Conditions* (23-page manuscript in
[`paper/paper_4.pdf`](paper/paper_4.pdf)).

**Preprint archived on Zenodo**: concept DOI [`10.5281/zenodo.24889292`](https://doi.org/10.5281/zenodo.24889292) (this release: version DOI `10.5281/zenodo.24889293`).

## Why an E8 boundary

The companion studies supply a canonical `D_6 ⊂ E8 → H3` cutoff, `κ_SM = 3.566` and
`M_lat = 3.424 × 10^18 GeV`. A UV boundary is worth publishing only if it has
consequences below the cutoff, so Paper 4 asks what follows and where it fails.

Every result is assigned to one of three tiers: Tier 1 algebraic, RGE and
thermodynamic identities; Tier 2 conditional effective models; Tier 3 direct
experimental bounds. The cosmology and vacuum-stiffness sectors return nulls, while
Pati–Salam unification and `A5⊥` mixing return conditional spectra with named kill
channels (Hyper-K, JUNO, CMB-S4). Shipping the nulls next to the positives is the point.

## What is here

```
paper/              paper_4.tex, paper_4.pdf (23 pages), figs/ (4 pgfplots figures)
src/                seven engines, single .rs files, std only, no Cargo.toml
logs/               eight unmodified execution logs
data/nufit60/       official NuFIT 6.0 four-table release, release notes, SHA-256 sums
formal/lean4/       E8Core chain: Link6/7/8 + LogBridge (74 theorems), 183 audited total
provenance/         engine→log map, cross-paper handoff table, artifact SHA-256 manifest
tools/              verify_paper4_numbers.py (191 checks), verify_lean.sh
```

### The seven engines

| engine | what it does | wall clock |
| --- | --- | --- |
| `e8_phase3_cosmology` | Phase 3.2 LIV / S-duality interface and the 315-mode Planck 2018 TT blind test | ~1.4 s (1.8 s with the FITS map) |
| `e8_phase6_expanding_s3` | Phase 6.2 closed expanding `S^3(R(t))`, `H_4` 11-design washout | ~16.5 s |
| `e8_paper4_t1_phenomenology_audits` | P4-T1 canonical `D_6` caliber, `PS-1/2/3`, thresholds, UV feedback, `A5⊥` flavor | ~0.9 s |
| `e8_paper4_t2_referee_audits` | P4-T2 referee audits, `d = 6` proton decay, Dynkin thresholds, NuFIT 6.0 | ~0.9 s |
| `e8_paper4_t3_v3_audits` | P4-T3 dynamic realignment, `64/125` spinodal, dual-caliber NuFIT | ~0.2 s |
| `e8_paper4_t4_final_checks` | P4-T4 three `d = 6` normalizations, strict NuFIT lower bounds | ~0.3 s |
| `e8_paper4_t5_dual_referee_audits` | P4-T5 exact `(π/4)` width, Goldstone-free thresholds, NLO robustness | ~0.5 s |

The five P4 engines build at **0 error / 0 warning** and run concurrently in under 2 s.
The two Phase engines are upstream cosmology counterparts; `e8_phase6_expanding_s3`
emits two unused-variable warnings, which CI records but does not fail.

## Headline numbers

| quantity | value | source |
| --- | --- | --- |
| Planck 2018 TT blind null | `χ²_7 = 4.33`, `p_MC = 0.751 ± 0.014`, `Z_15 = +0.33σ` (315 modes) | `phase3_planck_fits.log` |
| canonical `D_6` vacuum cutoff | `κ_SM = 3.566`, `M_lat = 3.424e18 GeV` | `paper4_t1_phenomenology_audits.log` |
| comoving fixed-vertex dilution | excluded by LLR at `919×`; spinodal at `a_spin/a_0 = 5/4` (`Δa/a_0 = +25%`) | `paper4_t1`, `paper4_t3` |
| `PS-3` two-loop unification | `M_PS = 1.11e11 GeV`, `M_GUT = 9.39e15 GeV`, `α_GUT^-1 = 41.4` | `paper4_t1_phenomenology_audits.log`, `paper4_t4_final_checks.log` |
| `d = 6` proton lifetime | `3.83/2.42e35 yr` (Aoki 2017) or `3.02/1.91e35 yr` (BChPT); Super-K survival `963–995/1000` | `paper4_t5_dual_referee_audits.log` |
| pure-`U_12` `GR1` upper branch | `72.9°`, excluded at `Δχ² ≥ 24.20` (`4.54σ` two-sided, `4.39σ` one-sided) | `paper4_t5_dual_referee_audits.log` |
| cold mirror wall | `x < 0.4654` (0.7 MeV), `< 0.4487` (CMB), `< 0.3000` (CMB-S4); `D > 12.3–22.7` layers | `paper4_t2`, `paper4_t4` |
| provenance | `191` checks: `175 PASS / 0 FAIL / 16 log-only` | `tools/verify_paper4_numbers.py` |
| Lean | `74` Paper 4 theorems inside the `183`-theorem `E8Core` chain; `0 sorry`, `0 native_decide` | `tools/verify_lean.sh --static` |

## The honest part

**The E8 cutoff is not itself tested by low-energy data.** `M_lat/M_GUT ∈ [180, 365]`
never binds `N_g = 3`, and `PS-2` / `PS-3` are indistinguishable below `M_PS`; the
unification numbers are conditional on the minimal survival hypothesis.

**The cosmology and vacuum sectors are nulls.** The closed-`S^3` TT test has no
discriminating power against flat ΛCDM, and the adaptive cutoff reproduces late-time
ΛCDM rather than predicting a deviation.

**Six foundational problems remain open** and are listed in §7 of the manuscript: the
UV `N_F > N_B` completion, the cutoff normalization, the full `E6` Higgs/flavon
potential, the electroweak and dark-energy hierarchies, 5D mirror localization, and the
gravitational problems of Papers 5 and 6.

**The Planck blind test uses an archived run.** It consumed the 600 MB Planck 2018 PR3
SMICA map, which is not redistributed here; the log header records the file, column,
`Nside = 2048` and `f_sky = 1.0`. The map is public at the Planck Legacy Archive.

## Reproducing

```bash
cd src
for f in e8_paper4_t*.rs; do rustc -O "$f" -o "/tmp/${f%.rs}"; done
for b in /tmp/e8_paper4_t*; do "$b"; done

cd .. && python3 tools/verify_paper4_numbers.py    # 191 checks: 175 PASS / 0 FAIL / 16 log-only
./tools/verify_lean.sh --static                    # 0 sorry, 0 native_decide
cd data/nufit60 && shasum -a 256 -c SHA256SUMS
```

The full engine/log map, flags, and per-engine timing are in [`REPRODUCE.md`](REPRODUCE.md).
CI runs a fast job (build and smoke-run P4-T1–T5, the 191-check provenance gate, the
static Lean scan) plus a separate lean-action job that builds `E8Core` with Lean 4.36;
the PDF is committed, so CI does not run LaTeX.

## Citation and license

Code (`src/`, `formal/`, `tools/`, CI) is MIT; the manuscript, figures, logs,
provenance and documentation are CC BY 4.0. The NuFIT 6.0 tables are third-party data,
redistributed unmodified; cite [Esteban et al. 2024](https://arxiv.org/abs/2410.05380).
See [`CITATION.cff`](CITATION.cff), [`LICENSE`](LICENSE),
[`LICENSE-CC-BY-4.0.txt`](LICENSE-CC-BY-4.0.txt) and [`LICENSING.md`](LICENSING.md).

Author: Yen-Fu Chen (ORCID [0009-0007-5349-6846](https://orcid.org/0009-0007-5349-6846),
`dev@jecision.com`). Archived at Zenodo: version DOI [`10.5281/zenodo.24889293`](https://doi.org/10.5281/zenodo.24889293), concept DOI `10.5281/zenodo.24889292`.

```bibtex
@article{chen_paper4_2026,
  author = {Chen, Yen-Fu},
  title  = {Phenomenological Benchmarks, Vacuum Stiffness Bounds, E6 Pati--Salam Unification,
            Internal A5-perp Mixing, and Mirror-Wall Constraints under Cut-and-Project E8 Boundary Conditions},
  year   = {2026},
  doi    = {10.5281/zenodo.24889292},
  url    = {https://github.com/kqalea/e8-self-tuning-phenomenology}
}
```

Companion artifacts: Paper 2 [`10.5281/zenodo.24734895`](https://doi.org/10.5281/zenodo.24734895),
Paper 3A [`10.5281/zenodo.24750508`](https://doi.org/10.5281/zenodo.24750508),
Paper 3B [`10.5281/zenodo.24759523`](https://doi.org/10.5281/zenodo.24759523),
Paper 5 [`10.5281/zenodo.24791749`](https://doi.org/10.5281/zenodo.24791749) (version DOI), and
Paper 6 [`10.5281/zenodo.24858803`](https://doi.org/10.5281/zenodo.24858803).
