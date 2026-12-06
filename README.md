# e8-self-tuning-phenomenology

**Paper 4 (v1.0.0)** of the *E8 Planck-lattice emergent universe* program — a three-tier particle-physics and cosmology phenomenology audit conditioned on cut-and-project $E_8$ boundary inputs.

**Phenomenological Benchmarks, Vacuum Stiffness Bounds, $E_6$ Pati–Salam Unification, Internal $A_5^\perp$ Mixing, and Mirror-Wall Constraints under Cut-and-Project $E_8$ Boundary Conditions**
Yen-Fu Chen (Jecision Digital Co., Ltd.)

| | |
|---|---|
| Version | **v1.0.0** (2026-12-06) |
| Manuscript | **23 pages** (`paper/paper_4.pdf`, `paper/paper_4.tex`) |
| Review status | **Dual AI Accept** — Qwen R5 **Accept** + Gemini R2 **Accept** |
| Provenance | **191 checks**: **175 PASS / 0 FAIL / 16 log-only** |
| Engines | **7** single-file, zero-dependency Rust engines (`rustc -O`) |
| Logs | **8** unmodified authoritative execution logs |
| Data | **NuFIT 6.0** official four-table release (`data/nufit60/`, SHA-256 pinned) |
| Formal | **4 Lean 4 modules / 74 algebraic theorems** (0 `sorry`, 0 `native_decide`) |
| DOI | Paper 4 Zenodo DOI to be minted on `v1.0.0` release |

## Headline results

* **Cosmological $S^3$ null** — Closed $E_8 \to S^3(R(t))$ slices wash out rigid $I_h$ imprints. A 315-mode Planck 2018 $TT$ blind test gives $\chi^2_7 = 4.33$, $p_{\mathrm{MC}} = 0.751 \pm 0.014$, $Z_{15} = +0.33\sigma$ ($p = 0.745$): consistent with flat $\Lambda\mathrm{CDM}$ and **no discriminating power**.
* **Vacuum stiffness** — Canonical $D_6$ cutoff $\kappa_{\mathrm{SM}} = 3.566$, $M_{\mathrm{lat}} = 3.424\times10^{18}\,\mathrm{GeV}$. Comoving fixed-vertex dilution is excluded by LLR ($919\times$) and collapses spinodally at $a_{\mathrm{spin}}/a_0 = 5/4$ ($\Delta a/a_0 = +25\%$); the adaptive physical cutoff reproduces late-time $\Lambda\mathrm{CDM}$.
* **Two-loop Pati–Salam unification** — \texttt{PS-3} ($3\times\mathbf{27}_F$) yields $M_{\mathrm{PS}} = 1.11\times10^{11}\,\mathrm{GeV}$, $M_{\mathrm{GUT}} = 9.39\times10^{15}\,\mathrm{GeV}$, $\alpha_{\mathrm{GUT}}^{-1} = 41.4$. The exact $(\pi/4)$ $d=6$ width gives central $\tau_p = 3.83/2.42\times10^{35}\,\mathrm{yr}$ (Aoki 2017 $W_0$) or $3.02/1.91\times10^{35}\,\mathrm{yr}$ (BChPT), with Super-K survival $963$–$995/1000$ and a Hyper-K partial test of $19.0\%$–$37.2\%$.
* **Internal $A_5^\perp$ flavor** — Under strict \texttt{max-of-marginals} NuFIT 6.0 bounds, the four lower-branch $U_{12}$ groups are unexcluded and unranked, while the pure-$U_{12}$ \texttt{GR1} upper branch ($72.9^\circ$) is excluded at $\ge 24.20$ ($4.54\sigma$ two-sided / $4.39\sigma$ one-sided, 2 dof). JUNO's NLO-robust \texttt{GR1-TM2} test ($s_{12}^2 \notin [0.273, 0.293]$) is the sharpest $>5\sigma$ falsification channel.
* **Optional mirror wall** — Isothermal mirrors ($\Delta N_{\mathrm{eff}} = 6.21$–$7.40$) are excluded. Exact Fermi–Dirac thermodynamics gives cold-mirror bounds $x < 0.4654$ ($0.7\,\mathrm{MeV}$), $x < 0.4487$ (CMB), and $x < 0.3000$ (CMB-S4), with $D > 12.3$–$22.7$ layers.

## Honest boundaries

* The $E_8$ UV cutoff is **not itself tested** by low-energy data: $M_{\mathrm{lat}}/M_{\mathrm{GUT}} \in [180, 365]$ never binds $N_g = 3$, and \texttt{PS-2}/\texttt{PS-3} are indistinguishable below $M_{\mathrm{PS}}$.
* The cosmology and vacuum-stiffness sectors yield consistent nulls or late-time $\Lambda\mathrm{CDM}$ equivalence; they are not positive evidence for the lattice.
* Six foundational problems remain explicitly open (UV $N_F > N_B$ completion, cutoff normalization, full $E_6$ Higgs/flavon potential, electroweak/dark-energy hierarchies, 5D mirror localization, and the gravitational open problems of Papers 5/6). See §7 of the manuscript.
* The Planck TT blind test uses the archived Phase 3.2 FITS run (`logs/phase3_planck_fits.log`); the multi-GB Planck PR3 maps are not redistributed here.

## Layout

```
paper/              paper_4.tex, paper_4.pdf (23 pages), figs/ (4 pgfplots .tex + compiled .pdf)
src/                7 single-file zero-dependency Rust engines (rustc -O, std only)
logs/               8 unmodified authoritative execution logs
data/nufit60/       NuFIT 6.0 official 4 xz tables + release notes + SHA256SUMS
formal/lean4/       Lean 4 E8Core sources (Link6/7/8 + LogBridge + full import chain)
provenance/         cross-paper handoff table, engine↔log map, artifact SHA-256 manifest
tools/              verify_paper4_numbers.py (191 checks), verify_lean.sh (static/full gate)
.github/workflows/  CI: engines 0/0, <2 s parallel run, 191-check provenance, Lean scan
```

### Engines and logs

| Engine | Paper 4 role | Log |
|---|---|---|
| `src/e8_phase3_cosmology.rs` | Phase 3.2: LIV / $S$-duality interface, Planck 2018 FITS blind test | `logs/e8_phase3_cosmology.log`, `logs/phase3_planck_fits.log` |
| `src/e8_phase6_expanding_s3.rs` | Phase 6.2: closed expanding $S^3(R(t))$, $H_4$ 11-design washout | `logs/e8_phase6_expanding_s3.log` |
| `src/e8_paper4_t1_phenomenology_audits.rs` | P4-T1: canonical $D_6$ caliber, PS-1/2/3, thresholds, UV feedback, flavor | `logs/paper4_t1_phenomenology_audits.log` |
| `src/e8_paper4_t2_referee_audits.rs` | P4-T2: referee audits, $d=6$ proton decay, Dynkin thresholds, NuFIT 6.0 | `logs/paper4_t2_referee_audits.log` |
| `src/e8_paper4_t3_v3_audits.rs` | P4-T3: dynamic realignment, 64/125 spinodal, dual-caliber NuFIT | `logs/paper4_t3_v3_audits.log` |
| `src/e8_paper4_t4_final_checks.rs` | P4-T4: three $d=6$ normalizations, strict NuFIT lower bounds | `logs/paper4_t4_final_checks.log` |
| `src/e8_paper4_t5_dual_referee_audits.rs` | P4-T5: exact $(\pi/4)$ width, Goldstone-free thresholds, NLO robustness | `logs/paper4_t5_dual_referee_audits.log` |

## Reproduce

```bash
# 1. Engines: 0 error / 0 warning for P4-T1..T5
cd src
for f in e8_paper4_t*.rs; do rustc -O "$f" -o "/tmp/${f%.rs}"; done

# 2. Run the five audit engines (they write the archived log numbers)
for f in e8_paper4_t*.rs; do "/tmp/${f%.rs}"; done

# 3. Provenance: 175 PASS / 0 FAIL / 16 log-only
cd .. && python3 tools/verify_paper4_numbers.py

# 4. Lean static gate: 0 sorry / 0 native_decide / 0 forbidden tokens
./tools/verify_lean.sh --static
```

The full engine/log map, flags, and timing notes are in [`REPRODUCE.md`](REPRODUCE.md).

## Provenance and CI

`tools/verify_paper4_numbers.py` parses the manuscript and the eight logs, checks all 191 quantities against the log substring and the LaTeX literal, and exits non-zero on any mismatch. CI (`.github/workflows/ci.yml`) runs on every push and pull request:

1. `rustc -O` on P4-T1–T5 with **0 error / 0 warning**, then runs the five engines concurrently (total wall clock **< 2 s**) and diffs each output against its archived log (the per-run wall-time line is normalised);
2. `python3 tools/verify_paper4_numbers.py` must print **PASS 175 / FAIL 0 / log-only 16** and exit 0;
3. a static scan of `formal/` requires **0 `sorry`** and **0 `native_decide`**, backed by `tools/verify_lean.sh --static`.

`provenance/ARTIFACTS.sha256` pins the manuscript, figures, engines, logs, and Lean sources; `data/nufit60/SHA256SUMS` pins the official neutrino tables.

## Data: NuFIT 6.0

`data/nufit60/` contains the four official NuFIT 6.0 $\Delta\chi^2$ tables (NO/IO × with/without SK) and the release notes, downloaded unmodified from <https://www.nu-fit.org> (see `data/nufit60/README.md` for the exact URLs, SHA-256 values, and citation). Please cite Esteban et al., *NuFIT 6.0*, [arXiv:2410.05380](https://arxiv.org/abs/2410.05380).

## License

* **Code** (`src/`, `formal/`, `tools/`, CI): MIT — [`LICENSE`](LICENSE).
* **Manuscript, figures, logs, provenance, and documentation**: CC BY 4.0 — [`LICENSE-CC-BY-4.0.txt`](LICENSE-CC-BY-4.0.txt).
* **NuFIT 6.0 tables**: third-party data, redistributed unmodified for reproducibility under the NuFIT collaboration's terms; cite the NuFIT paper.

See [`LICENSING.md`](LICENSING.md) for the path-level breakdown.

## Citation

If you use this repository, please cite the manuscript and the software archive:

```bibtex
@article{Chen2026Paper4,
  author        = {Chen, Yen-Fu},
  title         = {Phenomenological Benchmarks, Vacuum Stiffness Bounds,
                   $E_6$ Pati--Salam Unification, Internal $A_5^\perp$ Mixing,
                   and Mirror-Wall Constraints under Cut-and-Project $E_8$ Boundary Conditions},
  year          = {2026},
  version       = {1.0.0},
  publisher     = {Zenodo},
  note          = {Paper 4 of the E8 Planck-lattice emergent universe program;
                   DOI to be assigned on the v1.0.0 release},
  url           = {https://github.com/kqalea/e8-self-tuning-phenomenology}
}
```

A machine-readable [`CITATION.cff`](CITATION.cff) is included. The Zenodo DOI badge will be added once the `v1.0.0` record is published.

## Links

* Repository: <https://github.com/kqalea/e8-self-tuning-phenomenology>
* Paper 6 companion: <https://github.com/kqalea/e8-adaptive-projection-gravity>
* NuFIT 6.0: <https://www.nu-fit.org>
