# Reproduction guide — Paper 4 v1.0.0

All commands below are run from the repository root unless stated otherwise.
Reference environment: `rustc 1.100.0`, Python 3.9+, Lean 4.36.0 (optional).

## 1. Engines

The seven engines are single-file, standard-library-only Rust programs. They need no
`Cargo.toml`, no crates, and no external data at run time.

```bash
mkdir -p /tmp/p4
cd src
for f in e8_phase3_cosmology.rs e8_phase6_expanding_s3.rs e8_paper4_t*.rs; do
  rustc -O "$f" -o "/tmp/p4/${f%.rs}"
done
```

Expected compiler output:

| Engine | Binary | Warnings |
|---|---|---|
| `e8_paper4_t1_phenomenology_audits.rs` | `e8_paper4_t1_phenomenology_audits` | **0** |
| `e8_paper4_t2_referee_audits.rs` | `e8_paper4_t2_referee_audits` | **0** |
| `e8_paper4_t3_v3_audits.rs` | `e8_paper4_t3_v3_audits` | **0** |
| `e8_paper4_t4_final_checks.rs` | `e8_paper4_t4_final_checks` | **0** |
| `e8_paper4_t5_dual_referee_audits.rs` | `e8_paper4_t5_dual_referee_audits` | **0** |
| `e8_phase3_cosmology.rs` | `e8_phase3_cosmology` | 0 |
| `e8_phase6_expanding_s3.rs` | `e8_phase6_expanding_s3` | 2 (`unused_variables` / `unused_assignments` on `e_sum`) |

The two Phase engines are included as the upstream cosmological counterparts; the
Paper 4 core gate (0 error / 0 warning, 0 CJK) applies to P4-T1–T5.

## 2. Run and compare with the archived logs

```bash
# five Paper 4 audit engines (~0.04–1.0 s each on the reference machine)
for b in e8_paper4_t1_phenomenology_audits \
         e8_paper4_t2_referee_audits \
         e8_paper4_t3_v3_audits \
         e8_paper4_t4_final_checks \
         e8_paper4_t5_dual_referee_audits; do
  "/tmp/p4/$b"
done
```

The archived logs are the exact stdout of these runs. Only the final
`total wall time …` line varies between runs. Depending on the host, a fresh run
either reproduces a log byte-identically (when the self-reported time happens to
match) or differs in that single timing line.

```bash
# normalise the wall-time line and diff against the archive
norm() { sed -E 's/(total wall time )[0-9.]+s/\1<T>s/'; }
norm <( "/tmp/p4/e8_paper4_t1_phenomenology_audits" ) \
  | diff - <(norm < logs/paper4_t1_phenomenology_audits.log)
```

Timing on the reference machine:

| Engine | Wall clock | Archived self-reported time |
|---|---:|---:|
| P4-T1 | 0.89 s | 0.70 s |
| P4-T2 | 0.92 s | 0.83 s |
| P4-T3 | 0.19 s | 0.04 s |
| P4-T4 | 0.25 s | 0.097 s |
| P4-T5 | 0.53 s | 0.408 s |

Running the five engines concurrently takes 0.8–1.5 s wall clock; this is what CI
enforces as the total `< 2 s` engine budget. Sequential execution is 2.8–3.4 s.

### Phase 3.2 / 6.2

Both are also standalone:

```bash
/tmp/p4/e8_phase3_cosmology      # ~1.6 s; writes logs/e8_phase3_cosmology.log content
/tmp/p4/e8_phase6_expanding_s3   # ~16 s; writes logs/e8_phase6_expanding_s3.log content
```

Their archived logs differ from a fresh run only in the printed timing values.

`logs/phase3_planck_fits.log` is a separate Phase 3.2 run that consumed a real
Planck 2018 PR3 FITS map:

```bash
./e8_phase3_cosmology \
  --planck-fits data/COM_CMB_IQU-smica-nosz_2048_R3.00_full.fits
```

The 600 MB Planck map is **not** redistributed in this repository; it is public at
the Planck Legacy Archive (<https://pla.esac.esa.int>). The log header records the
input file, column (`I_STOKES_INP`), Nside = 2048, Galactic coordinates, and the
$f_{\mathrm{sky}} = 1.0$ full-sky cut. All Paper 4 numbers quoted from this log are
therefore reproducible with the public Planck PR3 product.

Other Phase 3.2 flags: `--planck-alm <file>`, `--planck-theory <file>`,
`--fits-col <COLUMN>`. The Phase 6.2 engine takes no arguments.

## 3. Provenance checker (191 checks)

```bash
python3 tools/verify_paper4_numbers.py
```

Expected:

```text
manuscript: 844 lines | logs: 8 | checks: 191
PASS 175 / FAIL 0 / log-only 16
PASS: every checked Paper 4 claim traces to an archived audit log
```

The 16 log-only rows are quantities present in the audit logs but deliberately not
quoted by the v5 manuscript (superseded, intermediate, or alternative-normalisation
values). `--strict` turns them into failures by design:

```bash
python3 tools/verify_paper4_numbers.py --strict   # 175 PASS / 16 FAIL, exit 1
```

`-v` / `--verbose` prints every passing check with its log line and manuscript line.

## 4. Lean 4 gate

The four Paper 4 modules are `E8Core/Link6_AxiomIVSelfTuning.lean`,
`E8Core/Link7_PS3Generation.lean`, `E8Core/Link8_A5AndDualWall.lean`, and
`E8Core/LogBridge.lean` (13 + 24 + 24 + 13 = **74 theorems**). They are part of the
full 183-theorem `E8Core` chain, so the complete import closure is included.

CI runs the static gate (no Lean toolchain required):

```bash
./tools/verify_lean.sh --static
# tokens: none
# sorry: 0   native_decide: 0
# PASS: Lean sources static gate
```

With elan/Lean 4.36 and a built mathlib cache, the full gate also performs
`lake build` (0 error / 0 warning) and checks every `#print axioms` dependency
against `{propext, Classical.choice, Quot.sound}`:

```bash
./tools/verify_lean.sh
```

The mother repository's gate [4/5] (Lean ↔ Paper 1/5/6 log brackets) is deliberately
omitted here because those cross-paper logs are not part of this standalone Paper 4
repository; it remains in the mother repo.

## 5. NuFIT 6.0 tables

```bash
cd data/nufit60
shasum -a 256 -c SHA256SUMS       # macOS; use sha256sum -c on Linux
xz -dk v60.release-TBoff-IO.txt.xz # decompress in place (optional)
```

The four `.xz` files are the official NuFIT 6.0 $\Delta\chi^2$ tables for
NO/IO × with/without Super-Kamiokande, plus the official release notes. Source URLs
and checksums are in `data/nufit60/README.md` and `data/nufit60/SHA256SUMS`.

## 6. CI

`.github/workflows/ci.yml` performs, on every push and pull request:

1. `rustc -O` build of the five P4 engines, rejecting any compiler warning
   (the two Phase engines are also compiled, warnings permitted);
2. concurrent execution of the five engines with a `< 2 s` wall-clock budget,
   non-empty `stderr` rejected, and each output diffed against its archived log
   after normalising the timing line;
3. `python3 tools/verify_paper4_numbers.py`, requiring exit 0 and the exact
   `PASS 175 / FAIL 0 / log-only 16` summary;
4. `./tools/verify_lean.sh --static` plus a repository-wide
   `grep -rE '\b(sorry|native_decide)\b' formal --include='*.lean'` that must be empty.

## 7. Artifact integrity

```bash
shasum -a 256 -c provenance/ARTIFACTS.sha256   # macOS
sha256sum -c provenance/ARTIFACTS.sha256       # Linux
```

The manifest pins the manuscript, the four figures, the seven engines, the eight
logs, and the Lean sources.
