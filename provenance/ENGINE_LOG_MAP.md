# Engine → log map (authoritative chain)

All seven engines are single-file, zero-dependency Rust (`rustc -O`, std only). The
eight logs are the **unmodified stdout** of the runs below; do not edit them.

| # | Engine (`src/`) | Log (`logs/`) | Archived runtime | Compiler warnings |
|---:|---|---|---:|---:|
| 1 | `e8_phase3_cosmology.rs` (Phase 3.2) | `e8_phase3_cosmology.log` | 1.43 s | 0 |
| 2 | `e8_phase3_cosmology.rs --planck-fits …` (Phase 3.2 FITS) | `phase3_planck_fits.log` | 1.76 s | 0 |
| 3 | `e8_phase6_expanding_s3.rs` (Phase 6.2) | `e8_phase6_expanding_s3.log` | 16.45 s | 2 |
| 4 | `e8_paper4_t1_phenomenology_audits.rs` (P4-T1) | `paper4_t1_phenomenology_audits.log` | 0.70 s | 0 |
| 5 | `e8_paper4_t2_referee_audits.rs` (P4-T2) | `paper4_t2_referee_audits.log` | 0.83 s | 0 |
| 6 | `e8_paper4_t3_v3_audits.rs` (P4-T3) | `paper4_t3_v3_audits.log` | 0.04 s | 0 |
| 7 | `e8_paper4_t4_final_checks.rs` (P4-T4) | `paper4_t4_final_checks.log` | 0.097 s | 0 |
| 8 | `e8_paper4_t5_dual_referee_audits.rs` (P4-T5) | `paper4_t5_dual_referee_audits.log` | 0.408 s | 0 |

## Exact commands

```bash
rustc -O src/e8_phase3_cosmology.rs -o /tmp/e8_phase3_cosmology
rustc -O src/e8_phase6_expanding_s3.rs -o /tmp/e8_phase6_expanding_s3
rustc -O src/e8_paper4_t1_phenomenology_audits.rs -o /tmp/p4t1
rustc -O src/e8_paper4_t2_referee_audits.rs -o /tmp/p4t2
rustc -O src/e8_paper4_t3_v3_audits.rs -o /tmp/p4t3
rustc -O src/e8_paper4_t4_final_checks.rs -o /tmp/p4t4
rustc -O src/e8_paper4_t5_dual_referee_audits.rs -o /tmp/p4t5

/tmp/e8_phase3_cosmology > /tmp/e8_phase3_cosmology.out
/tmp/e8_phase6_expanding_s3 > /tmp/e8_phase6_expanding_s3.out
/tmp/p4t1 > /tmp/p4t1.out
/tmp/p4t2 > /tmp/p4t2.out
/tmp/p4t3 > /tmp/p4t3.out
/tmp/p4t4 > /tmp/p4t4.out
/tmp/p4t5 > /tmp/p4t5.out

# Planck 2018 PR3 FITS blind test (map not redistributed; public Planck Legacy Archive)
/tmp/e8_phase3_cosmology --planck-fits data/COM_CMB_IQU-smica-nosz_2048_R3.00_full.fits \
  > /tmp/phase3_planck_fits.out
```

Compare (never overwrite the archived logs):

```bash
diff <(sed -E 's/(total wall time )[0-9.]+s/\1<T>s/' /tmp/p4t1.out) \
     <(sed -E 's/(total wall time )[0-9.]+s/\1<T>s/' logs/paper4_t1_phenomenology_audits.log)
```

## Determinism notes

* All five Paper 4 logs are byte-identical to a fresh run **except** for the final
  `[p4-tN] COMPLETE, total wall time …` line. When the self-reported time happens
  to match, the log can be reproduced byte-identically; otherwise only that line
  changes.
* The two Phase logs differ from a fresh run only in printed timing values
  (mesh construction, Monte-Carlo, and total elapsed times).
* CI normalises the `total wall time …` line, then requires a byte-exact diff for
  all five Paper 4 logs.

## Provenance rules

`tools/verify_paper4_numbers.py` applies this priority order when a number appears
in several logs:

```
paper4_t5_dual_referee_audits.log
> paper4_t4_final_checks.log
> paper4_t3_v3_audits.log
> paper4_t2_referee_audits.log
> paper4_t1_phenomenology_audits.log
> phase3_planck_fits.log
> e8_phase6_expanding_s3.log
> e8_phase3_cosmology.log
```

SHA-256 digests for all eight logs are in `provenance/ARTIFACTS.sha256`.
