# NuFIT 6.0 official data

These are the four official NuFIT 6.0 $\Delta\chi^2$ tables and the release notes,
copied unmodified from the NuFIT collaboration website for reproducibility of
Paper 4's flavor audits.

## Source

* Project: **NuFIT 6.0** — *Three-neutrino fit based on data available in September 2024*
* Website: <https://www.nu-fit.org>
* Paper: I. Esteban, M. C. Gonzalez-Garcia, M. Maltoni, I. Martinez-Soler,
  J. P. Pinheiro, T. Schwetz, [arXiv:2410.05380](https://arxiv.org/abs/2410.05380)
* Release notes: <https://www.nu-fit.org/sites/default/files/v60.release-notes.pdf>

| File | Content | Official URL |
|---|---|---|
| `v60.release-TBoff-IO.txt.xz` | inverted ordering, without Super-K | <https://www.nu-fit.org/sites/default/files/v60.release-TBoff-IO.txt.xz> |
| `v60.release-TBoff-NO.txt.xz` | normal ordering, without Super-K | <https://www.nu-fit.org/sites/default/files/v60.release-TBoff-NO.txt.xz> |
| `v60.release-TByes-IO.txt.xz` | inverted ordering, with Super-K | <https://www.nu-fit.org/sites/default/files/v60.release-TByes-IO.txt.xz> |
| `v60.release-TByes-NO.txt.xz` | normal ordering, with Super-K | <https://www.nu-fit.org/sites/default/files/v60.release-TByes-NO.txt.xz> |
| `v60.release-notes.pdf` | official release notes and table description | <https://www.nu-fit.org/sites/default/files/v60.release-notes.pdf> |

## Integrity

```bash
shasum -a 256 -c SHA256SUMS     # macOS
sha256sum -c SHA256SUMS         # Linux
```

The SHA-256 digests are recorded in [`SHA256SUMS`](SHA256SUMS) and were computed on
the files as downloaded on 2026-12-06.

## Decompress

```bash
xz -dk v60.release-TBoff-IO.txt.xz   # keeps the .xz and writes the .txt
xz -dc v60.release-TByes-NO.txt.xz | head
```

## Citation and terms

The NuFIT tables are the work of the NuFIT collaboration. They are redistributed
here unmodified for reproducibility, subject to the collaboration's terms. If you
use them, cite both the NuFIT 6.0 paper and the NuFIT website.
