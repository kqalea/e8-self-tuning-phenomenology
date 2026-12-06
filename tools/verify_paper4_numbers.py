#!/usr/bin/env python3
"""Provenance checker for Paper 4 v5: every quoted number must trace to an archived log.

The manuscript is `paper/paper_4.tex` (v5).  Each check below names one quantity,
the authoritative execution log and the exact substring that produced it, the
numeric value the manuscript claims, the LaTeX literal the manuscript must contain,
and a rounding-aware tolerance (relative, or an absolute last-digit bound for one
derived quantity).  A check fails when

  * the log substring is missing,
  * the manuscript literal is missing, or
  * the logged value and the manuscript literal disagree beyond the tolerance.

Source priority (highest first) follows the v5 audit chain:

  paper4_t5_dual_referee_audits.log > paper4_t4_final_checks.log >
  paper4_t3_v3_audits.log > paper4_t2_referee_audits.log >
  paper4_t1_phenomenology_audits.log > phase3_planck_fits.log,
  e8_phase6_expanding_s3.log, e8_phase3_cosmology.log

For a quantity repeated in several logs, the check cites the highest-priority log
that states it directly.  The three group-6 logs cover different audits; each check
cites the log that the manuscript names for that audit (e8_phase3_cosmology.log for
the LIV/S-duality interface, phase3_planck_fits.log for the Planck TT blind null).  A handful of values requested for coverage are present in
the audit logs but deliberately *not* quoted by the v5 manuscript (superseded,
intermediate, or alternative-normalisation rows).  Those are verified as log
provenance and reported as "log-only"; they are not manuscript claims and do not
fail the run.  Pass --strict to turn them into failures.

Cross-paper version strings and Zenodo DOIs have no execution-log source; they are
checked against the project handoff table provenance/HANDOFF_2026_12_06.md.

Run from the repository root:
    python3 tools/verify_paper4_numbers.py
    python3 tools/verify_paper4_numbers.py --strict
"""

import io
import math
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TEX_PATH = os.path.join(ROOT, "paper", "paper_4.tex")
HANDOFF_PATH = os.path.join(ROOT, "provenance", "HANDOFF_2026_12_06.md")

# key -> (display name, filename); the order is the provenance priority.
LOGS = [
    ("t5", "paper4_t5_dual_referee_audits.log"),
    ("t4", "paper4_t4_final_checks.log"),
    ("t3", "paper4_t3_v3_audits.log"),
    ("t2", "paper4_t2_referee_audits.log"),
    ("t1", "paper4_t1_phenomenology_audits.log"),
    ("p3", "phase3_planck_fits.log"),
    ("p6", "e8_phase6_expanding_s3.log"),
    ("p3c", "e8_phase3_cosmology.log"),
]

for _required in (TEX_PATH, HANDOFF_PATH):
    if not os.path.exists(_required):
        print(f"FAIL missing source: {_required}")
        sys.exit(1)

TEX = io.open(TEX_PATH, encoding="utf-8").read()
HANDOFF = io.open(HANDOFF_PATH, encoding="utf-8").read()
TEX_LINES = TEX.count("\n") + 1

_TEXT = {}
for _key, _name in LOGS:
    _path = os.path.join(ROOT, "logs", _name)
    if not os.path.exists(_path):
        print(f"FAIL missing log: {_path}")
        sys.exit(1)
    _TEXT[_key] = io.open(_path, encoding="utf-8").read()


# ---------------------------------------------------------------------------
# numeric helpers
# ---------------------------------------------------------------------------
NUM_RE = re.compile(r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?")
SCI_RE = re.compile(r"([-+]?\d+(?:\.\d+)?)\s*\\times\s*10\^\{(-?\d+)\}")
POW10_RE = re.compile(r"(?<![\d.])10\^\{(-?\d+)\}")


def _clean(s):
    """Remove LaTeX-only number decorations (thousands separators, thin spaces)."""
    return s.replace("{,}", "").replace("\\,", "").replace("\\!", "")


def log_number(sub):
    """Last numeric token of a log snippet (the value the line is reporting)."""
    found = NUM_RE.findall(_clean(sub))
    return float(found[-1]) if found else None


def tex_number(lit):
    """First numeric value of a LaTeX literal, honouring m\\times 10^{n} and 10^{n}."""
    s = _clean(lit)
    m = SCI_RE.search(s)
    if m:
        return float(m.group(1)) * 10.0 ** int(m.group(2))
    m = POW10_RE.search(s)
    if m:
        return 10.0 ** int(m.group(1))
    m = NUM_RE.search(s)
    return float(m.group()) if m else None


def agree(a, b, tol):
    """Rounding-aware comparison: relative tolerance, or absolute if tol < 0."""
    if a is None or b is None:
        return False
    if tol < 0:
        return abs(a - b) <= -tol + 1e-15
    return abs(a - b) <= tol * max(abs(a), abs(b), 1e-300) + 1e-15


def line_of(text, sub):
    return text.count("\n", 0, text.index(sub)) + 1


def z_two_sided(delta_chi2):
    """Two-sided Gaussian equivalent Z solving 2Q(Z) = exp(-dchi2/2)."""
    p = math.exp(-delta_chi2 / 2.0)
    lo, hi = 0.0, 40.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if math.erfc(mid / math.sqrt(2.0)) < p:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# check table
#
# (label, log key, log substring, claimed value or None, manuscript literal or
#  None, relative tolerance)
#
# `claimed` is the value the cited log line must carry (a guard against citing the
# wrong line); the same value is then compared with the manuscript literal parsed
# from the LaTeX.  The tolerance is relative unless negative, in which case it is an
# absolute half-unit-in-the-last-quoted-digit bound (used for the one derived
# quantity quoted to a fixed number of decimals).  A None `claimed` marks an
# exact-token check (counts, ratios).  A None manuscript literal marks a log-only
# provenance row.
# ---------------------------------------------------------------------------
CHECKS = [
    # ------------------------------------------------------------------
    # Canonical D6: kappa, M_lat, compressibility, breathing mode, contact
    # ------------------------------------------------------------------
    ("kappa_SM = 3.566", "t4", "kappa_SM = 3.566 ", 3.566,
     r"= 3.566$", 1e-4),
    ("M_lat^(D6) = 3.424e18 GeV", "t4", "M_lat = 3.4237e18 GeV", 3.4237e18,
     r"\Mlat^{(D_6)} = 3.424\times 10^{18}", 1e-3),
    ("pure SM N_eff = 118", "t1", "-> N_eff = 118", 118.0,
     r"\implies N_{\mathrm{eff}} = 118", 1e-9),
    ("fermion band lower edge 2.805 -> 2.80", "t1", "lower band edge (2.805)",
     2.805, r"[2.80, 4.73]", 3e-3),
    ("fermion band upper edge 4.734 -> 4.73", "t1", "eta = 2 lands at 4.734",
     4.734, r"4.73]$", 3e-3),
    ("chi_q,SM^-1/M_P^4 = 0.048081", "t4", "1/(18 x 0.048081)", 0.048081,
     r"\mathbf{0.048081\,\MP^4}", 1e-4),
    ("PS-3 branch (i) chi_q^-1/M_P^4 = 0.019954", "t4", "0.019954 |", 0.019954,
     r"\mathbf{0.019954}", 1e-4),
    ("PS-3 branch (ii) chi_q^-1/M_P^4 = 0.007590", "t4", "0.007590 |", 0.007590,
     r"\mathbf{0.007590}", 1e-4),
    ("(26/31)^5 = 0.415010", "t2", "0.415010  |", 0.415010, "0.415010", 1e-5),
    ("omega_breath SM = 1.6437e19 GeV", "t4", "omega_SM = 1.6437e19 GeV", 1.6437e19,
     r"1.644\times 10^{19}", 1e-3),
    ("omega_breath PS-3 (i) = 1.0589e19 GeV", "t4", "|   1.0589e19", 1.0589e19,
     r"1.059\times 10^{19}", 1e-3),
    ("omega_breath PS-3 (ii) = 6.5308e18 GeV", "t4", "|   6.5308e18", 6.5308e18,
     r"6.531\times 10^{18}", 1e-3),
    ("omega/M_lat SM = 4.8009", "t4", "= 4.8009 M_lat", 4.8009,
     r"4.801\,\Mlat", 2e-3),
    ("omega/M_lat PS-3 (i) = 3.6876", "t4", "|     3.6876", 3.6876,
     r"3.688\,\Mlat^{(i)}", 2e-3),
    ("omega/M_lat PS-3 (ii) = 2.8960", "t4", "|     2.8960", 2.8960,
     r"2.896\,\Mlat^{(ii)}", 2e-3),
    ("omega/M_lat analytic cross-check 2.8945", "t4", "6.62 sqrt(52/272) = 2.8945",
     2.8945, r"$2.895$ vs.~$2.896$", 5e-4),
    ("spinodal ratio q_spin/q_0 = 64/125", "t3", "q_spin/q_0 = 64/125 = (4/5)^3",
     None, "64/125", 0.0),
    ("spinodal ratio = 0.512", "t3", "= 0.512000", 0.512, r"= 0.512$", 1e-6),
    ("spinodal collapse 0.22314 e-folds", "t3", "N = ln(a_spin/a_0) = 0.22314355 e-folds",
     0.22314355, r"\mathbf{0.22314}", 5e-4),
    ("contact operator SM 1.1555 M_P^-4", "t4", "= 1.1555 M_P", 1.1555,
     r"1.16\,\MP^{-4}\,T^2", 5e-3),
    ("contact operator PS-3 (i) 2.7842 M_P^-4", "t4", "= 2.7842 M_P", 2.7842,
     r"2.78\,\MP^{-4}\,T^2", 5e-3),
    ("contact operator PS-3 (ii) 7.3193 M_P^-4", "t4", "= 7.3193 M_P", 7.3193,
     r"7.32\,\MP^{-4}\,T^2", 5e-3),
    # ------------------------------------------------------------------
    # Exact (pi/4) d=6 proton decay, thresholds, threshold Monte Carlo
    # ------------------------------------------------------------------
    ("template tau_p = 6.9462e35 yr", "t5", "P4-T4 numeric template (6.9462e35 yr)",
     6.9462e35, r"6.95\times 10^{35}", 1e-3),
    ("T5 central Aoki W0 SU(5) 3.8278e35 yr", "t5", "|  3.8278e35", 3.8278e35,
     r"3.83\times 10^{35}", 1e-3),
    ("T5 central Aoki W0 SO(10) 2.4177e35 yr", "t5", "|  2.4177e35", 2.4177e35,
     r"2.42\times 10^{35}", 1e-3),
    ("T5 central BChPT SU(5) 3.0186e35 yr", "t5", "|  3.0186e35", 3.0186e35,
     r"3.02\times 10^{35}", 1e-3),
    ("T5 central BChPT SO(10) 1.9066e35 yr", "t5", "|  1.9066e35", 1.9066e35,
     r"1.91\times 10^{35}", 2e-3),
    ("Config A: 26 active mass ratios", "t5", "-> 26 active mass ratios", None,
     r"$26$ active physical mass ratios", 0.0),
    ("Config B: 31 active mass ratios", "t5", "-> 31 active mass ratios", None,
     r"$31$-ratio Configuration~B", 0.0),
    ("Config A median 3.6953e35 yr", "t5", "|         3.6953e35", 3.6953e35,
     r"3.70\times 10^{35}", 3e-3),
    ("Config A median 2.3340e35 yr", "t5", "|         2.3340e35", 2.3340e35,
     r"2.33\times 10^{35}", 3e-3),
    ("Config A median 2.9141e35 yr", "t5", "|         2.9141e35", 2.9141e35,
     r"2.91\times 10^{35}", 3e-3),
    ("Config A median 1.8406e35 yr", "t5", "|         1.8406e35", 1.8406e35,
     r"1.84\times 10^{35}", 3e-3),
    ("Config A 95% lower 4.2440e34 yr", "t5", "4.2440e34,", 4.2440e34,
     r"[4.24\times 10^{34}", 3e-3),
    ("Config A 95% upper 2.8609e36 yr", "t5", "2.8609e36]", 2.8609e36,
     r"2.86\times 10^{36}]", 3e-3),
    ("Config A 95% lower 2.6806e34 yr", "t5", "2.6806e34,", 2.6806e34,
     r"[2.68\times 10^{34}", 3e-3),
    ("Config A 95% upper 1.8070e36 yr", "t5", "1.8070e36]", 1.8070e36,
     r"1.81\times 10^{36}]", 3e-3),
    ("Config A 95% lower 3.3469e34 yr", "t5", "3.3469e34,", 3.3469e34,
     r"[3.35\times 10^{34}", 3e-3),
    ("Config A 95% upper 2.2561e36 yr", "t5", "2.2561e36]", 2.2561e36,
     r"2.26\times 10^{36}]", 3e-3),
    ("Config A 95% lower 2.1139e34 yr", "t5", "2.1139e34,", 2.1139e34,
     r"[2.11\times 10^{34}", 3e-3),
    # 1.4250 rounds to 1.43 at the manuscript's three significant figures, which is
    # 3.5e-3 away: use the half-unit-in-the-last-digit bound (5e-3), not 3e-3.
    ("Config A 95% upper 1.4250e36 yr", "t5", "1.4250e36]", 1.4250e36,
     r"1.43\times 10^{36}]", 5e-3),
    ("Super-K count 995/1000", "t5", "995/1000", None, "995/1000", 0.0),
    ("Super-K count 983/1000", "t5", "983/1000", None, "983/1000", 0.0),
    ("Super-K count 991/1000", "t5", "991/1000", None, "991/1000", 0.0),
    ("Super-K count 963/1000", "t5", "963/1000", None, "963/1000", 0.0),
    ("Super-K CP lower 98.8371", "t5", "98.8371,", 98.8371, r"98.8371\%", 1e-6),
    ("Super-K CP upper 99.8375", "t5", "99.8375]", 99.8375, r"99.8375\%", 1e-6),
    ("Super-K CP lower 97.2921", "t5", "97.2921,", 97.2921, r"97.2921\%", 1e-6),
    ("Super-K CP upper 99.0066", "t5", "99.0066]", 99.0066, r"99.0066\%", 1e-6),
    ("Super-K CP lower 98.2984", "t5", "98.2984,", 98.2984, r"98.2984\%", 1e-6),
    ("Super-K CP upper 99.5877", "t5", "99.5877]", 99.5877, r"99.5877\%", 1e-6),
    ("Super-K CP lower 94.9359", "t5", "94.9359,", 94.9359, r"94.9359\%", 1e-6),
    ("Super-K CP upper 97.3817", "t5", "97.3817]", 97.3817, r"97.3817\%", 1e-6),
    ("abstract CP span 94.94%", "t5", "94.9359,", 94.9359, r"94.94\%", 1e-4),
    ("abstract CP span 99.84%", "t5", "99.8375]", 99.8375, r"99.84\%", 1e-4),
    ("Hyper-K count 190/1000", "t5", "190/1000", None, "190/1000", 0.0),
    ("Hyper-K count 296/1000", "t5", "296/1000", None, "296/1000", 0.0),
    ("Hyper-K count 241/1000", "t5", "241/1000", None, "241/1000", 0.0),
    ("Hyper-K count 372/1000", "t5", "372/1000", None, "372/1000", 0.0),
    ("Hyper-K CP lower 16.6127", "t5", "16.6127,", 16.6127, r"16.6127\%", 1e-6),
    ("Hyper-K CP upper 21.5714", "t5", "21.5714]", 21.5714, r"21.5714\%", 1e-6),
    ("Hyper-K CP lower 26.7842", "t5", "26.7842,", 26.7842, r"26.7842\%", 1e-6),
    ("Hyper-K CP upper 32.5364", "t5", "32.5364]", 32.5364, r"32.5364\%", 1e-6),
    ("Hyper-K CP lower 21.4786", "t5", "21.4786,", 21.4786, r"21.4786\%", 1e-6),
    ("Hyper-K CP upper 26.8748", "t5", "26.8748]", 26.8748, r"26.8748\%", 1e-6),
    ("Hyper-K CP lower 34.1957", "t5", "34.1957,", 34.1957, r"34.1957\%", 1e-6),
    ("Hyper-K CP upper 40.2799", "t5", "40.2799]", 40.2799, r"40.2799\%", 1e-6),
    # log-only: values requested for coverage that the v5 manuscript does not quote
    ("omega/M_lat withdrawn pairing 4.6956", "t4", "would give 4.6956 M_lat",
     4.6956, None, 1e-6),
    ("log-only: phase-space tau_p 7.2429e35", "t3", "0.959039 |    7.2429e35",
     7.2429e35, None, 1e-6),
    ("log-only: phase-space x V_ud^2 tau_p 7.6317e35", "t3",
     "0.910191 |    7.6317e35", 7.6317e35, None, 1e-6),
    # t3 is the direct source of this normalisation row; the identical number in
    # t5 belongs to a different normalisation (BChPT SO(10) central lifetime).
    ("log-only: phase-space x (1+|V_ud|^2)^2 tau_p 1.9066e35", "t3",
     "3.643250 |    1.9066e35", 1.9066e35, None, 1e-6),
    ("log-only: Dynkin median M_PS 1.128e11", "t2", "M_PS (GeV)    |     1.128e11",
     1.128e11, None, 1e-6),
    ("log-only: Dynkin median M_GUT 9.323e15", "t2", "M_GUT (GeV)   |     9.323e15",
     9.323e15, None, 1e-6),
    ("log-only: Dynkin median alpha_GUT^-1 41.410", "t2",
     "alpha_GUT^-1  |       41.410", 41.410, None, 1e-6),
    ("log-only: Dynkin median tau_p 6.557e35", "t4", "P4-T2 6.557e35",
     6.557e35, None, 1e-6),
    ("log-only: template Super-K 0.9990", "t3", "999/1000 | 0.99900",
     0.999, None, 1e-6),
    ("log-only: template window 0.6360", "t3", "636/1000 | 0.63600",
     0.636, None, 1e-6),
    ("log-only: template Super-K CP lower 99.4441", "t4", "[ 99.4441,",
     99.4441, None, 1e-6),
    ("log-only: template Super-K CP upper 99.9975", "t4", "99.9975]",
     99.9975, None, 1e-6),
    ("log-only: template window CP lower 60.5313", "t4", "[ 60.5313,",
     60.5313, None, 1e-6),
    ("log-only: template window CP upper 66.5884", "t4", "66.5884]",
     66.5884, None, 1e-6),
    # ------------------------------------------------------------------
    # NuFIT 6.0 strict max-of-marginals and NLO robustness
    # ------------------------------------------------------------------
    ("NuFIT no-SK s23^2 = 0.561 note", "t3", "no-SK best fit is s23^2 = 0.561",
     0.561, r"= 0.561^{+.012}_{-.015}", 1e-6),
    ("strict bound GR2 (D10) 4.2644", "t4", "0.0012 |              4.2644",
     4.2644, r"$\ge 4.26$", 2e-3),
    ("strict bound TBM (A4) 4.5573", "t4", "0.0012 |              4.5573",
     4.5573, r"$\ge 4.56$", 2e-3),
    ("strict bound GR1 (A5) 5.2749", "t5", "|  -0.032107 |    5.2749",
     5.2749, r"$\ge 5.27$", 2e-3),
    ("strict bound HG (D12) 5.3012", "t4", "0.0012 |              5.3012",
     5.3012, r"$\ge 5.30$", 2e-3),
    ("strict bound GR1 upper 24.2000", "t5", "|  24.2000 |          24.2000",
     24.2000, r"\ge 24.20", 1e-4),
    ("strict bound GR1-TM2 5.1314", "t4", "|       5.1314 |",
     5.1314, r"$\ge 5.13$", 2e-3),
    ("2-dof p = 5.5596e-6", "t5", "p = 5.5596e-6", 5.5596e-6,
     r"5.56\times 10^{-6}", 1e-3),
    ("Z_two = 4.542480", "t5", "Z_two = 4.542480", 4.542480, r"4.54\sigma", 1e-3),
    ("Z_one = 4.394178", "t5", "Z_one = 4.394178", 4.394178, r"4.39\sigma", 2e-3),
    ("LO s13^2 = 0 Delta chi^2 1774.3700", "t4", "NO +SK  1774.3700", 1774.3700,
     "1774.4", 1e-4),
    ("LO s13^2 = 0 no-SK 1768.9387", "t4", "NO no-SK  1768.9387", 1768.9387,
     "1768.9", 1e-4),
    ("exact Cabibbo Delta chi^2 29.8617", "t4", "NO +SK    29.8617", 29.8617,
     "29.86", 1e-4),
    ("exact Cabibbo no-SK 31.1403", "t4", "NO no-SK    31.1403", 31.1403,
     "31.14", 1e-4),
    # NLO s23^2 boxes
    ("NLO strict s23^2 lower 0.470829", "t5", "| [0.470829,", 0.470829,
     r"[0.4708, 0.5067]", 5e-4),
    ("NLO strict s23^2 upper 0.506672", "t5", ", 0.506672]", 0.506672,
     r"0.5067]$", 5e-4),
    ("NLO CKM-like s23^2 lower 0.447666", "t5", "62208 | [0.447666,", 0.447666,
     r"[0.4477, 0.5297]", 5e-4),
    ("NLO CKM-like s23^2 upper 0.529688", "t5", "| [0.447666, 0.529688]",
     0.529688, r"0.5297]}", 5e-4),
    ("NLO symmetric s23^2 lower 0.447666", "t5", "103680 | [0.447666,", 0.447666,
     r"[0.4477, 0.5305]", 5e-4),
    ("NLO symmetric s23^2 upper 0.530471", "t5", "| [0.447666, 0.530471]",
     0.530471, r"0.5305]$", 5e-4),
    ("NLO loose s23^2 lower 0.435226", "t5", "124416 | [0.435226,", 0.435226,
     r"[0.4352, 0.5434]", 5e-4),
    ("NLO loose s23^2 upper 0.543446", "t5", "| [0.435226, 0.543446]", 0.543446,
     r"0.5434]$", 5e-4),
    # NLO delta_CP boxes
    ("NLO strict delta_CP lower 277.354", "t5", "| [ 277.354,", 277.354,
     r"[277.4^\circ", 5e-4),
    ("NLO strict delta_CP upper 297.426", "t5", ",  297.426]", 297.426,
     r"297.4^\circ]", 5e-4),
    ("NLO CKM-like delta_CP lower 284.504", "t5", "| [ 284.504,", 284.504,
     r"[284.5^\circ", 5e-4),
    ("NLO CKM-like delta_CP upper 289.911", "t5", ",  289.911]", 289.911,
     r"289.9^\circ]", 5e-4),
    ("NLO symmetric delta_CP lower 265.007", "t5", "| [ 265.007,", 265.007,
     r"[265.0^\circ", 5e-4),
    ("NLO symmetric delta_CP upper 312.926", "t5", ",  312.926]", 312.926,
     r"312.9^\circ]", 5e-4),
    ("NLO loose delta_CP lower 257.739", "t5", "| [ 257.739,", 257.739,
     r"[257.7^\circ", 5e-4),
    ("NLO loose delta_CP upper 323.259", "t5", ",  323.259]", 323.259,
     r"323.3^\circ]", 5e-4),
    ("NLO upper-branch minimum 13.1848", "t5", "|   13.1848 |", 13.1848,
     r"\ge 13.18", 1e-3),
    ("NLO upper-branch Z_two 3.201", "t5", "Z_two = 3.201,", 3.201,
     r"3.20\sigma", 1e-3),
    ("pure eps23 = 2.3: s23^2 0.529682", "t5", "| 0.529682 |", 0.529682,
     "0.5297", 5e-4),
    ("pure eps23 = 2.3: delta_CP 287.8914", "t5", "|          287.8914 |",
     287.8914, "287.89", 5e-4),
    ("TM2 max |Delta s12^2| = 1.110e-16", "t5",
     "max |Delta s12^2| = 1.110e-16", 1.110e-16, r"1.11\times 10^{-16}", 1e-3),
    ("TM2 eps13 <= 0.2 deg shift 2.225e-3", "t5",
     "max |Delta s12^2| = 2.225e-3", 2.225e-3, r"2.23\times 10^{-3}", 5e-3),
    ("TM2 eps13 <= 1.0 deg shift 1.117e-2", "t5", "= 1.117e-2", 1.117e-2,
     r"1.12\times 10^{-2}", 5e-3),
    ("TM2 s12^2 = 0.282654", "t5", "s12^2 = 0.282654", 0.282654,
     r"= 0.282654", 1e-6),
    # ------------------------------------------------------------------
    # Section 3: Einstein-frame minimum, Cassini, BBN, mirror wall
    # ------------------------------------------------------------------
    ("U_E(q*)/Delta V = 0.9291", "t5", "U_E(q*)/Delta V = 0.9291096486",
     0.9291096486, "0.9291", 1e-4),
    ("Jordan-frame rho_vac/Delta V = 1.0700", "t5",
     "rho_vac(q*)/Delta V = 1.0700", 1.0700, "1.0700", 1e-6),
    ("K(q*)^2 = 1.1516401769", "t5", "= 1.1516401769", 1.1516401769,
     r"= 1.1516", 1e-4),
    ("m_phi r_AU SM 1.246e46", "t2", "1.201e-35 |   1.246e46", 1.246e46,
     r"1.25\times 10^{46}", 5e-3),
    ("m_phi r_AU PS-3 (i) 8.028e45", "t4", "0.9461 |   8.028e45", 8.028e45,
     r"8.03\times 10^{45}", 1e-3),
    ("m_phi r_AU PS-3 (ii) 4.951e45", "t4", "0.7430 |   4.951e45", 4.951e45,
     r"4.95\times 10^{45}", 1e-3),
    ("Delta N_eff low-T slope 7.40320", "t2", "low T -> 7.40320", 7.40320,
     r"7.4032\,x^4", 1e-6),
    ("mirror bound x < 0.4654 (0.7 MeV)", "t2", "x < 0.4654", 0.4654,
     r"\mathbf{0.4654}", 1e-6),
    ("mirror bound x < 0.4487 (0.1 MeV/CMB)", "t2", "x < 0.4487", 0.4487,
     r"\mathbf{0.4487}", 1e-6),
    ("mirror bound x < 0.3000 (CMB-S4)", "t2", "x < 0.3000", 0.3000,
     r"\mathbf{0.3000}", 1e-6),
    ("dual-wall C1 sharp 0.672000", "t4", "sharp 0.672000,", 0.672000,
     "0.6720", 1e-4),
    ("dual-wall C1 smooth 5.520366", "t4", "smooth 5.520366", 5.520366,
     "5.5204", 1e-4),
    ("dual-wall smooth-sharp +1.3085 layers", "t4", "= +1.3085 layers",
     1.3085, r"+1.308$", 1e-3),
    ("dual-wall UV feedback -0.158 layers", "t2", "shift = -0.158 layers",
     -0.158, r"$-0.158$", 1e-6),
    ("dual-wall D_min 22.6805 layers", "t4", "D_min = 22.6805 layers", 22.6805,
     "22.68", 1e-3),
    ("dual-wall D_min 13.5922 layers", "t4", "D_min = 13.5922", 13.5922,
     "13.59", 1e-3),
    # ------------------------------------------------------------------
    # LIV / S-duality interface (e8_phase3_cosmology.log; group-6 companion)
    # ------------------------------------------------------------------
    ("tree-level |eta_1| < 1e-16", "p3c", "|η_1| < 1.0e-16", 1e-16,
     r"< 10^{-16}", 1e-6),
    ("historical Icosian E_QG,2 = 1.254e19 GeV", "p3c", "|      1.254e19 |",
     1.254e19, r"1.254\times 10^{19}", 1e-6),
    ("S-duality residual 6.69e-16", "p3c", "= 6.69e-16", 6.69e-16,
     r"6.69\times 10^{-16}", 1e-6),
    ("T-duality residual 2.58e-15", "p3c", "= 2.58e-15", 2.58e-15,
     r"2.58\times 10^{-15}", 1e-6),
    ("ln Theta_E8 = 561.933515", "p3c", "= 561.933515", 561.933515,
     "561.933515", 1e-9),
    ("Fermi-LAT E_QG,1 > 7.6 M_P", "p3c", "Fermi (>7.6 E_P)", 7.6,
     r"7.6\,\MP", 1e-6),
    ("LHAASO E_QG,1 > 8.2 M_P", "p3c", "LHAASO (>8.2 E_P)", 8.2,
     r"8.2\,\MP", 1e-6),
    # ------------------------------------------------------------------
    # Planck 2018 TT blind null and closed S^3 checks
    # ------------------------------------------------------------------
    ("Planck TT p_MC = 0.7512", "p3", "千次 MC p = 0.7512", 0.7512,
     r"\mathbf{0.751 \pm 0.014}", 1e-3),
    ("Planck TT analytic p = 0.7412", "p3", "解析 p = 0.7412", 0.7412,
     "analytic } 0.741", 1e-3),
    ("Planck TT Z_coh = -1.60", "p3", "Z_coh = -1.60σ", -1.60,
     r"-1.60\sigma", 1e-6),
    ("Planck TT Z_coh p_MC = 0.1279", "p3", "千次 MC p = 0.1279", 0.1279,
     r"0.128 \pm 0.011", 1e-3),
    ("Planck TT Z_15 = +0.33", "p3", "Z_15 = +0.33σ", 0.33,
     r"+0.33\sigma", 1e-6),
    ("Planck TT Z_15 p = 0.7445", "p3", "p = 0.7445", 0.7445, "p = 0.745", 1e-3),
    ("Planck TT chi^2_7 = 4.33", "p3", "無號 χ²_7 =   4.33", 4.33,
     r"&= 4.33", 1e-6),
    ("Planck TT MC <chi^2_7> = 7.074", "p3", "=  7.074", 7.074, "7.074", 1e-6),
    ("Planck TT MC <chi^2_3> = 15.98", "p3", "=  15.98", 15.98, "15.98", 1e-6),
    ("shell/parity residual 9.14e-17", "p3", "= 9.14e-17", 9.14e-17,
     r"9.14\times 10^{-17}", 1e-6),
    ("Fit Set = 59 modes", "p3", "(59 自由模式", 59.0, r"$59$ modes", 1e-9),
    ("S^3 pool 53,401 points", "p6", "總格點 = 53401", 53401.0,
     r"53{,}401", 1e-9),
    ("S^3 R=6.00 cell count 14,160", "p6", "|     14160", 14160.0,
     r"14{,}160", 1e-9),
    ("S^3 volume error +0.26%", "p6", "|      +0.26%", 0.26, r"+0.26\%", 1e-6),
    ("S^3 divergence residual 4.84e-14", "p6", "|    4.84e-14", 4.84e-14,
     r"4.84\times 10^{-14}", 1e-6),
    ("live dS redshift 1.6996", "p6", "1.6996 |", 1.6996, "1.6996", 1e-6),
    ("live dS GR redshift 1.7222", "p6", "|   1.7222", 1.7222, "1.7222", 1e-6),
    ("n=2 redshift offset -1.31%", "p6", "|    -1.31%", -1.31,
     r"-1.31\%", 1e-6),
    ("n=4 redshift offset -4.42%", "p6", "|    -4.42%", -4.42,
     r"-4.42\%", 1e-6),
    ("conformal distance 0.9338x GR", "p6", "0.9338x", 0.9338,
     r"0.9338\times", 1e-6),
    # ------------------------------------------------------------------
    # log-only Planck Test B values requested for coverage
    # ------------------------------------------------------------------
    ("log-only: Planck TT Test B p_MC 0.8212", "p3", "千次 MC p = 0.8212",
     0.8212, None, 1e-6),
    ("log-only: Planck TT Test B Z_15 +0.05", "p3", "Z_15 = +0.05σ",
     0.05, None, 1e-6),
]

# papers in the handoff DOI table -> bibitem key in the manuscript
PAPER_KEYS = ["Paper1", "Paper2", "Paper3A", "Paper3B", "Paper5", "Paper6"]
PAPER_NAMES = {
    "Paper1": "Paper 1",
    "Paper2": "Paper 2",
    "Paper3A": "Paper 3A",
    "Paper3B": "Paper 3B",
    "Paper5": "Paper 5",
    "Paper6": "Paper 6",
}


# ---------------------------------------------------------------------------
# run
# ---------------------------------------------------------------------------
checked = 0
passed = 0
failures = []
logonly = []
notes = []
VERBOSE = "-v" in sys.argv[1:] or "--verbose" in sys.argv[1:]


def fail(label, expected, tex_lit, source, tex_line=None):
    failures.append({
        "label": label,
        "tex_line": tex_line,
        "expected": expected,
        "source": source,
    })


def run_check(label, key, log_sub, claimed, tex_lit, tol):
    global checked, passed
    checked += 1
    text = _TEXT[key]
    if log_sub not in text:
        fail(label, f"log substring missing: {log_sub!r}", tex_lit,
             f"logs/{dict(LOGS)[key]}")
        return
    log_line = line_of(text, log_sub)
    source = f"logs/{dict(LOGS)[key]}:{log_line}"
    if claimed is not None:
        logged = log_number(log_sub)
        if logged is None:
            fail(label, f"cannot parse logged number: {log_sub!r}", tex_lit, source)
            return
        if not agree(logged, claimed, tol):
            fail(label, f"logged {logged:.6g} != recorded {claimed:.6g}", tex_lit,
                 source)
            return
    if tex_lit is None:
        logonly.append((label, source, claimed))
        return
    if tex_lit not in TEX:
        fail(label, f"manuscript literal missing: {tex_lit!r}",
             tex_lit, source, None)
        return
    tex_line = line_of(TEX, tex_lit)
    if claimed is not None:
        claimed_tex = tex_number(tex_lit)
        if claimed_tex is None:
            fail(label, f"cannot parse manuscript number from {tex_lit!r}",
                 tex_lit, source, tex_line)
            return
        if not agree(claimed_tex, claimed, tol):
            fail(label,
                 f"manuscript {claimed_tex:.6g} vs log {claimed:.6g} "
                 f"(rel {abs(claimed_tex - claimed) / max(abs(claimed), 1e-300):.2e} "
                 f"> tol {tol:g})",
                 tex_lit, source, tex_line)
            return
        if VERBOSE:
            if tol < 0:
                unit = f"abs {abs(claimed_tex - claimed):.1e} tol {-tol:g}"
            else:
                rel = abs(claimed_tex - claimed) / max(abs(claimed), 1e-300)
                unit = f"rel {rel:.1e} tol {tol:g}"
            print(f"  ok  {label:58s} log {claimed:<15.10g} tex {claimed_tex:<15.10g} "
                  f"{unit}  [{source} | paper_4.tex:{tex_line}]")
    elif VERBOSE:
        print(f"  ok  {label:58s} exact token {tex_lit!r}  "
              f"[{source} | paper_4.tex:{tex_line}]")
    passed += 1


for _row in CHECKS:
    run_check(*_row)


def run_derived(label, value, tex_lit, tol, source):
    """A value recomputed from logged inputs, compared with a manuscript literal."""
    global checked, passed
    checked += 1
    if tex_lit not in TEX:
        fail(label, f"manuscript literal missing: {tex_lit!r}", tex_lit, source)
        return
    tex_line = line_of(TEX, tex_lit)
    got = tex_number(tex_lit)
    if got is None:
        fail(label, f"cannot parse manuscript number from {tex_lit!r}",
             tex_lit, source, tex_line)
        return
    if not agree(got, value, tol):
        fail(label, f"recomputed {value:.6g} vs manuscript {got:.6g}", tex_lit,
             source, tex_line)
        return
    if VERBOSE:
        if tol < 0:
            unit = f"abs {abs(got - value):.1e} tol {-tol:g}"
        else:
            rel = abs(got - value) / max(abs(value), 1e-300)
            unit = f"rel {rel:.1e} tol {tol:g}"
        print(f"  ok  {label:58s} derived {value:<15.10g} tex {got:<15.10g} "
              f"{unit}  [{source} | paper_4.tex:{tex_line}]")
    passed += 1


# derived 1: the Blind Set {16,...,28} contains sum(2l+1) = 315 modes.
_blind = re.search(r"Blind Set = \{([0-9,]+)\}", _TEXT["p3"])
if _blind is None:
    checked += 1
    fail("Blind Set mode count", "Blind Set not found in phase3_planck_fits.log",
         None, "logs/phase3_planck_fits.log")
else:
    _ells = [int(x) for x in _blind.group(1).split(",")]
    _modes = sum(2 * l + 1 for l in _ells)
    _src = f"logs/phase3_planck_fits.log:{line_of(_TEXT['p3'], _blind.group(0))}"
    run_derived("Blind Set = 315 modes (sum 2l+1)", _modes,
                r"= \mathbf{315}$ modes", 1e-12, _src)
    if "319 獨立模式" in _TEXT["p3"]:
        _mode_line = line_of(_TEXT["p3"], "319 獨立模式")
        notes.append(
            f"phase3_planck_fits.log:{_mode_line} headlines the Blind Set as '319 "
            "independent modes', while sum(2l+1) over {16,18,20,22,24,26,28} = 315; "
            "the v5 manuscript's 315 is arithmetically correct.")

# derived 2/3: +-5 deg delta_CP grid step -> two-sided Z band 4.48-4.58 sigma.
for _dchi, _tex_lit, _label in [
        (23.6365, r"4.48\sigma", "+5 deg grid step Z_two 4.48"),
        (24.5408, r"4.58\sigma", "-5 deg grid step Z_two 4.58")]:
    if f"{_dchi:g}" not in _TEXT["t5"]:
        checked += 1
        fail(_label, f"delta chi^2 {_dchi:g} missing from t5", _tex_lit,
             "logs/paper4_t5_dual_referee_audits.log")
        continue
    _src = f"logs/paper4_t5_dual_referee_audits.log:" \
           f"{line_of(_TEXT['t5'], f'{_dchi:g}')}"
    run_derived(_label, z_two_sided(_dchi), _tex_lit, 2e-3, _src)

# derived 4/5: Hyper-K window counts 185/1000 and 335/1000 -> 18.5% and 33.5%.
for _count, _tex_lit, _label in [
        (185, r"18.5\%", "Hyper-K window 185/1000 -> 18.5%"),
        (335, r"33.5\%", "Hyper-K window 335/1000 -> 33.5%")]:
    _token = f"{_count}/1000"
    if _token not in _TEXT["t5"]:
        checked += 1
        fail(_label, f"{_token} missing from t5", _tex_lit,
             "logs/paper4_t5_dual_referee_audits.log")
        continue
    _src = f"logs/paper4_t5_dual_referee_audits.log:" \
           f"{line_of(_TEXT['t5'], _token)}"
    run_derived(_label, 100.0 * _count / 1000.0, _tex_lit, 1e-6, _src)

# derived 6: (pi/4) prefactor is exactly 2x the (pi/8) prefactor.
_pi4 = "4.3337460102e1"
_pi8 = "2.1668730051e1"
if _pi4 in _TEXT["t5"] and _pi8 in _TEXT["t5"]:
    _src = f"logs/paper4_t5_dual_referee_audits.log:" \
           f"{line_of(_TEXT['t5'], _pi4)}"
    run_derived("(pi/4) prefactor = 2.000000x (pi/8)", float(_pi4) / float(_pi8),
                r"2.000000\times", 1e-9, _src)
else:
    checked += 1
    fail("(pi/4) prefactor = 2.000000x (pi/8)",
         "prefactor pair missing from t5", r"2.000000\times",
         "logs/paper4_t5_dual_referee_audits.log")

# derived 7: 0.415010 x 0.048081 = 0.019954 (branch (i) product quoted in v5).
if "0.415010" in _TEXT["t2"] and "0.048081" in _TEXT["t2"]:
    _src = f"logs/paper4_t2_referee_audits.log:" \
           f"{line_of(_TEXT['t2'], '0.415010')}"
    run_derived("branch (i): 0.415010 x 0.048081 = 0.019954",
                0.415010 * 0.048081, r"\mathbf{0.019954}", 1e-4, _src)
else:
    checked += 1
    fail("branch (i): 0.415010 x 0.048081 = 0.019954",
         "branch (i) factors missing from t2", r"\mathbf{0.019954}",
         "logs/paper4_t2_referee_audits.log")

# derived 8/9: the exact (pi/4) lifetimes are 1.81x-3.64x shorter than the template.
_t5 = _TEXT["t5"]
for _exact, _tex_lit, _label, _tol in [
        ("3.8278e35", r"1.81\times", "template/exact ratio 1.81", 3e-3),
        ("1.9066e35", r"3.64\times", "template/exact ratio 3.64", 2e-3)]:
    if "6.9462e35" in _t5 and _exact in _t5:
        _src = f"logs/paper4_t5_dual_referee_audits.log:" \
               f"{line_of(_t5, _exact)}"
        run_derived(_label, 6.9462e35 / float(_exact), _tex_lit, _tol, _src)
    else:
        checked += 1
        fail(_label, "template or exact lifetime missing from t5", _tex_lit,
             "logs/paper4_t5_dual_referee_audits.log")

# derived 10: the +-0.014 MC error is the binomial SE of p = 0.7512 over 1000 draws.
# The manuscript quotes it to three decimals, so the comparison uses half a unit in
# the last digit (5e-4 absolute), not a relative tolerance.
run_derived("Planck TT p_MC binomial SE = 0.014",
            math.sqrt(0.7512 * (1.0 - 0.7512) / 1000.0), r"\pm 0.014", -5e-4,
            "logs/phase3_planck_fits.log:130")

# ---------------------------------------------------------------------------
# cross-paper versions and Zenodo DOIs (no execution-log source; handoff table)
# ---------------------------------------------------------------------------
_BIB = {}
for _m in re.finditer(r"\\bibitem\{([^}]+)\}(.*?)(?=\\bibitem\{|\\end\{thebibliography\})",
                      TEX, re.S):
    _BIB[_m.group(1)] = _m.group(2)

_HANDOFF_ROWS = {}
for _lineno, _line in enumerate(HANDOFF.splitlines(), 1):
    _m = re.match(r"\|\s*(Paper\s+\d+[AB]?)\s*\|\s*(v\d+\.\d+\.\d+)\s*\|(.*?)\|(.*?)\|",
                  _line)
    if not _m:
        continue
    _name = re.sub(r"\s+", "", _m.group(1))          # "Paper 3A" -> "Paper3A"
    if _name not in PAPER_KEYS:
        continue
    _vdoi = re.search(r"10\.5281/zenodo\.\d+", _m.group(3))
    _cdoi = re.search(r"10\.5281/zenodo\.\d+", _m.group(4))
    _HANDOFF_ROWS[_name] = {
        "version": _m.group(2),
        "version_doi": _vdoi.group(0) if _vdoi else None,
        "concept_doi": _cdoi.group(0) if _cdoi else None,
        "line": _lineno,
    }

for _key in PAPER_KEYS:
    _name = PAPER_NAMES[_key]
    if _key not in _BIB or _key not in _HANDOFF_ROWS:
        checked += 1
        fail(f"{_name} DOI/version", "bibliography entry or handoff row missing",
             None, "provenance/HANDOFF_2026_12_06.md")
        continue
    _row = _HANDOFF_ROWS[_key]
    _bib_line = line_of(TEX, f"\\bibitem{{{_key}}}")
    _src = f"provenance/HANDOFF_2026_12_06.md:{_row['line']}"
    _body = _BIB[_key]

    checked += 1
    _lit = f"\\texttt{{{_row['version']}}}"
    if _lit in _body:
        passed += 1
        if VERBOSE:
            print(f"  ok  {_name + ' version ' + _row['version']:58s} "
                  f"exact token {_lit!r}  [{_src} | paper_4.tex:{_bib_line}]")
    else:
        fail(f"{_name} version {_row['version']}",
             f"citation must carry version {_row['version']}", _lit, _src,
             _bib_line)

    for _kind, _doi in (("version DOI", _row["version_doi"]),
                        ("concept DOI", _row["concept_doi"])):
        if not _doi:
            continue
        checked += 1
        _lit = f"\\texttt{{{_doi}}}"
        if _lit in _body:
            passed += 1
            if VERBOSE:
                print(f"  ok  {_name + ' ' + _kind:58s} "
                      f"exact token {_lit!r}  [{_src} | paper_4.tex:{_bib_line}]")
        else:
            fail(f"{_name} {_kind}", f"citation must carry {_doi}", _lit, _src,
                 _bib_line)

if "24858804" in HANDOFF and "草稿" in HANDOFF.split("24858804", 1)[1][:40]:
    notes.append(
        "The handoff table marks the Paper 6 version DOI 10.5281/zenodo.24858804 "
        "as an unpublished Zenodo draft; the v5 bibliography cites it as a live DOI.")

# ---------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------
strict = "--strict" in sys.argv[1:]
if strict:
    for _label, _src, _ in logonly:
        fail(_label, "log value is not quoted by the v5 manuscript", None, _src)

print(f"Paper 4 provenance check: {TEX_PATH}")
print(f"manuscript: {TEX_LINES} lines | logs: {len(LOGS)} | checks: {checked}")
print(f"PASS {passed} / FAIL {len(failures)} / log-only {len(logonly)}")

if failures:
    print()
    print(f"FAILURES ({len(failures)}):")
    for _f in failures:
        _loc = f"paper/paper_4.tex:{_f['tex_line']}" if _f["tex_line"] else "-"
        print(f"  - {_f['label']}")
        print(f"      manuscript: {_loc}")
        print(f"      expected:   {_f['expected']}")
        print(f"      source:     {_f['source']}")

if logonly:
    print()
    print(f"LOG-ONLY provenance ({len(logonly)}; present in the audit log, not a v5 claim):")
    for _label, _src, _ in logonly:
        print(f"  - {_label} [{_src}]")

if notes:
    print()
    print("NOTES:")
    for _n in notes:
        print(f"  * {_n}")

if failures:
    sys.exit(1)
print()
print("PASS: every checked Paper 4 claim traces to an archived audit log")
