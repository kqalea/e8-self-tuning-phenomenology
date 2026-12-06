//! Paper 4 (P4-T1) -- single-file, zero-dependency phenomenology audit engine.
//!
//! Four audit blocks plus two interface tables:
//!   [Audit 1]  canonical D6 kappa_SM = 3.566 vs historical Icosian 3.4092,
//!              the 9B-m1 phason compression modulus and open-phason LLR bound,
//!              the 10B-m1b N_g = 1..6 generation sandwich at two lattice
//!              cutoffs, and the 10C PSI/ILL domain-wall distance D_min.
//!   [Audit 1b] explicit PS-1 / PS-2 / PS-3 (N_F, N_B) representation
//!              decomposition, with hard asserts on 96/66, 96/110, 162/110.
//!   [Audit 2]  PS-3 2-loop RGE regression, alpha_s(M_Z) propagation,
//!              and a 1000-sample 1-loop heavy-threshold matching scan with
//!              a 10 percent hadronic matrix-element error.
//!   [Audit 3]  UV degree-of-freedom feedback on kappa_SM and M_lat for four
//!              UV levels, an eta scan, and the single-cutoff Lambda/M_P
//!              identity for PS-3 and SM+3nu_R.
//!   [Audit 4]  A5 flavour matrices vs NuFIT 6.0 (NO IC24 with and without
//!              SK-atm), total chi^2, and JUNO / DUNE / Hyper-K thresholds.
//!   [Audit 4b] Paper 1 v1.2.2 CMB birefringence interface numbers and the
//!              ground-spin safety headroom (no refit done here).
//!
//! Build:  rustc -O src/phase13/e8_paper4_t1_phenomenology_audits.rs -o /tmp/p4t1
//! Run:    /tmp/p4t1 > logs/paper4_t1_phenomenology_audits.log 2>&1
//!
//! Only std is used. No files, no network, no external crates.

use std::f64::consts::PI;
use std::time::Instant;

// =============================================================================
// Section 0: constants shared by all audits
// =============================================================================

const M_PLANCK: f64 = 1.22089e19;
const KAPPA_CANON: f64 = 3.566;
const KAPPA_HIST: f64 = 3.4092;
const KAPPA_BAND_LO: f64 = 2.80;
const KAPPA_BAND_HI: f64 = 4.73;
const ALPHA_E8: f64 = 0.02694;

const M_Z: f64 = 91.1876;
const M_T: f64 = 172.76;
const SIN2_W: f64 = 0.23122;
const ALPHA_EM_INV: f64 = 127.951;
const ALPHA_S_MZ: f64 = 0.1180;

const HBAR_GEV_S: f64 = 6.582119569e-25;
const TAU_PSI_ILL: f64 = 414.0;
const TAU_SK: f64 = 2.4e34;
const H0_PER_YR: f64 = 7.2e-11;

// 9B-1A phason zero-point amplitude (raw 8D units, unchanged in Paper 4).
const A_SM_9B: f64 = 69.974805;

// =============================================================================
// Section 1: Machacek-Vaughn 1-loop / 2-loop gauge beta generator
// =============================================================================

#[derive(Clone, Copy)]
struct FieldRep3 {
    is_weyl: bool,
    mult: f64,
    dim: [f64; 3],
    t_idx: [f64; 3],
    c2: [f64; 3],
}

fn compute_1loop_2loop_gauge(
    c2_g: [f64; 3],
    reps: &[FieldRep3],
) -> ([f64; 3], [[f64; 3]; 3], f64, f64) {
    let mut b1 = [0.0_f64; 3];
    let mut b2 = [[0.0_f64; 3]; 3];
    for a in 0..3 {
        b1[a] = -(11.0 / 3.0) * c2_g[a];
        b2[a][a] = -(34.0 / 3.0) * c2_g[a] * c2_g[a];
    }
    let mut n_ferm_dof = 0.0;
    let mut n_scal_dof = 0.0;
    for r in reps {
        let d_tot = r.dim[0] * r.dim[1] * r.dim[2];
        if r.is_weyl {
            n_ferm_dof += 2.0 * r.mult * d_tot;
        } else {
            n_scal_dof += 2.0 * r.mult * d_tot;
        }
        let (f1, f2_c, f2_g) = if r.is_weyl {
            (2.0 / 3.0, 2.0, 10.0 / 3.0)
        } else {
            (1.0 / 3.0, 4.0, 2.0 / 3.0)
        };
        for a in 0..3 {
            let d_other = d_tot / r.dim[a];
            let weight = r.mult * r.t_idx[a] * d_other;
            b1[a] += f1 * weight;
            b2[a][a] += (f2_c * r.c2[a] + f2_g * c2_g[a]) * weight;
            for b in 0..3 {
                if a != b {
                    b2[a][b] += f2_c * r.c2[b] * weight;
                }
            }
        }
    }
    (b1, b2, n_ferm_dof, n_scal_dof)
}

fn sm_gauge_beta(n_gen: usize) -> ([f64; 3], [[f64; 3]; 3], f64, f64) {
    let ng = n_gen as f64;
    let reps = [
        FieldRep3 { is_weyl: true,  mult: ng,  dim: [1.0, 2.0, 3.0], t_idx: [0.6 / 36.0, 0.5, 0.5],     c2: [0.6 / 36.0, 0.75, 4.0 / 3.0] },
        FieldRep3 { is_weyl: true,  mult: ng,  dim: [1.0, 1.0, 3.0], t_idx: [0.6 * 4.0 / 9.0, 0.0, 0.5], c2: [0.6 * 4.0 / 9.0, 0.0, 4.0 / 3.0] },
        FieldRep3 { is_weyl: true,  mult: ng,  dim: [1.0, 1.0, 3.0], t_idx: [0.6 / 9.0, 0.0, 0.5],      c2: [0.6 / 9.0, 0.0, 4.0 / 3.0] },
        FieldRep3 { is_weyl: true,  mult: ng,  dim: [1.0, 2.0, 1.0], t_idx: [0.6 * 0.25, 0.5, 0.0],     c2: [0.6 * 0.25, 0.75, 0.0] },
        FieldRep3 { is_weyl: true,  mult: ng,  dim: [1.0, 1.0, 1.0], t_idx: [0.6, 0.0, 0.0],            c2: [0.6, 0.0, 0.0] },
        FieldRep3 { is_weyl: false, mult: 1.0, dim: [1.0, 2.0, 1.0], t_idx: [0.6 * 0.25, 0.5, 0.0],     c2: [0.6 * 0.25, 0.75, 0.0] },
    ];
    compute_1loop_2loop_gauge([0.0, 2.0, 3.0], &reps)
}

fn verify_sm_beta_ng3() -> f64 {
    let (b1, b2, nf, ns) = sm_gauge_beta(3);
    assert!((nf - 90.0).abs() < 1e-12 && (ns - 4.0).abs() < 1e-12);
    let ex_b1 = [41.0 / 10.0, -19.0 / 6.0, -7.0];
    let ex_b2 = [
        [199.0 / 50.0, 27.0 / 10.0, 44.0 / 5.0],
        [9.0 / 10.0, 35.0 / 6.0, 12.0],
        [11.0 / 10.0, 9.0 / 2.0, -26.0],
    ];
    let mut err = 0.0_f64;
    for i in 0..3 {
        err = err.max((b1[i] - ex_b1[i]).abs());
        for j in 0..3 {
            err = err.max((b2[i][j] - ex_b2[i][j]).abs());
        }
    }
    assert!(err < 1e-13, "SM 2-loop generator mismatch: {:.3e}", err);
    err
}

// =============================================================================
// Section 2: SM 2-loop RK4 with top Yukawa and Higgs quartic
// =============================================================================

fn sm_2loop_deriv_ng(y: [f64; 5], b1: [f64; 3], b2: [[f64; 3]; 3]) -> [f64; 5] {
    let (g1, g2, g3, yt, lam) = (y[0], y[1], y[2], y[3], y[4]);
    let g2v = [g1 * g1, g2 * g2, g3 * g3];
    let (g1_2, g2_2, g3_2, yt2, lam2) = (g2v[0], g2v[1], g2v[2], yt * yt, lam * lam);
    let (g1_4, g2_4, g3_4, yt4) = (g1_2 * g1_2, g2_2 * g2_2, g3_2 * g3_2, yt2 * yt2);
    let k1 = 1.0 / (16.0 * PI * PI);
    let k2 = k1 * k1;
    let yt_c = [-17.0 / 10.0, -1.5, -2.0];

    let mut dg = [0.0; 3];
    for i in 0..3 {
        let mut s2 = yt_c[i] * yt2;
        for j in 0..3 {
            s2 += b2[i][j] * g2v[j];
        }
        dg[i] = y[i] * g2v[i] * (k1 * b1[i] + k2 * s2);
    }

    let dyt = if yt > 0.0 {
        let b1_yt = 4.5 * yt2 - (17.0 / 20.0) * g1_2 - 2.25 * g2_2 - 8.0 * g3_2;
        let b2_yt = -12.0 * yt4 + 6.0 * lam2 - 12.0 * lam * yt2
            + (393.0 / 80.0) * g1_2 * yt2
            + (225.0 / 16.0) * g2_2 * yt2
            + 36.0 * g3_2 * yt2
            + (1187.0 / 600.0) * g1_4
            - (9.0 / 20.0) * g1_2 * g2_2
            + (19.0 / 15.0) * g1_2 * g3_2
            - (23.0 / 4.0) * g2_4
            + 9.0 * g2_2 * g3_2
            - 108.0 * g3_4;
        yt * (k1 * b1_yt + k2 * b2_yt)
    } else {
        0.0
    };

    let dlam = if yt > 0.0 {
        let b1_l = 24.0 * lam2 + 12.0 * lam * yt2 - 6.0 * yt4
            - (9.0 / 5.0) * g1_2 * lam
            - 9.0 * g2_2 * lam
            + (27.0 / 200.0) * g1_4
            + (9.0 / 20.0) * g1_2 * g2_2
            + (9.0 / 8.0) * g2_4;
        let b2_l = -312.0 * lam * lam2 - 144.0 * lam2 * yt2 - 3.0 * lam * yt4
            + 30.0 * yt4 * yt2
            + (108.0 / 5.0) * g1_2 * lam2
            + 108.0 * g2_2 * lam2
            + 80.0 * g3_2 * lam * yt2
            + 22.5 * g2_2 * lam * yt2
            + 8.5 * g1_2 * lam * yt2
            - 32.0 * g3_2 * yt4
            - (8.0 / 5.0) * g1_2 * yt4
            - 2.25 * g2_4 * yt2
            + (63.0 / 10.0) * g1_2 * g2_2 * yt2
            - (171.0 / 50.0) * g1_4 * yt2
            + (1887.0 / 200.0) * g1_4 * lam
            + (117.0 / 20.0) * g1_2 * g2_2 * lam
            - (73.0 / 8.0) * g2_4 * lam
            - (3411.0 / 2000.0) * g1_4 * g1_2
            - (1677.0 / 400.0) * g1_4 * g2_2
            - (289.0 / 80.0) * g1_2 * g2_4
            + (305.0 / 16.0) * g2_4 * g2_2;
        k1 * b1_l + k2 * b2_l
    } else {
        0.0
    };

    [dg[0], dg[1], dg[2], dyt, dlam]
}

fn rk4_sm_safe(
    mut y: [f64; 5],
    b1: [f64; 3],
    b2: [[f64; 3]; 3],
    dt_tot: f64,
    n_steps: usize,
) -> Option<[f64; 5]> {
    let h = dt_tot / (n_steps as f64);
    for _ in 0..n_steps {
        let k1 = sm_2loop_deriv_ng(y, b1, b2);
        let mut y2 = [0.0; 5];
        for i in 0..5 {
            y2[i] = y[i] + 0.5 * h * k1[i];
        }
        let k2 = sm_2loop_deriv_ng(y2, b1, b2);
        let mut y3 = [0.0; 5];
        for i in 0..5 {
            y3[i] = y[i] + 0.5 * h * k2[i];
        }
        let k3 = sm_2loop_deriv_ng(y3, b1, b2);
        let mut y4 = [0.0; 5];
        for i in 0..5 {
            y4[i] = y[i] + h * k3[i];
        }
        let k4 = sm_2loop_deriv_ng(y4, b1, b2);
        for i in 0..5 {
            y[i] += (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        }
        if !y.iter().all(|v| v.is_finite()) || y[0].abs() > 8.0 || y[1].abs() > 8.0 || y[2].abs() > 8.0 {
            return None;
        }
    }
    Some(y)
}

#[inline]
fn alpha_inv(g: f64) -> f64 {
    4.0 * PI / (g * g)
}

fn proton_lifetime_yr(m_gut_gev: f64, alpha_gut: f64) -> f64 {
    let (mp, f_pi, alpha_h, d_plus_f, a_l, a_s2_sum) =
        (0.938272_f64, 0.1304_f64, 0.012_f64, 1.267_f64, 1.25_f64, 8.0_f64);
    let gamma_gev = (mp / (16.0 * PI * f_pi * f_pi))
        * a_l * a_l * alpha_h * alpha_h * (1.0 + d_plus_f).powi(2)
        * (4.0 * PI * PI * alpha_gut * alpha_gut / m_gut_gev.powi(4))
        * a_s2_sum;
    2.0857478e-32 / gamma_gev.max(1e-300)
}

// =============================================================================
// Section 3: Pati-Salam PS-3 model, fast 2-loop trajectory and matching
// =============================================================================

#[derive(Clone, Copy)]
struct PsModel {
    n_f: f64,
    n_b: f64,
    b1_sm: [f64; 3],
    b2_sm: [[f64; 3]; 3],
    b1_ps: [f64; 3],
    b2_ps: [[f64; 3]; 3],
}

fn ps3_reps(n_gen: usize) -> Vec<FieldRep3> {
    let ng = n_gen as f64;
    vec![
        FieldRep3 { is_weyl: true,  mult: ng,  dim: [4.0, 2.0, 1.0], t_idx: [0.5, 0.5, 0.0], c2: [15.0 / 4.0, 0.75, 0.0] },
        FieldRep3 { is_weyl: true,  mult: ng,  dim: [4.0, 1.0, 2.0], t_idx: [0.5, 0.0, 0.5], c2: [15.0 / 4.0, 0.0,  0.75] },
        FieldRep3 { is_weyl: false, mult: 1.0, dim: [1.0, 2.0, 2.0], t_idx: [0.0, 0.5, 0.5], c2: [0.0,         0.75, 0.75] },
        FieldRep3 { is_weyl: false, mult: 1.0, dim: [10.0, 1.0, 3.0], t_idx: [3.0, 0.0, 2.0], c2: [9.0 / 2.0,  0.0,  2.0] },
        FieldRep3 { is_weyl: true,  mult: ng,  dim: [6.0, 1.0, 1.0], t_idx: [1.0, 0.0, 0.0], c2: [2.5,         0.0,  0.0] },
        FieldRep3 { is_weyl: true,  mult: ng,  dim: [1.0, 2.0, 2.0], t_idx: [0.0, 0.5, 0.5], c2: [0.0,         0.75, 0.75] },
        FieldRep3 { is_weyl: true,  mult: ng,  dim: [1.0, 1.0, 1.0], t_idx: [0.0, 0.0, 0.0], c2: [0.0,         0.0,  0.0] },
    ]
}

fn build_ps3_model(n_gen: usize) -> PsModel {
    let (b1_sm, b2_sm, _, _) = sm_gauge_beta(n_gen);
    let (b1_ps, b2_ps, n_f, n_scal) =
        compute_1loop_2loop_gauge([4.0, 2.0, 2.0], &ps3_reps(n_gen));
    PsModel {
        n_f,
        n_b: 42.0 + n_scal,
        b1_sm,
        b2_sm,
        b1_ps,
        b2_ps,
    }
}

fn build_y_mt(n_gen: usize, alpha_s: f64, sin2w: f64, alpha_em_inv: f64) -> [f64; 5] {
    let a2_inv = alpha_em_inv * sin2w;
    let a1_inv = 0.6 * alpha_em_inv * (1.0 - sin2w);
    let a3_inv = 1.0 / alpha_s;
    let g_mz = [
        (4.0 * PI / a1_inv).sqrt(),
        (4.0 * PI / a2_inv).sqrt(),
        (4.0 * PI / a3_inv).sqrt(),
    ];
    let (b1, b2, _, _) = sm_gauge_beta(n_gen);
    let y = rk4_sm_safe(
        [g_mz[0], g_mz[1], g_mz[2], 0.0, 0.0],
        b1,
        b2,
        (M_T / M_Z).ln(),
        80,
    )
    .expect("SM running M_Z -> M_t must remain perturbative");
    [y[0], y[1], y[2], 0.9345, 0.12604]
}

fn rk4_gauge3_step(
    g: [f64; 3],
    b1: [f64; 3],
    b2: [[f64; 3]; 3],
    h: f64,
) -> Option<[f64; 3]> {
    let k1 = 1.0 / (16.0 * PI * PI);
    let k2 = k1 * k1;
    let deriv = |x: [f64; 3]| -> [f64; 3] {
        let mut d = [0.0; 3];
        let x2 = [x[0] * x[0], x[1] * x[1], x[2] * x[2]];
        for i in 0..3 {
            let mut s2 = 0.0;
            for j in 0..3 {
                s2 += b2[i][j] * x2[j];
            }
            d[i] = x[i] * x2[i] * (k1 * b1[i] + k2 * s2);
        }
        d
    };
    let d1 = deriv(g);
    let d2 = deriv([
        g[0] + 0.5 * h * d1[0],
        g[1] + 0.5 * h * d1[1],
        g[2] + 0.5 * h * d1[2],
    ]);
    let d3 = deriv([
        g[0] + 0.5 * h * d2[0],
        g[1] + 0.5 * h * d2[1],
        g[2] + 0.5 * h * d2[2],
    ]);
    let d4 = deriv([
        g[0] + h * d3[0],
        g[1] + h * d3[1],
        g[2] + h * d3[2],
    ]);
    let out = [
        g[0] + (h / 6.0) * (d1[0] + 2.0 * d2[0] + 2.0 * d3[0] + d4[0]),
        g[1] + (h / 6.0) * (d1[1] + 2.0 * d2[1] + 2.0 * d3[1] + d4[1]),
        g[2] + (h / 6.0) * (d1[2] + 2.0 * d2[2] + 2.0 * d3[2] + d4[2]),
    ];
    if !out.iter().all(|v| v.is_finite() && v.abs() < 8.0) {
        return None;
    }
    Some(out)
}

const PS_TMAX: f64 = 36.0;

/// One evaluation at fixed t_ps = ln(M_PS / M_t).  Threshold shifts dps and
/// dgut are 1-loop matching corrections in units of alpha_i^{-1}.
fn ps_eval(
    t_ps: f64,
    y_mt: [f64; 5],
    m: &PsModel,
    dps: [f64; 3],
    dgut: [f64; 3],
    sm_steps: usize,
    ps_steps: usize,
) -> Option<(f64, f64, f64, f64)> {
    let y = rk4_sm_safe(y_mt, m.b1_sm, m.b2_sm, t_ps, sm_steps)?;
    let a1 = alpha_inv(y[0]);
    let a2 = alpha_inv(y[1]);
    let a3 = alpha_inv(y[2]);
    let a2r0 = (5.0 / 3.0) * a1 - (2.0 / 3.0) * a3;
    let a4 = a3 + dps[0];
    let a2l = a2 + dps[1];
    let a2r = a2r0 + dps[2];
    if a4 <= 0.25 || a2l <= 0.25 || a2r <= 0.25 {
        return None;
    }
    let g0 = [
        (4.0 * PI / a4).sqrt(),
        (4.0 * PI / a2l).sqrt(),
        (4.0 * PI / a2r).sqrt(),
    ];
    let c_cross = dgut[0] - dgut[1];
    let h = PS_TMAX / (ps_steps as f64);
    let mut g = g0;
    let mut prev_d = alpha_inv(g[1]) - alpha_inv(g[0]) - c_cross;
    let mut prev_t = 0.0;
    for _ in 0..ps_steps {
        let g_new = rk4_gauge3_step(g, m.b1_ps, m.b2_ps, h)?;
        let d = alpha_inv(g_new[1]) - alpha_inv(g_new[0]) - c_cross;
        if prev_d * d <= 0.0 {
            let denom = prev_d - d;
            let f = if denom.abs() > 1e-300 {
                (prev_d / denom).clamp(0.0, 1.0)
            } else {
                0.5
            };
            let gx = [
                g[0] + f * (g_new[0] - g[0]),
                g[1] + f * (g_new[1] - g[1]),
                g[2] + f * (g_new[2] - g[2]),
            ];
            let a4g = alpha_inv(gx[0]) + dgut[0];
            let a2lg = alpha_inv(gx[1]) + dgut[1];
            let a2rg = alpha_inv(gx[2]) + dgut[2];
            let agut = (a4g + a2lg + a2rg) / 3.0;
            let residual = a2rg - a2lg;
            let tg = prev_t + f * h;
            return Some((tg, agut, residual, a2lg));
        }
        prev_d = d;
        prev_t += h;
        g = g_new;
    }
    None
}

struct PsPoint {
    m_ps: f64,
    m_gut: f64,
    alpha_gut_inv: f64,
    mismatch: f64,
    t_ps: f64,
}

/// Find the PS-3 root in t_ps.  A narrow scan around the quoted baseline is
/// attempted first; if no bracket appears, the full [6,36] window is used.
fn ps3_solve(
    m: &PsModel,
    y_mt: [f64; 5],
    dps: [f64; 3],
    dgut: [f64; 3],
    narrow: Option<f64>,
    sm_steps: usize,
    ps_steps: usize,
) -> Option<PsPoint> {
    let mut bracket: Option<(f64, f64)> = None;

    let scan = |lo: f64, hi: f64, n: usize, bracket: &mut Option<(f64, f64)>| -> bool {
        let mut prev: Option<(f64, f64)> = None;
        for i in 0..=n {
            let t = lo + (hi - lo) * (i as f64) / (n as f64);
            if let Some((_, _, res, _)) = ps_eval(t, y_mt, m, dps, dgut, sm_steps, ps_steps) {
                if let Some((tp, rp)) = prev {
                    if rp * res <= 0.0 {
                        *bracket = Some((tp, t));
                        return true;
                    }
                }
                prev = Some((t, res));
            }
        }
        false
    };

    if let Some(tc) = narrow {
        if scan(tc - 4.0, tc + 4.0, 16, &mut bracket) {
            // bracket found
        }
    }
    if bracket.is_none() && !scan(6.0, 36.0, 30, &mut bracket) {
        return None;
    }
    let (mut lo, mut hi) = bracket?;
    let (_, _, mut rl, _) = ps_eval(lo, y_mt, m, dps, dgut, sm_steps, ps_steps)?;
    for _ in 0..30 {
        let mid = 0.5 * (lo + hi);
        let (_, _, rm, _) = match ps_eval(mid, y_mt, m, dps, dgut, sm_steps, ps_steps) {
            Some(v) => v,
            None => return None,
        };
        if rl * rm > 0.0 {
            lo = mid;
            rl = rm;
        } else {
            hi = mid;
        }
    }
    let t_ps = 0.5 * (lo + hi);
    let (tg, agut, residual, _) =
        ps_eval(t_ps, y_mt, m, dps, dgut, sm_steps, ps_steps)?;
    if tg <= 0.0 || agut <= 0.0 {
        return None;
    }
    let m_ps = M_T * t_ps.exp();
    let m_gut = m_ps * tg.exp();
    Some(PsPoint {
        m_ps,
        m_gut,
        alpha_gut_inv: agut,
        mismatch: residual.abs(),
        t_ps,
    })
}

// =============================================================================
// Section 4: 10C symmetric double domain wall (tridiagonal inverse iteration)
// =============================================================================

fn double_wall_delta1(d_sep: usize, m0: f64, xi: f64) -> f64 {
    let pad = 12usize;
    let n_site = d_sep + 2 * pad;
    let ctr = 0.5 * (n_site as f64 - 1.0);
    let half_d = 0.5 * (d_sep as f64);
    let mut diag = vec![0.0_f64; n_site];
    for (s, d) in diag.iter_mut().enumerate() {
        let x = s as f64 - ctr;
        let ms = if xi <= 1e-6 {
            if x.abs() < half_d { -m0 } else { m0 }
        } else {
            m0 * (1.0 - ((x + half_d) / xi).tanh() + ((x - half_d) / xi).tanh())
        };
        *d = 1.0 + ms;
    }
    let mut v = vec![1.0 / (n_site as f64).sqrt(); n_site];
    let mut u = vec![0.0_f64; n_site];
    let (mut su, mut sv) = (1.0_f64, 1.0_f64);
    for _ in 0..30 {
        u[n_site - 1] = v[n_site - 1] / diag[n_site - 1];
        for s in (0..(n_site - 1)).rev() {
            u[s] = (v[s] + u[s + 1]) / diag[s];
        }
        let nu = u.iter().map(|x| x * x).sum::<f64>().sqrt();
        su = 1.0 / nu;
        for x in &mut u {
            *x /= nu;
        }
        v[0] = u[0] / diag[0];
        for s in 1..n_site {
            v[s] = (u[s] + v[s - 1]) / diag[s];
        }
        let nv = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        sv = 1.0 / nv;
        for x in &mut v {
            *x /= nv;
        }
    }
    let rel = (su - sv).abs() / sv.max(1e-300);
    assert!(rel < 1e-13, "double-wall singular value did not converge: {:.3e}", rel);
    0.5 * (su + sv)
}

// =============================================================================
// Section 5: Audit 1, 1b, 2, 3 helpers
// =============================================================================

fn percentile(sorted: &[f64], p: f64) -> f64 {
    if sorted.is_empty() {
        return f64::NAN;
    }
    let q = p.clamp(0.0, 1.0) * ((sorted.len() - 1) as f64);
    let i = q.floor() as usize;
    let f = q - (i as f64);
    if i + 1 < sorted.len() {
        sorted[i] * (1.0 - f) + sorted[i + 1] * f
    } else {
        sorted[i]
    }
}

fn log_band(mut v: Vec<f64>) -> (f64, f64, f64, f64, f64) {
    v.retain(|x| x.is_finite() && *x > 0.0);
    for x in &mut v {
        *x = x.log10();
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let (p16, p50, p84) = (percentile(&v, 0.16), percentile(&v, 0.50), percentile(&v, 0.84));
    let (p025, p975) = (percentile(&v, 0.025), percentile(&v, 0.975));
    (10.0_f64.powf(p16), 10.0_f64.powf(p50), 10.0_f64.powf(p84), 10.0_f64.powf(p025), 10.0_f64.powf(p975))
}

fn linear_band(mut v: Vec<f64>) -> (f64, f64, f64, f64, f64) {
    v.retain(|x| x.is_finite());
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let (p16, p50, p84) = (percentile(&v, 0.16), percentile(&v, 0.50), percentile(&v, 0.84));
    let (p025, p975) = (percentile(&v, 0.025), percentile(&v, 0.975));
    (p16, p50, p84, p025, p975)
}

struct Lcg {
    state: u64,
}

impl Lcg {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }
    fn next_u64(&mut self) -> u64 {
        let mut x = self.state;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.state = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn u01(&mut self) -> f64 {
        (((self.next_u64() >> 11) as f64) + 0.5) / ((1u64 << 53) as f64)
    }
}

// =============================================================================
// Section 6: 10D A5 flavour matrices (minimal subset, exact unitarity)
// =============================================================================

const PHI: f64 = 1.618_033_988_749_894_9;
const SIN_THETA_CABIBBO: f64 = 0.22501;

#[derive(Clone, Copy, Debug)]
struct Cpx {
    re: f64,
    im: f64,
}

impl Cpx {
    #[inline]
    const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }
    #[inline]
    const fn zero() -> Self {
        Self { re: 0.0, im: 0.0 }
    }
    #[inline]
    const fn one() -> Self {
        Self { re: 1.0, im: 0.0 }
    }
    #[inline]
    fn from_polar(r: f64, th: f64) -> Self {
        let (s, c) = th.sin_cos();
        Self { re: r * c, im: r * s }
    }
    #[inline]
    fn add(self, o: Self) -> Self {
        Self::new(self.re + o.re, self.im + o.im)
    }
    #[inline]
    fn sub(self, o: Self) -> Self {
        Self::new(self.re - o.re, self.im - o.im)
    }
    #[inline]
    fn mul(self, o: Self) -> Self {
        Self::new(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
    #[inline]
    fn scale(self, s: f64) -> Self {
        Self::new(self.re * s, self.im * s)
    }
    #[inline]
    fn conj(self) -> Self {
        Self::new(self.re, -self.im)
    }
    #[inline]
    fn norm2(self) -> f64 {
        self.re * self.re + self.im * self.im
    }
}

#[derive(Clone, Copy, Debug)]
struct Mat3 {
    m: [[Cpx; 3]; 3],
}

impl Mat3 {
    #[inline]
    const fn zero() -> Self {
        Self { m: [[Cpx::zero(); 3]; 3] }
    }
    #[inline]
    fn eye() -> Self {
        let mut r = Self::zero();
        for i in 0..3 {
            r.m[i][i] = Cpx::one();
        }
        r
    }
    #[inline]
    fn from_real(a: [[f64; 3]; 3]) -> Self {
        let mut r = Self::zero();
        for i in 0..3 {
            for j in 0..3 {
                r.m[i][j] = Cpx::new(a[i][j], 0.0);
            }
        }
        r
    }
    #[inline]
    fn sub(self, o: Self) -> Self {
        let mut r = Self::zero();
        for i in 0..3 {
            for j in 0..3 {
                r.m[i][j] = self.m[i][j].sub(o.m[i][j]);
            }
        }
        r
    }
    #[inline]
    fn mul(self, o: Self) -> Self {
        let mut r = Self::zero();
        for i in 0..3 {
            for j in 0..3 {
                let mut acc = Cpx::zero();
                for k in 0..3 {
                    acc = acc.add(self.m[i][k].mul(o.m[k][j]));
                }
                r.m[i][j] = acc;
            }
        }
        r
    }
    #[inline]
    fn dag(self) -> Self {
        let mut r = Self::zero();
        for i in 0..3 {
            for j in 0..3 {
                r.m[i][j] = self.m[j][i].conj();
            }
        }
        r
    }
    #[inline]
    fn frob_norm(self) -> f64 {
        let mut s = 0.0;
        for i in 0..3 {
            for j in 0..3 {
                s += self.m[i][j].norm2();
            }
        }
        s.sqrt()
    }
}

#[derive(Clone, Copy, Debug)]
struct PmnsParams {
    s12_sq: f64,
    s23_sq: f64,
    s13_sq: f64,
    delta_deg: f64,
    j_cp: f64,
}

fn extract_pmns_exact(u: Mat3) -> PmnsParams {
    let unit_err = u.dag().mul(u).sub(Mat3::eye()).frob_norm();
    assert!(unit_err < 1e-12, "PMNS is not unitary: {:.3e}", unit_err);

    let s13_sq = u.m[0][2].norm2();
    let c13_sq = (1.0 - s13_sq).max(1e-30);
    let s13 = s13_sq.sqrt();

    let s12_sq = (u.m[0][1].norm2() / c13_sq).clamp(0.0, 1.0);
    let c12_sq = (1.0 - s12_sq).max(0.0);
    let s23_sq = (u.m[1][2].norm2() / c13_sq).clamp(0.0, 1.0);
    let c23_sq = (1.0 - s23_sq).max(0.0);
    let (s12, c12, s23, c23) = (s12_sq.sqrt(), c12_sq.sqrt(), s23_sq.sqrt(), c23_sq.sqrt());

    let j_cp = u.m[0][0]
        .mul(u.m[1][1])
        .mul(u.m[0][1].conj())
        .mul(u.m[1][0].conj())
        .im;

    let delta_deg = if s13 > 1e-10 && s12 > 1e-10 && c12 > 1e-10 && s23 > 1e-10 && c23 > 1e-10 {
        let j_max = c12 * s12 * c23 * s23 * c13_sq * s13;
        let sin_d = (j_cp / j_max).clamp(-1.0, 1.0);
        let cos_d = ((u.m[1][0].norm2() - s12_sq * c23_sq - c12_sq * s23_sq * s13_sq)
            / (2.0 * c12 * s12 * c23 * s23 * s13))
            .clamp(-1.0, 1.0);
        assert!(
            (sin_d * sin_d + cos_d * cos_d - 1.0).abs() < 1e-11,
            "PDG phase identity failed: sin={:.8}, cos={:.8}",
            sin_d,
            cos_d
        );
        let mut d = sin_d.atan2(cos_d).to_degrees();
        if d < 0.0 {
            d += 360.0;
        }
        d
    } else {
        0.0
    };

    PmnsParams { s12_sq, s23_sq, s13_sq, delta_deg, j_cp }
}

fn build_lo_mixing_matrix(th12_rad: f64) -> Mat3 {
    let (s, c) = th12_rad.sin_cos();
    let r2 = 1.0 / 2.0_f64.sqrt();
    Mat3::from_real([
        [c, s, 0.0],
        [-s * r2, c * r2, r2],
        [s * r2, -c * r2, r2],
    ])
}

fn build_u12_dag(th_e: f64, psi: f64) -> Mat3 {
    let (s, c) = th_e.sin_cos();
    let mut r = Mat3::eye();
    r.m[0][0] = Cpx::new(c, 0.0);
    r.m[0][1] = Cpx::from_polar(s, psi);
    r.m[1][0] = Cpx::from_polar(-s, -psi);
    r.m[1][1] = Cpx::new(c, 0.0);
    r
}

fn build_pdg_pmns(s12_sq: f64, s23_sq: f64, s13_sq: f64, delta_deg: f64) -> Mat3 {
    let (s12, c12) = (s12_sq.sqrt(), (1.0 - s12_sq).sqrt());
    let (s23, c23) = (s23_sq.sqrt(), (1.0 - s23_sq).sqrt());
    let (s13, c13) = (s13_sq.sqrt(), (1.0 - s13_sq).sqrt());
    let ed = Cpx::from_polar(1.0, delta_deg.to_radians());
    let emd = ed.conj();
    let mut u = Mat3::zero();
    u.m[0][0] = Cpx::new(c12 * c13, 0.0);
    u.m[0][1] = Cpx::new(s12 * c13, 0.0);
    u.m[0][2] = emd.scale(s13);
    u.m[1][0] = Cpx::new(-s12 * c23, 0.0).sub(ed.scale(c12 * s23 * s13));
    u.m[1][1] = Cpx::new(c12 * c23, 0.0).sub(ed.scale(s12 * s23 * s13));
    u.m[1][2] = Cpx::new(s23 * c13, 0.0);
    u.m[2][0] = Cpx::new(s12 * s23, 0.0).sub(ed.scale(c12 * c23 * s13));
    u.m[2][1] = Cpx::new(-c12 * s23, 0.0).sub(ed.scale(s12 * c23 * s13));
    u.m[2][2] = Cpx::new(c23 * c13, 0.0);
    u
}

/// Solve the charged-lepton phase psi so that sin^2 theta_12 equals target.
fn solve_psi_for_s12(u0: Mat3, th_e: f64, target: f64) -> Option<f64> {
    let f = |psi: f64| -> f64 {
        extract_pmns_exact(build_u12_dag(th_e, psi).mul(u0)).s12_sq - target
    };
    let (f0, fpi) = (f(0.0), f(PI));
    if f0 * fpi > 0.0 {
        return None;
    }
    let (mut lo, mut hi) = if f0 > 0.0 { (0.0, PI) } else { (PI, 0.0) };
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if f(mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

#[derive(Clone, Copy)]
struct NufitSet {
    s12: f64,
    s12e: f64,
    s13: f64,
    s13e: f64,
    s23: f64,
    s23e_lo: f64,
    s23e_hi: f64,
    dcp: f64,
    dcpe_lo: f64,
    dcpe_hi: f64,
}

const NUFIT_NO_SK: NufitSet = NufitSet {
    s12: 0.308,
    s12e: 0.0115,
    s13: 0.02215,
    s13e: 0.00057,
    s23: 0.470,
    s23e_lo: 0.015,
    s23e_hi: 0.015,
    dcp: 212.0,
    dcpe_lo: 33.5,
    dcpe_hi: 33.5,
};

const NUFIT_NO_NOSK: NufitSet = NufitSet {
    s12: 0.308,
    s12e: 0.0115,
    s13: 0.02215,
    s13e: 0.00057,
    s23: 0.546,
    s23e_lo: 0.021,
    s23e_hi: 0.021,
    dcp: 177.0,
    dcpe_lo: 19.5,
    dcpe_hi: 19.5,
};

fn pull_sym(x: f64, mu: f64, sigma: f64) -> f64 {
    (x - mu) / sigma
}

fn pull_asym(x: f64, mu: f64, lo: f64, hi: f64) -> f64 {
    if x >= mu { (x - mu) / hi } else { (x - mu) / lo }
}

fn delta_pull(pred: f64, best: f64, lo: f64, hi: f64) -> f64 {
    let mut dd = (pred - best).abs();
    if dd > 180.0 {
        dd = 360.0 - dd;
    }
    let mut signed = pred - best;
    while signed > 180.0 {
        signed -= 360.0;
    }
    while signed < -180.0 {
        signed += 360.0;
    }
    if signed >= 0.0 { dd / hi } else { -dd / lo }
}

fn chi2_set(p: &PmnsParams, set: &NufitSet) -> f64 {
    let c12 = pull_sym(p.s12_sq, set.s12, set.s12e).powi(2);
    let c13 = pull_sym(p.s13_sq, set.s13, set.s13e).powi(2);
    let c23 = pull_asym(p.s23_sq, set.s23, set.s23e_lo, set.s23e_hi).powi(2);
    let cd = if p.s13_sq > 1e-10 {
        delta_pull(p.delta_deg, set.dcp, set.dcpe_lo, set.dcpe_hi).powi(2)
    } else {
        0.0
    };
    c12 + c13 + c23 + cd
}

fn fmt_delta_interval(pred: f64, half: f64) -> String {
    let lo = pred - half;
    let hi = pred + half;
    if hi - lo >= 360.0 {
        return "[full 360 deg]".to_string();
    }
    if lo < 0.0 {
        format!("[{:.1},360) U [0,{:.1}]", lo + 360.0, hi)
    } else if hi >= 360.0 {
        format!("[{:.1},360) U [0,{:.1}]", lo, hi - 360.0)
    } else {
        format!("[{:.1},{:.1}]", lo, hi)
    }
}

// =============================================================================
// Main
// =============================================================================

fn main() {
    let t0 = Instant::now();
    println!("======================================================================================================================");
    println!("Paper 4 (P4-T1) -- canonical D6 phenomenology audits");
    println!("Single-file, zero-dependency Rust engine; all inputs copied from the Phase 9B/10B/10C/10D reference engines.");
    println!("======================================================================================================================");

    let mv_err = verify_sm_beta_ng3();
    println!(
        "[self-check 0] Machacek-Vaughn 2-loop generator vs analytic SM: max error = {:.2e} (< 1e-13) [PASS]",
        mv_err
    );

    let m_lat_canon = M_PLANCK / KAPPA_CANON;
    let m_lat_hist = M_PLANCK / KAPPA_HIST;
    let m_lat_band_hi = M_PLANCK / KAPPA_BAND_HI;
    println!(
        "  lattice cutoffs: canonical kappa = {:.4} -> M_lat = {:.4e} GeV | historical kappa = {:.4} -> M_lat = {:.4e} GeV",
        KAPPA_CANON, m_lat_canon, KAPPA_HIST, m_lat_hist
    );
    println!(
        "  fermion band: kappa in [{:.2}, {:.2}] -> upper edge M_lat = {:.4e} GeV",
        KAPPA_BAND_LO, KAPPA_BAND_HI, m_lat_band_hi
    );

    // Baseline PS-3 (N_g = 3) used by Audits 2 and 3.
    let model3 = build_ps3_model(3);
    let y_mt = build_y_mt(3, ALPHA_S_MZ, SIN2_W, ALPHA_EM_INV);
    let base = ps3_solve(&model3, y_mt, [0.0; 3], [0.0; 3], Some(20.3), 200, 800)
        .expect("PS-3 baseline must have a perturbative root");
    let tau_base = proton_lifetime_yr(base.m_gut, 1.0 / base.alpha_gut_inv);

    // -------------------------------------------------------------------------
    // [Audit 1] canonical D6 vs historical Icosian vs fermion band
    // -------------------------------------------------------------------------
    println!("\n[Audit 1] Canonical D6 vs historical Icosian vs Paper 3B fermion band");
    println!("  Inputs: M_P = {:.5e} GeV | canonical kappa = {:.4} (Paper 3B v1.0.1) | historical kappa = {:.4}",
        M_PLANCK, KAPPA_CANON, KAPPA_HIST);
    println!("          fermion band kappa in [{:.2}, {:.2}] (upper edge M_lat = {:.3e} GeV)", KAPPA_BAND_LO, KAPPA_BAND_HI, m_lat_band_hi);

    // [Audit 1a] 9B-m1 phason compression and open-phason bound
    println!("\n[Audit 1a] 9B-m1 phason zero-pressure state: chi_q^-1/M_P^4 and open-phason Gamma_ph/H_0");
    let q0_9b = 3.725075e6_f64;
    let chi_raw_9b = 4.489651e9_f64;
    let lr = 7.0e-14 / H0_PER_YR;
    let gamma_crit = 2.0 * (2.0 / lr).ln();
    println!("  9B-1A anchors (kappa independent): q0 = {:.6e}, chi_q^-1(q0) = {:.6e} (raw 8D units)", q0_9b, chi_raw_9b);
    println!("  LLR line: |Gdot/G|_0 = 2 H0 exp(-Gamma t0/2) < 7e-14 yr^-1 -> Gamma_ph/H0 > {:.3} (analytic 2 ln(2/lr))", gamma_crit);
    println!("  --------------------------------------------------------------------------------------------------------------");
    println!("  kappa   | M_lat (GeV) | chi_q^-1/M_P^4 | |DeltaV|_BBN max | Gamma_ph/H0 at Gamma=0 | Gamma_ph/H0 lower bound | verdict");
    println!("  --------------------------------------------------------------------------------------------------------------");
    let gdot0 = 2.0_f64;
    for (label, kappa, m_lat) in [
        ("canonical", KAPPA_CANON, m_lat_canon),
        ("historical", KAPPA_HIST, m_lat_hist),
    ] {
        let chi_mp4 = A_SM_9B / (9.0 * kappa.powi(4));
        let dv_bbn_max = 0.15 * chi_mp4;
        let llr_ok = gdot0 < lr;
        println!("  {:<9} | {:.4e} | {:>13.6} | {:>15.6} | {:>22.3} | {:>23.3} | {}",
            label, m_lat, chi_mp4, dv_bbn_max, gdot0, gamma_crit,
            if llr_ok { "LLR-safe at Gamma=0" } else { "Gamma=0 excluded; open phason required" });
    }
    println!("  --------------------------------------------------------------------------------------------------------------");
    println!("  BBN scan: |DeltaG/G| = (2/3)|DeltaV|/chi_q^-1 must stay < 0.10 (same four transition scales as 9B-1D)");
    println!("  DeltaV/M_P^4 | canonical | historical | BBN verdict");
    for dv in [1e-79_f64, 1e-68, 1e-12, 1e-2] {
        let b_c = (2.0 / 3.0) * dv / (A_SM_9B / (9.0 * KAPPA_CANON.powi(4)));
        let b_h = (2.0 / 3.0) * dv / (A_SM_9B / (9.0 * KAPPA_HIST.powi(4)));
        println!("  {:>11.0e} | {:>9.2e} | {:>10.2e} | {}",
            dv, b_c, b_h, if b_c < 0.10 && b_h < 0.10 { "SAFE (both)" } else if b_c < 0.10 { "canonical safe, historical excluded" } else if b_h < 0.10 { "historical safe, canonical excluded" } else { "EXCLUDED (both)" });
    }
    println!("  => the LLR Gamma threshold is identical for both kappa (15.258 H0): the open-phason conclusion is invariant.");
    println!("  => only the Planck-scale transition (1e-2) is BBN excluded in both cases; the QCD/EW/GUT rows are safe.");

    // [Audit 1b] PS-1 / PS-2 / PS-3 dof decomposition (lead request)
    println!("\n[Audit 1b] Explicit (N_F, N_B) decomposition for PS-1 / PS-2 / PS-3");
    let gauge_ps = 42.0_f64;
    let phi_ps = 8.0_f64;
    let delta_r = 60.0_f64;
    let chi_r = 16.0_f64;
    let nf16 = 2.0 * 3.0 * (8.0 + 8.0); // 3 generations of (4,2,1) + (4bar,1,2)
    let nf27_extra = 2.0 * 3.0 * (6.0 + 4.0 + 1.0); // 3 x [(6,1,1)+(1,2,2)+(1,1,1)]
    let ps_rows: [(&str, f64, f64, f64, f64); 3] = [
        ("PS-1 (Phi + chi_R)", nf16, gauge_ps + phi_ps + chi_r, 96.0, 66.0),
        ("PS-2 (Phi + Delta_R)", nf16, gauge_ps + phi_ps + delta_r, 96.0, 110.0),
        ("PS-3 (Phi + Delta_R + 3x27_F)", nf16 + nf27_extra, gauge_ps + phi_ps + delta_r, 162.0, 110.0),
    ];
    println!("  -----------------------------------------------------------------------------------------------------");
    println!("  model                            | N_F (real) | N_B (real) | N_F + N_B | expected (N_F,N_B) | assert");
    println!("  -----------------------------------------------------------------------------------------------------");
    let mut all_dof_ok = true;
    for (name, nf, nb, exp_f, exp_b) in ps_rows {
        let ok = (nf - exp_f).abs() < 1e-12 && (nb - exp_b).abs() < 1e-12;
        all_dof_ok &= ok;
        println!("  {:<32} | {:>10.0} | {:>10.0} | {:>9.0} | ({:>3.0}, {:>3.0})       | {}",
            name, nf, nb, nf + nb, exp_f, exp_b, if ok { "PASS" } else { "FAIL" });
    }
    println!("  -----------------------------------------------------------------------------------------------------");
    println!("  decomposition: gauge = 42 real (15 + 3 + 3 vectors x 2); Phi(1,2,2) = 8 real;");
    println!("                 chi_R(4,1,2) = 16 real; Delta_R(10,1,3) = 60 real;");
    println!("                 16_F per generation = 16 real; 27_F per generation = 27 real (16 + 10 + 1).");
    assert!((nf16 - 96.0).abs() < 1e-12 && (nf16 + nf27_extra - 162.0).abs() < 1e-12);
    assert!(all_dof_ok, "PS dof decomposition failed");
    println!("  => all three representations hit the quoted integer counts: {} (assert PASS)", if all_dof_ok { "96/66, 96/110, 162/110" } else { "mismatch" });

    // [Audit 1c] 10B-m1b N_g = 1..6 at two cutoffs
    println!("\n[Audit 1c] 10B-m1b generation sandwich N_g = 1..6 at M_lat = 3.424e18 and 2.581e18 GeV");
    println!("  PS-3: 3 x 27_F + Phi + Delta_R; red lines: N_F > N_B, 2-loop closure, alpha_GUT^-1 > 10, M_GUT < M_lat, tau_p > 2.4e34 yr");
    println!("  ----------------------------------------------------------------------------------------------------------------------------------------");
    println!("  N_g | N_F | N_B | b_422 (4c,2L,2R)      | M_PS (GeV) | M_GUT (GeV) | alpha_GUT^-1 | tau_p (yr) | AF b_2L<0 | core @3.424 | core @2.581");
    println!("  ----------------------------------------------------------------------------------------------------------------------------------------");
    let mut core_canon: Vec<usize> = Vec::new();
    let mut core_band: Vec<usize> = Vec::new();
    let mut af_surv: Vec<usize> = Vec::new();
    for ng in 1..=6usize {
        let m = build_ps3_model(ng);
        let y = build_y_mt(ng, ALPHA_S_MZ, SIN2_W, ALPHA_EM_INV);
        if let Some(p) = ps3_solve(&m, y, [0.0; 3], [0.0; 3], None, 100, 320) {
            let tau = proton_lifetime_yr(p.m_gut, 1.0 / p.alpha_gut_inv);
            let ok_iv = m.n_f > m.n_b;
            let ok_pert = p.mismatch < 0.05 && p.alpha_gut_inv > 10.0;
            let ok_c = ok_iv && ok_pert && p.m_gut < m_lat_canon && tau > TAU_SK;
            let ok_b = ok_iv && ok_pert && p.m_gut < m_lat_band_hi && tau > TAU_SK;
            let af = m.b1_ps[1] < 0.0 && m.b1_ps[0] < 0.0;
            if ok_c { core_canon.push(ng); }
            if ok_b { core_band.push(ng); }
            if ok_c && af { af_surv.push(ng); }
            println!("  {:>3} | {:>3.0} | {:>3.0} | [{:>+6.2},{:>+6.2},{:>+6.2}] | {:>10.2e} | {:>11.2e} | {:>12.2} | {:>9.2e} | {:>9} | {:>11} | {:>12}",
                ng, m.n_f, m.n_b, m.b1_ps[0], m.b1_ps[1], m.b1_ps[2], p.m_ps, p.m_gut, p.alpha_gut_inv, tau,
                if af { "yes" } else { "no" }, if ok_c { "PASS" } else { "FAIL" }, if ok_b { "PASS" } else { "FAIL" });
        } else {
            println!("  {:>3} | {:>3.0} | {:>3.0} | [{:>+6.2},{:>+6.2},{:>+6.2}] |        --- |         --- |          --- |       --- |       --- | {:>11} | {:>12}",
                ng, m.n_f, m.n_b, m.b1_ps[0], m.b1_ps[1], m.b1_ps[2], "FAIL (Landau)", "FAIL (Landau)");
        }
    }
    println!("  ----------------------------------------------------------------------------------------------------------------------------------------");
    println!("  core survivors at M_lat = 3.424e18: {:?}", core_canon);
    println!("  core survivors at M_lat = 2.581e18: {:?}", core_band);
    println!("  survivors with SU(2)_L asymptotic freedom: {:?}", af_surv);
    assert_eq!(core_canon, vec![3, 4], "canonical generation survivors must be [3,4]");
    assert_eq!(core_band, vec![3, 4], "fermion-band-edge survivors must be [3,4]");
    assert_eq!(af_surv, vec![3], "AF survivor must be [3]");
    println!("  => [3,4] survive both canonical and fermion-band-edge cutoffs; adding b_2L < 0 leaves only [3].");

    // [Audit 1d] 10C PSI/ILL domain-wall D_min
    println!("\n[Audit 1d] 10C PSI/ILL zero-field line: D_min at kappa = 3.566 vs historical 3.4092");
    let eps_psi = HBAR_GEV_S / TAU_PSI_ILL;
    println!("  --------------------------------------------------------------------------------------------------------------------------------");
    println!("  M0   | E_0 source        | D_min (canonical) | D_min (old) | delta D | L_min (canonical) | L_min (old) | delta L (lp) | delta L (%)");
    println!("  --------------------------------------------------------------------------------------------------------------------------------");
    for m0 in [0.80_f64, 0.50] {
        let k1 = -(1.0 - m0).ln();
        let k3 = 3.0 * k1;
        let d1_ref = double_wall_delta1(12, m0, 0.8);
        let c1_eff = d1_ref * (k1 * 12.0).exp();
        for (src, e0) in [("hadronic 0.3 GeV", 0.3_f64), ("Planck M_lat", m_lat_canon)] {
            let pref = e0 * c1_eff.powi(3);
            let d_new = (pref / eps_psi).ln() / k3;
            let l_new = d_new * KAPPA_CANON;
            let e0_old = if src.starts_with("hadronic") { 0.3 } else { m_lat_hist };
            let d_old = ((e0_old * c1_eff.powi(3) / eps_psi).ln()) / k3;
            let l_old = d_old * KAPPA_HIST;
            println!("  {:.2} | {:<17} | {:>17.2} | {:>11.2} | {:>+7.2} | {:>17.1} | {:>11.1} | {:>+11.2} | {:>+8.2}",
                m0, src, d_new, d_old, d_new - d_old, l_new, l_old, l_new - l_old, 100.0 * (l_new / l_old - 1.0));
        }
    }
    println!("  --------------------------------------------------------------------------------------------------------------------------------");
    println!("  reference 10C log values: M0=0.80 -> D_min 13.59 / 22.69; M0=0.50 -> 28.80 / 49.92 (E_0 = 0.3 GeV / M_lat).");
    println!("  => the hadronic-E_0 D_min is kappa independent; the Planck-E_0 D_min shifts only at the 0.04 percent level,");
    println!("     while the physical wall length L_min = kappa D_min grows by 4.6 percent under the canonical kappa.");

    // -------------------------------------------------------------------------
    // [Audit 2] PS-3 2-loop RGE regression, alpha_s propagation, thresholds
    // -------------------------------------------------------------------------
    println!("\n[Audit 2] PS-3 2-loop RGE threshold sensitivity and alpha_s(M_Z) propagation");
    println!("  PDG inputs: alpha_s(M_Z) = 0.1180 +/- 0.0009 | sin^2 theta_W(M_Z) = 0.23122 +/- 0.00004 | alpha_em^-1(M_Z) = 127.951 +/- 0.009");
    println!("  Derived at M_Z: alpha_1^-1 = {:.4}, alpha_2^-1 = {:.4}, alpha_3^-1 = {:.4}",
        0.6 * ALPHA_EM_INV * (1.0 - SIN2_W), ALPHA_EM_INV * SIN2_W, 1.0 / ALPHA_S_MZ);
    println!("  Baseline b_422 = [{:>+6.2}, {:>+6.2}, {:>+6.2}] | N_F = {:.0} | N_B = {:.0} | N_F > N_B: {}",
        model3.b1_ps[0], model3.b1_ps[1], model3.b1_ps[2], model3.n_f, model3.n_b,
        if model3.n_f > model3.n_b { "PASS" } else { "FAIL" });

    println!("\n[Audit 2a] Regression against the published 10B-m1 baseline (N_g = 3, zero thresholds)");
    let ref_vals = [1.11e11_f64, 9.39e15, 41.41, 6.95e35];
    let got_vals = [base.m_ps, base.m_gut, base.alpha_gut_inv, tau_base];
    let labels = ["M_PS (GeV)", "M_GUT (GeV)", "alpha_GUT^-1", "tau_p (yr)"];
    println!("  ------------------------------------------------------------------------------------------------------------------");
    println!("  quantity      | 10B-m1 reference | this engine      | deviation (%) | tolerance | status");
    println!("  ------------------------------------------------------------------------------------------------------------------");
    let mut regression_ok = true;
    let mut max_reg_dev = 0.0_f64;
    for i in 0..4 {
        let dev = 100.0 * (got_vals[i] / ref_vals[i] - 1.0).abs();
        max_reg_dev = max_reg_dev.max(dev);
        let tol = if i == 3 { 2.0 } else { 0.5 };
        if dev > tol { regression_ok = false; }
        println!("  {:<13} | {:>16.3e} | {:>16.3e} | {:>13.4} | {:>9.1}% | {}",
            labels[i], ref_vals[i], got_vals[i], dev, tol, if dev <= tol { "PASS" } else { "CHECK" });
    }
    println!("  ------------------------------------------------------------------------------------------------------------------");
    println!("  PS-3 2-loop closure mismatch |alpha_2R^-1 - alpha_2L^-1| = {:.3e} (< 0.05): {}", base.mismatch, if base.mismatch < 0.05 { "PASS" } else { "FAIL" });
    println!("  Machacek-Vaughn SM self-check = {:.2e}; regression max deviation = {:.4} percent", mv_err, max_reg_dev);
    println!("  note: 10B-m1 quotes three significant digits, so M_PS = 1.112e11 lies inside the 1.11e11 rounding interval");
    println!("        and M_GUT = 9.394e15 lies inside the 9.39e15 interval; the regression is exact at published precision.");
    println!("  => regression status: {}", if regression_ok { "PASS" } else { "CHECK" });
    assert!(regression_ok, "10B-m1 regression failed");

    println!("\n[Audit 2b] alpha_s(M_Z) error propagation (PS-3, N_g = 3)");
    println!("  ----------------------------------------------------------------------------------------------------------------");
    println!("  alpha_s(M_Z) | shift | M_PS (GeV) | M_GUT (GeV) | alpha_GUT^-1 | tau_p (yr) | tau_p / Super-K | M_GUT / M_lat (%)");
    println!("  ----------------------------------------------------------------------------------------------------------------");
    for (as_val, shift) in [
        (0.1162_f64, "-2 sigma"),
        (0.1171, "-1 sigma"),
        (0.1180, "central"),
        (0.1189, "+1 sigma"),
        (0.1198, "+2 sigma"),
    ] {
        let y = build_y_mt(3, as_val, SIN2_W, ALPHA_EM_INV);
        let p = ps3_solve(&model3, y, [0.0; 3], [0.0; 3], Some(20.3), 200, 800)
            .expect("alpha_s scan point must have a root");
        let tau = proton_lifetime_yr(p.m_gut, 1.0 / p.alpha_gut_inv);
        println!("  {:>12.4} | {:<6} | {:>10.2e} | {:>11.2e} | {:>12.2} | {:>9.2e} | {:>15.1} | {:>12.2}",
            as_val, shift, p.m_ps, p.m_gut, p.alpha_gut_inv, tau, tau / TAU_SK, 100.0 * p.m_gut / m_lat_canon);
    }
    println!("  ----------------------------------------------------------------------------------------------------------------");

    println!("\n[Audit 2b-ii] One-sigma propagation of sin^2 theta_W and alpha_em^-1 (alpha_s fixed at 0.1180)");
    println!("  ----------------------------------------------------------------------------------------------------------------");
    println!("  input variation          | M_PS (GeV) | M_GUT (GeV) | alpha_GUT^-1 | tau_p (yr) | tau_p / Super-K");
    println!("  ----------------------------------------------------------------------------------------------------------------");
    for (label, s2w, aem) in [
        ("sin^2 thW -1 sigma", SIN2_W - 0.00004, ALPHA_EM_INV),
        ("sin^2 thW +1 sigma", SIN2_W + 0.00004, ALPHA_EM_INV),
        ("alpha_em^-1 -1 sigma", SIN2_W, ALPHA_EM_INV - 0.009),
        ("alpha_em^-1 +1 sigma", SIN2_W, ALPHA_EM_INV + 0.009),
    ] {
        let y = build_y_mt(3, ALPHA_S_MZ, s2w, aem);
        let p = ps3_solve(&model3, y, [0.0; 3], [0.0; 3], Some(20.3), 200, 800)
            .expect("electroweak input scan point must have a root");
        let tau = proton_lifetime_yr(p.m_gut, 1.0 / p.alpha_gut_inv);
        println!("  {:<24} | {:>10.2e} | {:>11.2e} | {:>12.2} | {:>9.2e} | {:>15.1}",
            label, p.m_ps, p.m_gut, p.alpha_gut_inv, tau, tau / TAU_SK);
    }
    println!("  ----------------------------------------------------------------------------------------------------------------");

    // [Audit 2c] 1000-sample 1-loop heavy-threshold matching scan
    println!("\n[Audit 2c] 1-loop heavy-threshold matching scan: 1000 uniform samples");
    println!("  Sampling: 6 log-ratios ln(M_heavy/M_scale) uniform in [-ln3,+ln3], mapped to Delta lambda in [-2,+2];");
    println!("            delta(alpha_i^-1) = -Delta lambda/(2 pi) at M_PS (4c,2L,2R) and at M_GUT (4c,2L,2R);");
    println!("            hadronic matrix element |alpha_H| multiplied by a uniform factor in [0.9,1.1] (tau_p ~ 1/alpha_H^2).");
    println!("  Deterministic LCG seed = 0x504434315F544155; alpha_s(M_Z) fixed at 0.1180 in this scan.");
    let seed = 0x5044_3431_5F54_4155_u64;
    let mut rng = Lcg::new(seed);
    let n_mc = 1000usize;
    let mut mps_v: Vec<f64> = Vec::with_capacity(n_mc);
    let mut mgut_v: Vec<f64> = Vec::with_capacity(n_mc);
    let mut agut_v: Vec<f64> = Vec::with_capacity(n_mc);
    let mut tau_v: Vec<f64> = Vec::with_capacity(n_mc);
    let mut n_ok = 0usize;
    let mut n_sk = 0usize;
    let mut n_hk = 0usize;
    let ln3 = 3.0_f64.ln();
    for _ in 0..n_mc {
        let mut dps = [0.0_f64; 3];
        let mut dgut = [0.0_f64; 3];
        for k in 0..3 {
            let lr_ps = -ln3 + 2.0 * ln3 * rng.u01();
            let dl_ps = 2.0 * lr_ps / ln3;
            dps[k] = -dl_ps / (2.0 * PI);
            let lr_gut = -ln3 + 2.0 * ln3 * rng.u01();
            let dl_gut = 2.0 * lr_gut / ln3;
            dgut[k] = -dl_gut / (2.0 * PI);
        }
        let me = 0.9 + 0.2 * rng.u01();
        if let Some(p) = ps3_solve(&model3, y_mt, dps, dgut, Some(base.t_ps), 100, 300) {
            let tau = proton_lifetime_yr(p.m_gut, 1.0 / p.alpha_gut_inv) / (me * me);
            mps_v.push(p.m_ps);
            mgut_v.push(p.m_gut);
            agut_v.push(p.alpha_gut_inv);
            tau_v.push(tau);
            n_ok += 1;
            if tau > TAU_SK { n_sk += 1; }
            if tau > TAU_SK && tau < 1.0e36 { n_hk += 1; }
        }
    }
    let (mps_lo68, mps_50, mps_hi68, mps_lo95, mps_hi95) = log_band(mps_v.clone());
    let (mgut_lo68, mgut_50, mgut_hi68, mgut_lo95, mgut_hi95) = log_band(mgut_v.clone());
    let (ag_lo68, ag_50, ag_hi68, ag_lo95, ag_hi95) = linear_band(agut_v.clone());
    let (tau_lo68, tau_50, tau_hi68, tau_lo95, tau_hi95) = log_band(tau_v.clone());
    println!("  --------------------------------------------------------------------------------------------------------------------------");
    println!("  quantity      | median      | 68% band                 | 95% band                 | 95 band ratio");
    println!("  --------------------------------------------------------------------------------------------------------------------------");
    println!("  M_PS (GeV)    | {:>11.3e} | [{:>9.2e}, {:>9.2e}] | [{:>9.2e}, {:>9.2e}] | {:>9.2}", mps_50, mps_lo68, mps_hi68, mps_lo95, mps_hi95, mps_hi95 / mps_lo95);
    println!("  M_GUT (GeV)   | {:>11.3e} | [{:>9.2e}, {:>9.2e}] | [{:>9.2e}, {:>9.2e}] | {:>9.2}", mgut_50, mgut_lo68, mgut_hi68, mgut_lo95, mgut_hi95, mgut_hi95 / mgut_lo95);
    println!("  alpha_GUT^-1  | {:>11.2} | [{:>9.2}, {:>9.2}] | [{:>9.2}, {:>9.2}] | {:>9.2}", ag_50, ag_lo68, ag_hi68, ag_lo95, ag_hi95, ag_hi95 / ag_lo95);
    println!("  tau_p (yr)    | {:>11.3e} | [{:>9.2e}, {:>9.2e}] | [{:>9.2e}, {:>9.2e}] | {:>9.1}", tau_50, tau_lo68, tau_hi68, tau_lo95, tau_hi95, tau_hi95 / tau_lo95);
    println!("  --------------------------------------------------------------------------------------------------------------------------");
    println!("  valid roots = {}/{} ({:.1}%) | tau_p > Super-K 2.4e34 yr: {}/{} ({:.1}%)",
        n_ok, n_mc, 100.0 * n_ok as f64 / n_mc as f64, n_sk, n_ok, 100.0 * n_sk as f64 / n_ok.max(1) as f64);
    println!("  Hyper-K window 2.4e34 < tau_p < 1e36 yr: {}/{} ({:.1}%) | tau_p < 1e36 yr (all valid): {:.1}%",
        n_hk, n_ok, 100.0 * n_hk as f64 / n_ok.max(1) as f64,
        100.0 * tau_v.iter().filter(|&&x| x < 1.0e36).count() as f64 / n_ok.max(1) as f64);
    println!("  => 1-loop thresholds widen M_GUT by a factor {:.1} and tau_p by {:.1}; the Super-K conclusion remains {}.",
        mgut_hi95 / mgut_lo95, tau_hi95 / tau_lo95, if n_sk == n_ok { "PASS" } else { "sample dependent" });

    // -------------------------------------------------------------------------
    // [Audit 3] UV dof feedback on kappa_SM and M_lat
    // -------------------------------------------------------------------------
    println!("\n[Audit 3] UV new-degree-of-freedom feedback on kappa_SM / M_lat and the single-cutoff Lambda/M_P identity");
    println!("  Definition: kappa_SM = 2 sqrt(N_eff alpha_E8), alpha_E8 = {:.5}; N_eff = N_B + eta N_F, N_F = 2 N_Weyl.", ALPHA_E8);
    println!("  Reference level 1: N_B = 28, N_Weyl = 45 (N_F = 90), eta = 1 -> N_eff = 118 -> kappa = 3.566 -> M_lat = 3.424e18 GeV.");
    let levels = [
        ("1 pure SM", 28.0_f64, 45.0_f64),
        ("2 SM + 3 nu_R", 28.0, 48.0),
        ("3 PS-3 3x27_F + Phi + Delta_R", 110.0, 81.0),
        ("4 full E6 gauge + 3x27_F + breaking Higgs", 380.0, 81.0),
    ];
    println!("\n[Audit 3a] Four UV levels at eta = 1 (matter counted with unit per-Weyl weight)");
    println!("  ----------------------------------------------------------------------------------------------------------------------");
    println!("  level                                  | N_B  | N_Weyl | N_F  | N_eff | kappa_SM | M_lat (GeV) | M_lat/M_GUT | in band?");
    println!("  ----------------------------------------------------------------------------------------------------------------------");
    for (name, nb, nweyl) in levels {
        let nf = 2.0 * nweyl;
        let neff = nb + nf;
        let kappa = 2.0 * (neff * ALPHA_E8).sqrt();
        let m_lat = M_PLANCK / kappa;
        println!("  {:<38} | {:>4.0} | {:>6.0} | {:>4.0} | {:>5.0} | {:>8.3} | {:>11.3e} | {:>11.1} | {}",
            name, nb, nweyl, nf, neff, kappa, m_lat, m_lat / base.m_gut,
            if kappa >= KAPPA_BAND_LO && kappa <= KAPPA_BAND_HI { "YES" } else { "NO" });
    }
    println!("  ----------------------------------------------------------------------------------------------------------------------");
    println!("  Level 4 counting: N_B = 156 (78 E6 vectors x 2) + 156 (complex 78_H) + 8 (Phi) + 60 (Delta_R) = 380;");
    println!("                    N_Weyl = 3 x 27 = 81.  The breaking-Higgs sector is not unique; this is the conservative");
    println!("                    maximal set used by the 10B-m1 Pati-Salam chain, quoted to expose the UV sensitivity.");
    println!("                    Alternative E6-only breaking (78_H, no Phi/Delta_R): N_B = 312, N_eff = 474, kappa = 7.147,");
    println!("                    M_lat = 1.708e18 GeV; the qualitative conclusion (outside the band, M_lat > M_GUT) is unchanged.");
    let ps3_nf = 162.0_f64;
    let ps3_nb = 110.0_f64;
    assert!((ps3_nf - 2.0 * 81.0).abs() < 1e-12 && (ps3_nb - 110.0).abs() < 1e-12);

    println!("\n[Audit 3b] Per-Weyl fermion weight eta in {{0.5, 1.0, 2.0}}: N_eff = N_B + eta N_F");
    println!("  -----------------------------------------------------------------------------------------------------------------------------");
    println!("  level                                  | eta  | N_eff | kappa_SM | M_lat (GeV) | M_lat/M_GUT | band [2.80,4.73]");
    println!("  -----------------------------------------------------------------------------------------------------------------------------");
    for (name, nb, nweyl) in levels {
        let nf = 2.0 * nweyl;
        for eta in [0.5_f64, 1.0, 2.0] {
            let neff = nb + eta * nf;
            let kappa = 2.0 * (neff * ALPHA_E8).sqrt();
            let m_lat = M_PLANCK / kappa;
            println!("  {:<38} | {:>4.1} | {:>5.1} | {:>8.3} | {:>11.3e} | {:>11.1} | {}",
                name, eta, neff, kappa, m_lat, m_lat / base.m_gut,
                if kappa >= KAPPA_BAND_LO && kappa <= KAPPA_BAND_HI { "inside" } else if kappa < KAPPA_BAND_LO { "below" } else { "above" });
        }
    }
    println!("  -----------------------------------------------------------------------------------------------------------------------------");
    println!("  => eta = 0.5 reproduces the lower band edge (2.805); eta = 2 lands at 4.734, essentially the upper edge 4.73;");
    println!("     PS-3 and full E6 exceed the band at eta = 1, so UV dof feedback is a leading systematic for Paper 4.");

    println!("\n[Audit 3c] Single-cutoff identity: Lambda/M_P = sqrt((2 f0/f2)(T_tot/N_Weyl) alpha_GUT)");
    let alpha_gut = 1.0 / base.alpha_gut_inv;
    println!("  alpha_GUT = 1/{:.2} = {:.6}; M_GUT = {:.3e} GeV; canonical M_lat = {:.3e} GeV", base.alpha_gut_inv, alpha_gut, base.m_gut, m_lat_canon);
    println!("  ---------------------------------------------------------------------------------------------------------------------------------------");
    println!("  sector     | T_tot/N_Weyl | f0/f2 | Lambda (GeV) | Lambda/M_P | Lambda/M_lat | Lambda/M_GUT | M_lat/M_GUT | verdict");
    println!("  ---------------------------------------------------------------------------------------------------------------------------------------");
    for (sector, ratio) in [("PS-3", 9.0_f64 / 81.0), ("SM+3nu_R", 6.0_f64 / 48.0)] {
        for f_ratio in [0.5_f64, 1.0, 2.0] {
            let lambda = M_PLANCK * (2.0 * f_ratio * ratio * alpha_gut).sqrt();
            let ok = lambda > 10.0 * base.m_gut && m_lat_canon > 10.0 * base.m_gut;
            println!("  {:<10} | {:>12.6} | {:>5.1} | {:>12.3e} | {:>10.4} | {:>12.4} | {:>12.1} | {:>11.1} | {}",
                sector, ratio, f_ratio, lambda, lambda / M_PLANCK, lambda / m_lat_canon, lambda / base.m_gut, m_lat_canon / base.m_gut,
                if ok { "M_GUT << Lambda, M_lat PASS" } else { "CHECK" });
        }
    }
    println!("  ---------------------------------------------------------------------------------------------------------------------------------------");
    println!("  => for all f0/f2 the cutoff sits between M_GUT and M_lat: 67-143x above M_GUT and 0.18-0.39 of M_lat.");

    // -------------------------------------------------------------------------
    // [Audit 4] 10D A5 flavour vs NuFIT 6.0 and future experiments
    // -------------------------------------------------------------------------
    println!("\n[Audit 4] 10D A5 flavour: GR1 + U12(theta_e) vs NuFIT 6.0 (NO, IC24 with/without SK-atm)");
    println!("  NuFIT 6.0 NO + SK-atm: sin^2 th12 = 0.308 +/- 0.0115, sin^2 th13 = 0.02215 +/- 0.00057,");
    println!("                         sin^2 th23 = 0.470 (published +0.017/-0.013; chi^2 uses 0.015), delta_CP = 212 (published +26/-41; chi^2 uses 33.5) deg.");
    println!("  NuFIT 6.0 NO no SK-atm: sin^2 th23 = 0.546 (chi^2 uses 0.021), delta_CP = 177 (published +19/-20; chi^2 uses 19.5) deg,");
    println!("                         sin^2 th12 and sin^2 th13 unchanged. This is the atmospheric interface split.");
    let u_gr1 = build_lo_mixing_matrix((1.0 / PHI).atan());
    let th_e_best = (2.0_f64.sqrt() * NUFIT_NO_SK.s13.sqrt()).asin();
    let th_e_cab = SIN_THETA_CABIBBO.asin();
    let psi_best = solve_psi_for_s12(u_gr1, th_e_best, NUFIT_NO_SK.s12)
        .expect("GR1 best-fit charged-lepton rotation must solve");
    let u_best = build_u12_dag(th_e_best, psi_best).mul(u_gr1);
    let p_best = extract_pmns_exact(u_best);
    let psi_cab = solve_psi_for_s12(u_gr1, th_e_cab, NUFIT_NO_SK.s12)
        .expect("GR1 Cabibbo baseline rotation must solve");
    let u_cab = build_u12_dag(th_e_cab, psi_cab).mul(u_gr1);
    let p_cab = extract_pmns_exact(u_cab);
    let p_tm2 = extract_pmns_exact(build_pdg_pmns(0.28265, 0.48867, 0.02215, p_best.delta_deg));
    let j_nufit = extract_pmns_exact(build_pdg_pmns(
        NUFIT_NO_SK.s12, NUFIT_NO_SK.s23, NUFIT_NO_SK.s13, NUFIT_NO_SK.dcp,
    ))
    .j_cp;

    println!("\n[Audit 4a] Five observables and pulls (values rounded for display, chi^2 computed at full precision)");
    println!("  model                          | sin^2 th12 | sin^2 th23 | sin^2 th13 | delta_CP (deg) | J_CP      | chi^2 (+SK) | chi^2 (no SK)");
    println!("  ------------------------------------------------------------------------------------------------------------------------------------");
    for (name, p) in [
        ("GR1+U12, theta_e = theta_C", &p_cab),
        ("GR1+U12, best fit 12.15 deg", &p_best),
        ("GR1-TM2 (texture-zero)", &p_tm2),
    ] {
        println!("  {:<30} | {:>10.5} | {:>10.5} | {:>10.5} | {:>14.2} | {:>+9.5} | {:>11.3} | {:>12.3}",
            name, p.s12_sq, p.s23_sq, p.s13_sq, p.delta_deg, p.j_cp, chi2_set(p, &NUFIT_NO_SK), chi2_set(p, &NUFIT_NO_NOSK));
    }
    println!("  ------------------------------------------------------------------------------------------------------------------------------------");
    println!("  GR1-TM2 definition: the 10D column-preserving texture-zero point with sin^2 th12 = 0.28265;");
    println!("  s23, s13 and delta_CP are held at the GR1+U12 best-fit values, so only the solar angle is shifted.");
    println!("  NuFIT 6.0 reference point      | {:>10.5} | {:>10.5} | {:>10.5} | {:>14.2} | {:>+9.5} | {:>11.3} | {:>12.3}",
        NUFIT_NO_SK.s12, NUFIT_NO_SK.s23, NUFIT_NO_SK.s13, NUFIT_NO_SK.dcp, j_nufit, 0.0, 0.0);
    println!("  ------------------------------------------------------------------------------------------------------------------------------------");
    println!("  reference cross-check: theta_e(best) = {:.4} deg, theta_C = {:.4} deg, ratio = {:.4}; psi(best) = {:.4} rad",
        th_e_best.to_degrees(), th_e_cab.to_degrees(), th_e_best / th_e_cab, psi_best);
    println!("  sin^2 th13 prediction at theta_e = theta_C: {:.6} (0.5 sin^2 theta_C), pull vs NuFIT = {:+.2} sigma",
        p_cab.s13_sq, pull_sym(p_cab.s13_sq, NUFIT_NO_SK.s13, NUFIT_NO_SK.s13e));
    assert!((p_best.s12_sq - 0.308).abs() < 1e-10);
    assert!((p_best.s13_sq - 0.02215).abs() < 1e-8);
    assert!((p_tm2.s12_sq - 0.28265).abs() < 1e-9);

    println!("\n[Audit 4a-ii] Pull table against the two NuFIT 6.0 atmospheric interfaces");
    println!("  model                          | pull s12 (+SK/no-SK) | pull s23 (+SK/no-SK) | pull s13 | pull delta (+SK/no-SK)");
    println!("  -----------------------------------------------------------------------------------------------------------------------");
    for (name, p) in [
        ("GR1+U12, theta_e = theta_C", &p_cab),
        ("GR1+U12, best fit 12.15 deg", &p_best),
        ("GR1-TM2 (texture-zero)", &p_tm2),
    ] {
        let p12 = pull_sym(p.s12_sq, NUFIT_NO_SK.s12, NUFIT_NO_SK.s12e);
        let p13 = pull_sym(p.s13_sq, NUFIT_NO_SK.s13, NUFIT_NO_SK.s13e);
        let p23a = pull_asym(p.s23_sq, NUFIT_NO_SK.s23, NUFIT_NO_SK.s23e_lo, NUFIT_NO_SK.s23e_hi);
        let p23b = pull_asym(p.s23_sq, NUFIT_NO_NOSK.s23, NUFIT_NO_NOSK.s23e_lo, NUFIT_NO_NOSK.s23e_hi);
        let pda = delta_pull(p.delta_deg, NUFIT_NO_SK.dcp, NUFIT_NO_SK.dcpe_lo, NUFIT_NO_SK.dcpe_hi);
        let pdb = delta_pull(p.delta_deg, NUFIT_NO_NOSK.dcp, NUFIT_NO_NOSK.dcpe_lo, NUFIT_NO_NOSK.dcpe_hi);
        println!("  {:<30} | {:>+8.2} / {:>+7.2}   | {:>+8.2} / {:>+7.2}   | {:>+8.2} | {:>+8.2} / {:>+7.2}",
            name, p12, p12, p23a, p23b, p13, pda, pdb);
    }
    println!("  -----------------------------------------------------------------------------------------------------------------------");
    println!("  => the Cabibbo baseline is excluded by sin^2 th13 at +{:.2} sigma (+SK); the 12.15 deg point survives with chi^2 = {:.2} (+SK).",
        pull_sym(p_cab.s13_sq, NUFIT_NO_SK.s13, NUFIT_NO_SK.s13e), chi2_set(&p_best, &NUFIT_NO_SK));
    println!("  => the no-SK interface prefers delta_CP = 177 deg and shifts the best-fit point to chi^2 = {:.2}; this is the dominant Paper 4 systematic.",
        chi2_set(&p_best, &NUFIT_NO_NOSK));

    // [Audit 4b] Paper 1 v1.2.2 interface table (lead request)
    println!("\n[Audit 4b] Paper 1 v1.2.2 CMB birefringence interface and ground-spin safety headroom");
    let beta_cmb = 0.366_f64;
    let beta_alpha0 = 0.277_f64;
    let beta_2sigma_tot = 1.632_f64;
    let headroom = beta_2sigma_tot - beta_cmb;
    let diff_cmb_alpha0 = beta_cmb - beta_alpha0;
    let pass = headroom > 0.0 && beta_alpha0.abs() < beta_2sigma_tot;
    println!("  Inputs (Paper 1 v1.2.2, not refitted here): beta_CMB = {:+.3} deg, beta(alpha=0) = {:+.3} deg, 2sigma_tot = {:+.3} deg",
        beta_cmb, beta_alpha0, beta_2sigma_tot);
    println!("  ----------------------------------------------------------------------------------------------------");
    println!("  headroom = 2sigma_tot - beta_CMB        = {:+.3} deg", headroom);
    println!("  beta_CMB - beta(alpha=0)                = {:+.3} deg (absolute difference {:.3} deg)", diff_cmb_alpha0, diff_cmb_alpha0.abs());
    println!("  beta(alpha=0) - beta_CMB                = {:+.3} deg", -diff_cmb_alpha0);
    println!("  |beta(alpha=0)|                          = {:.3} deg", beta_alpha0.abs());
    println!("  pass criterion: headroom > 0 AND |beta(alpha=0)| < 2sigma_tot -> {:?}", pass);
    println!("  ----------------------------------------------------------------------------------------------------");
    println!("  => ground-spin channel is safe with headroom = {:+.3} deg ({:.1}% of the 2sigma budget) and beta(alpha=0) well inside the envelope.",
        headroom, 100.0 * headroom / beta_2sigma_tot);
    println!("  => this is the Paper 1 interface value only; Paper 4 performs no new CMB fit.");
    assert!(pass, "Paper 1 v1.2.2 headroom criterion failed");
    assert!((headroom - 1.266).abs() < 1e-12);
    assert!((diff_cmb_alpha0 - 0.089).abs() < 1e-12);
    println!("  Paper 1 v1.2.2 interface: headroom = +1.266 deg; beta_CMB - beta(alpha=0) = +0.089 deg; criterion PASS.");

    
    println!("\n[Audit 4c] JUNO (2026-2028) and DUNE/Hyper-K (2028-2035) 3-sigma / 5-sigma falsification thresholds");
    println!("  Projected 1-sigma: JUNO s12 0.0020, s23 0.010, s13 0.00020, delta 25 deg, J 0.0030;");
    println!("                     DUNE/HK s12 0.0008, s23 0.004, s13 0.00010, delta 8 deg, J 0.0015.");
    println!("  A model is falsified at k sigma if the future measured value lies outside prediction +/- k sigma_proj.");
    let exps = [
        ("JUNO 2026-2028", 0.0020_f64, 0.010, 0.00020, 25.0, 0.0030),
        ("DUNE/HK 2028-2035", 0.0008, 0.004, 0.00010, 8.0, 0.0015),
    ];
    for (ename, s12e, s23e, s13e, dcpe, je) in exps {
        println!("\n  [{}]", ename);
        println!("  ------------------------------------------------------------------------------------------------------------------------------------------");
        println!("  model                          | observable | prediction | 1 sigma | 3 sigma interval | 5 sigma interval | |pred-NuFIT|/sigma | status");
        println!("  ------------------------------------------------------------------------------------------------------------------------------------------");
        for (name, p) in [
            ("GR1+U12 best", &p_best),
            ("GR1-TM2", &p_tm2),
        ] {
            let obs = [
                ("sin^2 th12", p.s12_sq, NUFIT_NO_SK.s12, s12e),
                ("sin^2 th23", p.s23_sq, NUFIT_NO_SK.s23, s23e),
                ("sin^2 th13", p.s13_sq, NUFIT_NO_SK.s13, s13e),
                ("delta_CP", p.delta_deg, NUFIT_NO_SK.dcp, dcpe),
                ("J_CP", p.j_cp, j_nufit, je),
            ];
            for (oname, pred, refv, sig) in obs {
                let d = (pred - refv).abs();
                let d3 = 3.0 * sig;
                let d5 = 5.0 * sig;
                let sig_now = d / sig;
                let status = if d5 < d { "already >5 sigma" } else if d3 < d { "already >3 sigma" } else { "testable" };
                if oname == "delta_CP" {
                    let i3 = fmt_delta_interval(pred, d3);
                    let i5 = fmt_delta_interval(pred, d5);
                    println!("  {:<30} | {:<10} | {:>10.3} | {:>7.2} | {:>28} | {:>28} | {:>17.1} | {}",
                        name, oname, pred, sig, i3, i5, sig_now, status);
                } else {
                    println!("  {:<30} | {:<10} | {:>10.5} | {:>7.4} | [{:>9.5},{:>9.5}] | [{:>9.5},{:>9.5}] | {:>17.1} | {}",
                        name, oname, pred, sig, pred - d3, pred + d3, pred - d5, pred + d5, sig_now, status);
                }
            }
        }
        println!("  ------------------------------------------------------------------------------------------------------------------------------------------");
    }
    println!("  Explicit kill thresholds (outside these intervals the model is falsified):");
    println!("  * GR1+U12 best (prediction = 0.30800, 0.48867, 0.02215, 287.06 deg):");
    for (tag, s12s, s23s, s13s, dcs) in [
        ("JUNO 3sigma", 0.0020_f64, 0.010, 0.00020, 25.0),
        ("JUNO 5sigma", 0.0020, 0.010, 0.00020, 25.0),
        ("DUNE/HK 3sigma", 0.0008, 0.004, 0.00010, 8.0),
        ("DUNE/HK 5sigma", 0.0008, 0.004, 0.00010, 8.0),
    ] {
        let k = if tag.contains("5sigma") { 5.0 } else { 3.0 };
        let d12 = k * s12s;
        let d23 = k * s23s;
        let d13 = k * s13s;
        let dcp = k * dcs;
        println!("    {:<16} s12 [{:.4},{:.4}] | s23 [{:.4},{:.4}] | s13 [{:.5},{:.5}] | delta {}",
            tag, p_best.s12_sq - d12, p_best.s12_sq + d12,
            p_best.s23_sq - d23, p_best.s23_sq + d23,
            p_best.s13_sq - d13, p_best.s13_sq + d13,
            fmt_delta_interval(p_best.delta_deg, dcp));
    }
    println!("  * GR1-TM2 (prediction sin^2 th12 = 0.28265):");
    println!("    JUNO 3sigma s12 [{:.4},{:.4}] | JUNO 5sigma s12 [{:.4},{:.4}] (current NuFIT 0.308 is {:.1} sigma away)",
        p_tm2.s12_sq - 3.0 * 0.0020, p_tm2.s12_sq + 3.0 * 0.0020,
        p_tm2.s12_sq - 5.0 * 0.0020, p_tm2.s12_sq + 5.0 * 0.0020,
        (p_tm2.s12_sq - NUFIT_NO_SK.s12).abs() / 0.0020);
    println!("    DUNE/HK 3sigma s12 [{:.4},{:.4}] | DUNE/HK 5sigma s12 [{:.4},{:.4}]",
        p_tm2.s12_sq - 3.0 * 0.0008, p_tm2.s12_sq + 3.0 * 0.0008,
        p_tm2.s12_sq - 5.0 * 0.0008, p_tm2.s12_sq + 5.0 * 0.0008);
    println!("  Note: J_CP is derived from the same angles and delta_CP; its pull is a consistency diagnostic, not an");
    println!("        independent experimental channel. The primary falsifiers are s12 (JUNO) and delta_CP (DUNE/HK).");

    // -------------------------------------------------------------------------
    // Final verdict and wall time
    // -------------------------------------------------------------------------
    println!("\n======================================================================================================================");
    println!("[p4-t1] summary");
    println!("  [Audit 1]  canonical kappa = 3.566 (M_lat = 3.424e18), historical 3.4092 (3.581e18); phason/LLR invariant; N_g = [3,4], AF = [3]");
    println!("  [Audit 1b] PS-1 96/66, PS-2 96/110, PS-3 162/110 all assert PASS");
    println!("  [Audit 2]  baseline M_GUT = {:.3e}, alpha_GUT^-1 = {:.2}, tau_p = {:.2e} yr; threshold bands reported", base.m_gut, base.alpha_gut_inv, tau_base);
    println!("  [Audit 3]  UV levels span kappa = 3.566 to 7.642; Lambda/M_P identity keeps M_GUT << Lambda, M_lat");
    println!("  [Audit 4]  GR1+U12 best chi^2(+SK) = {:.2}; GR1-TM2 chi^2(+SK) = {:.2}", chi2_set(&p_best, &NUFIT_NO_SK), chi2_set(&p_tm2, &NUFIT_NO_SK));
    println!("  Paper 1 v1.2.2 interface: headroom = +1.266 deg, beta_CMB - beta(alpha=0) = +0.089 deg, PASS");
    println!("======================================================================================================================");
    println!("[p4-t1] COMPLETE, total wall time {:.1}s", t0.elapsed().as_secs_f64());
}
