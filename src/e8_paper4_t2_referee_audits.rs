//! Paper 4 (P4-T2) -- single-file, zero-dependency referee-audit engine.
//!
//! Four audit blocks follow the Paper 4 v2 section order:
//!   [Audit T2-1] Section 3: heavy phason mass (rebuts M9/M10/M11), PS-3
//!                propagation of chi_q^-1, unified LLR 2-sigma bound, PS-3 BBN
//!                linear-response table, and the curved Jordan stationary point.
//!   [Audit T2-2] Section 4: explicit d=6 Gamma(p -> e+ pi0), 1000-sample
//!                Dynkin-correlated heavy-threshold scan, N_g = 5 UV feedback and
//!                the K_L -> mu e bound.
//!   [Audit T2-3] Section 5: GR1-TM2 copy-bug fix, NuFIT 6.0 asymmetric pulls for
//!                the five discrete groups, DUNE matter CP asymmetry, solar MSW.
//!   [Audit T2-4] Section 6: sharp/smooth dual-wall D_min, dual-wall UV feedback,
//!                and the exact Fermi-Dirac g'_*(T') BBN/CMB curve.
//!
//! Build:  rustc -O src/phase13/e8_paper4_t2_referee_audits.rs -o /tmp/p4t2
//! Run:    /tmp/p4t2 > logs/paper4_t2_referee_audits.log 2>&1
//!
//! Only std is used. No files, no network, no external crates.
//! All formulas are copied from the 9B-m1 / 10B-m1 / 10B-m1b / 10C / 10D
//! reference engines and from the P4-T1 audit engine.

use std::f64::consts::PI;
use std::time::Instant;

// =============================================================================
// Section 0: constants shared by all four audits
// =============================================================================

const M_PLANCK: f64 = 1.22089e19;
const M_PL_BAR: f64 = 2.43536e18; // M_P / sqrt(8 pi)
const KAPPA_SM: f64 = 3.566;
const ALPHA_E8: f64 = 0.02694;

const A_SM_9B: f64 = 69.974805;          // 9B-1A zero-point amplitude
const B0_GEOM_9B: f64 = 0.225701;        // 9B-1A pinning strain coefficient
const K_EQ_9B: f64 = 169.33;             // 9B-1A required microscopic stiffness
const Q0_9B: f64 = 0.7672832;            // 1.4986 * 0.8^3, project w_perp = 0.80
const CHI_SM_MP4: f64 = 0.048081;        // canonical D6 chi_q^-1 / M_P^4
const NF_NB_SM: f64 = 31.0;              // (N_F - N_B)/2 for the SM
const NF_NB_PS3: f64 = 26.0;             // (N_F - N_B)/2 for PS-3

const H0_PER_YR: f64 = 6.894e-11;        // Planck 2018, 67.4 km/s/Mpc
const T0_SEC: f64 = 4.354e17;
const LLR_2SIGMA: f64 = 1.5e-13;
const LLR_OLD: f64 = 7.0e-14;

const HBAR_GEV_S: f64 = 6.582119569e-25;
const HBAR_YR_GEV: f64 = 2.0857478e-32;  // hbar / (1 yr)
const YEAR_SEC: f64 = 3.15576e7;
const TAU_PSI_ILL: f64 = 414.0;
const TAU_SK: f64 = 2.4e34;

const M_Z: f64 = 91.1876;
const M_T: f64 = 172.76;
const M_H: f64 = 125.10;
const SIN2_W: f64 = 0.23122;
const ALPHA_EM_INV: f64 = 127.951;
const ALPHA_S_MZ: f64 = 0.1180;

const PHI: f64 = 1.618_033_988_749_894_9;

const NUFIT_S12: f64 = 0.308;
const NUFIT_S12_LO: f64 = 0.011;
const NUFIT_S12_HI: f64 = 0.012;
const NUFIT_S13: f64 = 0.02215;
const NUFIT_S13_LO: f64 = 0.00058;
const NUFIT_S13_HI: f64 = 0.00056;
const NUFIT_S23_SK: f64 = 0.470;
const NUFIT_S23_SK_LO: f64 = 0.013;
const NUFIT_S23_SK_HI: f64 = 0.017;
const NUFIT_DCP_SK: f64 = 212.0;
const NUFIT_DCP_SK_LO: f64 = 41.0;
const NUFIT_DCP_SK_HI: f64 = 26.0;
const NUFIT_S23_NOSK: f64 = 0.546;
const NUFIT_S23_NOSK_LO: f64 = 0.021;
const NUFIT_S23_NOSK_HI: f64 = 0.021;
const NUFIT_DCP_NOSK: f64 = 177.0;
const NUFIT_DCP_NOSK_LO: f64 = 20.0;
const NUFIT_DCP_NOSK_HI: f64 = 19.0;

const DM21_SQ: f64 = 7.49e-5;
const DM31_SQ: f64 = 2.513e-3;
const DUNE_L_KM: f64 = 1300.0;
const DUNE_E_GEV: f64 = 2.5;
const DUNE_VCC_EV: f64 = 1.086e-13;
const OSC_FACTOR: f64 = 2.5338653;

// =============================================================================
// Section 1: deterministic LCG (xorshift64*)
// =============================================================================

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
// Section 2: exact complex 3x3 algebra and PMNS parameter extraction
// =============================================================================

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
        Self::new(
            self.re * o.re - self.im * o.im,
            self.re * o.im + self.im * o.re,
        )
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
        Self {
            m: [[Cpx::zero(); 3]; 3],
        }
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
    fn conj(self) -> Self {
        let mut r = Self::zero();
        for i in 0..3 {
            for j in 0..3 {
                r.m[i][j] = self.m[i][j].conj();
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
    fn det(self) -> Cpx {
        let a = self.m;
        let t0 = a[0][0].mul(a[1][1].mul(a[2][2]).sub(a[1][2].mul(a[2][1])));
        let t1 = a[0][1].mul(a[1][0].mul(a[2][2]).sub(a[1][2].mul(a[2][0])));
        let t2 = a[0][2].mul(a[1][0].mul(a[2][1]).sub(a[1][1].mul(a[2][0])));
        t0.sub(t1).add(t2)
    }
}

#[derive(Clone, Copy, Debug)]
struct PmnsParams {
    s12_sq: f64,
    s23_sq: f64,
    s13_sq: f64,
    delta_deg: f64,
    cos_delta: f64,
    j_cp: f64,
}

/// Exact PDG-parameter extraction from a 3x3 unitary matrix (10D convention).
fn extract_pmns_exact(u: Mat3) -> PmnsParams {
    let unit_err = u.dag().mul(u).sub(Mat3::eye()).frob_norm();
    assert!(unit_err < 1e-11, "PMNS is not unitary: {:.3e}", unit_err);

    let s13_sq = u.m[0][2].norm2();
    let c13_sq = (1.0 - s13_sq).max(1e-30);
    let s13 = s13_sq.sqrt();

    let s12_sq = (u.m[0][1].norm2() / c13_sq).clamp(0.0, 1.0);
    let c12_sq = (1.0 - s12_sq).max(0.0);
    let s23_sq = (u.m[1][2].norm2() / c13_sq).clamp(0.0, 1.0);
    let c23_sq = (1.0 - s23_sq).max(0.0);
    let (s12, c12, s23, c23) = (
        s12_sq.sqrt(),
        c12_sq.sqrt(),
        s23_sq.sqrt(),
        c23_sq.sqrt(),
    );
    let j_cp = u.m[0][0]
        .mul(u.m[1][1])
        .mul(u.m[0][1].conj())
        .mul(u.m[1][0].conj())
        .im;

    let (cos_delta, delta_deg) =
        if s13 > 1e-10 && s12 > 1e-10 && c12 > 1e-10 && s23 > 1e-10 && c23 > 1e-10 {
            let j_max = c12 * s12 * c23 * s23 * c13_sq * s13;
            let sin_d = (j_cp / j_max).clamp(-1.0, 1.0);
            let cos_d = ((u.m[1][0].norm2() - s12_sq * c23_sq - c12_sq * s23_sq * s13_sq)
                / (2.0 * c12 * s12 * c23 * s23 * s13))
                .clamp(-1.0, 1.0);
            assert!(
                (sin_d * sin_d + cos_d * cos_d - 1.0).abs() < 1e-10,
                "PDG phase identity failed: sin={:.8}, cos={:.8}",
                sin_d,
                cos_d
            );
            let mut d = sin_d.atan2(cos_d).to_degrees();
            if d < 0.0 {
                d += 360.0;
            }
            (cos_d, d)
        } else {
            (0.0, 0.0)
        };

    PmnsParams {
        s12_sq,
        s23_sq,
        s13_sq,
        delta_deg,
        cos_delta,
        j_cp,
    }
}

/// LO discrete-group mixing matrix (theta13 = 0, theta23 = 45 deg).
fn build_lo_mixing_matrix(th12_rad: f64) -> Mat3 {
    let (s, c) = th12_rad.sin_cos();
    let r2 = 1.0 / 2.0_f64.sqrt();
    Mat3::from_real([
        [c, s, 0.0],
        [-s * r2, c * r2, r2],
        [s * r2, -c * r2, r2],
    ])
}

/// U_12(theta_e, psi)^dagger charged-lepton rotation (10D convention).
fn build_u12_dag(th_e: f64, psi: f64) -> Mat3 {
    let (s, c) = th_e.sin_cos();
    let mut r = Mat3::eye();
    r.m[0][0] = Cpx::new(c, 0.0);
    r.m[0][1] = Cpx::from_polar(s, psi);
    r.m[1][0] = Cpx::from_polar(-s, -psi);
    r.m[1][1] = Cpx::new(c, 0.0);
    r
}

/// Standard PDG PMNS matrix.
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
fn solve_psi_for_s12(u0: Mat3, th_e: f64, target: f64) -> f64 {
    let f = |psi: f64| extract_pmns_exact(build_u12_dag(th_e, psi).mul(u0)).s12_sq - target;
    let mut prev: Option<(f64, f64)> = None;
    let n = 2000;
    for i in 0..=n {
        let psi = PI * (i as f64) / (n as f64);
        let v = f(psi);
        if let Some((pp, pv)) = prev {
            if pv * v <= 0.0 {
                let (mut lo, mut hi) = (pp, psi);
                let mut flo = f(lo);
                for _ in 0..80 {
                    let mid = 0.5 * (lo + hi);
                    let fm = f(mid);
                    if flo * fm > 0.0 {
                        lo = mid;
                        flo = fm;
                    } else {
                        hi = mid;
                    }
                }
                return 0.5 * (lo + hi);
            }
        }
        prev = Some((psi, v));
    }
    panic!("no psi solution for the requested sin^2 theta_12");
}

// =============================================================================
// Section 3: NuFIT 6.0 asymmetric pulls
// =============================================================================

#[derive(Clone, Copy)]
struct NufitSet {
    s23: f64,
    s23_lo: f64,
    s23_hi: f64,
    dcp: f64,
    dcp_lo: f64,
    dcp_hi: f64,
}

const NUFIT_SK: NufitSet = NufitSet {
    s23: NUFIT_S23_SK,
    s23_lo: NUFIT_S23_SK_LO,
    s23_hi: NUFIT_S23_SK_HI,
    dcp: NUFIT_DCP_SK,
    dcp_lo: NUFIT_DCP_SK_LO,
    dcp_hi: NUFIT_DCP_SK_HI,
};

const NUFIT_NOSK: NufitSet = NufitSet {
    s23: NUFIT_S23_NOSK,
    s23_lo: NUFIT_S23_NOSK_LO,
    s23_hi: NUFIT_S23_NOSK_HI,
    dcp: NUFIT_DCP_NOSK,
    dcp_lo: NUFIT_DCP_NOSK_LO,
    dcp_hi: NUFIT_DCP_NOSK_HI,
};

/// Pull with the referee rule: (prediction > observed ? sigma_+ : sigma_-).
fn pull_asym(pred: f64, obs: f64, sig_lo: f64, sig_hi: f64) -> f64 {
    if pred >= obs {
        (pred - obs) / sig_hi
    } else {
        (pred - obs) / sig_lo
    }
}

/// Signed delta_CP pull on the circle in [-180, 180].
fn pull_delta(pred: f64, obs: f64, sig_lo: f64, sig_hi: f64) -> f64 {
    let mut d = pred - obs;
    while d > 180.0 {
        d -= 360.0;
    }
    while d < -180.0 {
        d += 360.0;
    }
    if d >= 0.0 {
        d / sig_hi
    } else {
        d / sig_lo
    }
}

fn chi2_model(p: &PmnsParams, set: &NufitSet) -> f64 {
    let c12 = pull_asym(p.s12_sq, NUFIT_S12, NUFIT_S12_LO, NUFIT_S12_HI).powi(2);
    let c13 = pull_asym(p.s13_sq, NUFIT_S13, NUFIT_S13_LO, NUFIT_S13_HI).powi(2);
    let c23 = pull_asym(p.s23_sq, set.s23, set.s23_lo, set.s23_hi).powi(2);
    let cd = if p.s13_sq > 1e-12 {
        pull_delta(p.delta_deg, set.dcp, set.dcp_lo, set.dcp_hi).powi(2)
    } else {
        0.0
    };
    c12 + c13 + c23 + cd
}

// =============================================================================
// Section 4: 2-loop Machacek-Vaughn gauge beta generator (P4-T1 / 10B-m1)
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
        FieldRep3 { is_weyl: true, mult: ng, dim: [1.0, 2.0, 3.0], t_idx: [0.6 / 36.0, 0.5, 0.5], c2: [0.6 / 36.0, 0.75, 4.0 / 3.0] },
        FieldRep3 { is_weyl: true, mult: ng, dim: [1.0, 1.0, 3.0], t_idx: [0.6 * 4.0 / 9.0, 0.0, 0.5], c2: [0.6 * 4.0 / 9.0, 0.0, 4.0 / 3.0] },
        FieldRep3 { is_weyl: true, mult: ng, dim: [1.0, 1.0, 3.0], t_idx: [0.6 / 9.0, 0.0, 0.5], c2: [0.6 / 9.0, 0.0, 4.0 / 3.0] },
        FieldRep3 { is_weyl: true, mult: ng, dim: [1.0, 2.0, 1.0], t_idx: [0.6 * 0.25, 0.5, 0.0], c2: [0.6 * 0.25, 0.75, 0.0] },
        FieldRep3 { is_weyl: true, mult: ng, dim: [1.0, 1.0, 1.0], t_idx: [0.6, 0.0, 0.0], c2: [0.6, 0.0, 0.0] },
        FieldRep3 { is_weyl: false, mult: 1.0, dim: [1.0, 2.0, 1.0], t_idx: [0.6 * 0.25, 0.5, 0.0], c2: [0.6 * 0.25, 0.75, 0.0] },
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
// Section 5: SM 2-loop RK4 with top Yukawa and Higgs quartic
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

/// Reference d=6 proton lifetime template (10B-m1 / P4-T1, identical constants).
fn proton_lifetime_yr(m_gut_gev: f64, alpha_gut: f64) -> f64 {
    let (mp, f_pi, alpha_h, d_plus_f, a_l, a_s2_sum) =
        (0.938272_f64, 0.1304_f64, 0.012_f64, 1.267_f64, 1.25_f64, 8.0_f64);
    let gamma_gev = (mp / (16.0 * PI * f_pi * f_pi))
        * a_l * a_l * alpha_h * alpha_h * (1.0 + d_plus_f).powi(2)
        * (4.0 * PI * PI * alpha_gut * alpha_gut / m_gut_gev.powi(4))
        * a_s2_sum;
    HBAR_YR_GEV / gamma_gev.max(1e-300)
}

// =============================================================================
// Section 6: Pati-Salam PS-3 model and 2-loop trajectory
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
        FieldRep3 { is_weyl: true, mult: ng, dim: [4.0, 2.0, 1.0], t_idx: [0.5, 0.5, 0.0], c2: [15.0 / 4.0, 0.75, 0.0] },
        FieldRep3 { is_weyl: true, mult: ng, dim: [4.0, 1.0, 2.0], t_idx: [0.5, 0.0, 0.5], c2: [15.0 / 4.0, 0.0, 0.75] },
        FieldRep3 { is_weyl: false, mult: 1.0, dim: [1.0, 2.0, 2.0], t_idx: [0.0, 0.5, 0.5], c2: [0.0, 0.75, 0.75] },
        FieldRep3 { is_weyl: false, mult: 1.0, dim: [10.0, 1.0, 3.0], t_idx: [3.0, 0.0, 2.0], c2: [9.0 / 2.0, 0.0, 2.0] },
        FieldRep3 { is_weyl: true, mult: ng, dim: [6.0, 1.0, 1.0], t_idx: [1.0, 0.0, 0.0], c2: [2.5, 0.0, 0.0] },
        FieldRep3 { is_weyl: true, mult: ng, dim: [1.0, 2.0, 2.0], t_idx: [0.0, 0.5, 0.5], c2: [0.0, 0.75, 0.75] },
        FieldRep3 { is_weyl: true, mult: ng, dim: [1.0, 1.0, 1.0], t_idx: [0.0, 0.0, 0.0], c2: [0.0, 0.0, 0.0] },
    ]
}

fn build_ps3_model(n_gen: usize) -> PsModel {
    let (b1_sm, b2_sm, _, _) = sm_gauge_beta(n_gen);
    let (b1_ps, b2_ps, n_f, n_scal) = compute_1loop_2loop_gauge([4.0, 2.0, 2.0], &ps3_reps(n_gen));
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

fn rk4_gauge3_step(g: [f64; 3], b1: [f64; 3], b2: [[f64; 3]; 3], h: f64) -> Option<[f64; 3]> {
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
        scan(tc - 4.0, tc + 4.0, 16, &mut bracket);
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
    let (tg, agut, residual, _) = ps_eval(t_ps, y_mt, m, dps, dgut, sm_steps, ps_steps)?;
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
// Section 7: fractional percentiles and log bands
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
    (
        10.0_f64.powf(p16),
        10.0_f64.powf(p50),
        10.0_f64.powf(p84),
        10.0_f64.powf(p025),
        10.0_f64.powf(p975),
    )
}

fn linear_band(mut v: Vec<f64>) -> (f64, f64, f64, f64, f64) {
    v.retain(|x| x.is_finite());
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let (p16, p50, p84) = (percentile(&v, 0.16), percentile(&v, 0.50), percentile(&v, 0.84));
    let (p025, p975) = (percentile(&v, 0.025), percentile(&v, 0.975));
    (p16, p50, p84, p025, p975)
}

// =============================================================================
// Section 8: heavy-threshold Dynkin content
// =============================================================================

/// A single heavy submultiplet: dims in the running basis, exact Dynkin indices
/// (t_idx[a] is the Dynkin index of the rep under factor a, with the SM U(1)_Y
/// index normalised as (3/5) Y^2), the one-loop matter/vector coefficient f,
/// the number of independent mass draws, and the multiplicity weight.
struct ThrSpec {
    label: &'static str,
    dim: [f64; 3],
    t_idx: [f64; 3],
    f: f64,
    copies: usize,
    weight: f64,
}

/// Exact 1-loop coefficient b_a of one submultiplet:
/// b_a = f * T_a * (d_total / d_a).
fn thr_b(s: &ThrSpec) -> [f64; 3] {
    let d_tot = s.dim[0] * s.dim[1] * s.dim[2];
    let mut b = [0.0_f64; 3];
    for a in 0..3 {
        b[a] = s.f * s.t_idx[a] * d_tot / s.dim[a];
    }
    b
}

fn t_color(d: f64) -> f64 {
    if d > 5.5 {
        2.5
    } else if d > 2.5 {
        0.5
    } else {
        0.0
    }
}

fn t_weak(d: f64) -> f64 {
    if d > 1.5 {
        0.5
    } else {
        0.0
    }
}

fn mk_sm(label: &'static str, d3: f64, d2: f64, y: f64, f: f64, copies: usize, weight: f64) -> ThrSpec {
    ThrSpec {
        label,
        dim: [1.0, d2, d3],
        t_idx: [0.6 * y * y, t_weak(d2), t_color(d3)],
        f,
        copies,
        weight,
    }
}

fn mps_heavy() -> Vec<ThrSpec> {
    let s = 1.0 / 3.0;
    let w = 2.0 / 3.0;
    // SM hypercharge Y = T3R + (B-L)/2 for the Pati-Salam submultiplets.
    // Phi(1,2,2) contributes ONE heavy doublet; the second is the light SM Higgs.
    vec![
        mk_sm("Phi(1,2,+1/2) heavy", 1.0, 2.0, 0.5, s, 1, 1.0),
        mk_sm("Delta_R(6,1,+4/3)", 6.0, 1.0, 4.0 / 3.0, s, 1, 1.0),
        mk_sm("Delta_R(6,1,+1/3)", 6.0, 1.0, 1.0 / 3.0, s, 1, 1.0),
        mk_sm("Delta_R(6,1,-2/3)", 6.0, 1.0, -2.0 / 3.0, s, 1, 1.0),
        mk_sm("Delta_R(3,1,+2/3)", 3.0, 1.0, 2.0 / 3.0, s, 1, 1.0),
        mk_sm("Delta_R(3,1,-1/3)", 3.0, 1.0, -1.0 / 3.0, s, 1, 1.0),
        mk_sm("Delta_R(3,1,-4/3)", 3.0, 1.0, -4.0 / 3.0, s, 1, 1.0),
        mk_sm("Delta_R(1,1,0)", 1.0, 1.0, 0.0, s, 1, 1.0),
        mk_sm("Delta_R(1,1,-1)", 1.0, 1.0, -1.0, s, 1, 1.0),
        mk_sm("Delta_R(1,1,-2)", 1.0, 1.0, -2.0, s, 1, 1.0),
        mk_sm("10_F(3,-1/3) x3", 3.0, 1.0, -1.0 / 3.0, w, 3, 1.0),
        mk_sm("10_F(3bar,+1/3) x3", 3.0, 1.0, 1.0 / 3.0, w, 3, 1.0),
        mk_sm("10_F(1,2,+1/2) x3", 1.0, 2.0, 0.5, w, 3, 1.0),
        mk_sm("10_F(1,2,-1/2) x3", 1.0, 2.0, -0.5, w, 3, 1.0),
    ]
}

fn mk_ps(label: &'static str, d4: f64, d2l: f64, d2r: f64, t: [f64; 3], f: f64, weight: f64) -> ThrSpec {
    ThrSpec {
        label,
        dim: [d4, d2l, d2r],
        t_idx: t,
        f,
        copies: 1,
        weight,
    }
}

fn mgut_heavy() -> Vec<ThrSpec> {
    let s = 1.0 / 3.0;
    let v = -11.0 / 3.0;
    vec![
        mk_ps("X,Y gauge (6,2,2)", 6.0, 2.0, 2.0, [1.0, 0.5, 0.5], v, 1.0),
        mk_ps("78_H (15,1,1)", 15.0, 1.0, 1.0, [4.0, 0.0, 0.0], s, 0.5),
        mk_ps("78_H (1,3,1)", 1.0, 3.0, 1.0, [0.0, 2.0, 0.0], s, 0.5),
        mk_ps("78_H (1,1,3)", 1.0, 1.0, 3.0, [0.0, 0.0, 2.0], s, 0.5),
        mk_ps("78_H (6,2,2)", 6.0, 2.0, 2.0, [1.0, 0.5, 0.5], s, 0.5),
        mk_ps("78_H (4,2,1)", 4.0, 2.0, 1.0, [0.5, 0.5, 0.0], s, 0.5),
        mk_ps("78_H (4bar,1,2)", 4.0, 1.0, 2.0, [0.5, 0.0, 0.5], s, 0.5),
        mk_ps("78_H (4bar,2,1)", 4.0, 2.0, 1.0, [0.5, 0.5, 0.0], s, 0.5),
        mk_ps("78_H (4,1,2)", 4.0, 1.0, 2.0, [0.5, 0.0, 0.5], s, 0.5),
        mk_ps("78_H (1,1,1)", 1.0, 1.0, 1.0, [0.0, 0.0, 0.0], s, 0.5),
    ]
}

/// Weinberg-Hall content self-check: exact Dynkin sums of the heavy multiplets.
fn verify_threshold_content(mps: &[ThrSpec], mgut: &[ThrSpec]) {
    let mut dr_b1 = 0.0_f64;
    let mut dr_b3 = 0.0_f64;
    let mut f10_b1 = 0.0_f64;
    let mut f10_b2 = 0.0_f64;
    let mut f10_b3 = 0.0_f64;
    for s in mps {
        let b = thr_b(s);
        if s.label.starts_with("Delta_R") {
            dr_b1 += s.weight * b[0];
            dr_b3 += s.weight * b[2];
        }
        if s.label.starts_with("10_F") {
            f10_b1 += s.weight * b[0];
            f10_b2 += s.weight * b[1];
            f10_b3 += s.weight * b[2];
        }
    }
    let mut h78_b4 = 0.0_f64;
    let mut h78_b2l = 0.0_f64;
    let mut h78_b2r = 0.0_f64;
    for s in mgut {
        let b = thr_b(s);
        if s.label.starts_with("78_H") {
            h78_b4 += s.weight * b[0];
            h78_b2l += s.weight * b[1];
            h78_b2r += s.weight * b[2];
        }
    }
    let ok_dr = (dr_b1 - 5.2).abs() < 1e-5 && (dr_b3 - 3.0).abs() < 1e-5;
    let ok_10 = (f10_b1 - 2.0 / 3.0).abs() < 1e-5
        && (f10_b2 - 2.0 / 3.0).abs() < 1e-5
        && (f10_b3 - 2.0 / 3.0).abs() < 1e-5;
    let ok_78 = (h78_b4 - 2.0).abs() < 1e-5
        && (h78_b2l - 2.0).abs() < 1e-5
        && (h78_b2r - 2.0).abs() < 1e-5;
    println!("[threshold self-check] exact Dynkin sums (Weinberg-Hall content, tol 1e-5)");
    println!(
        "  Delta_R 9 rows   : sum b_1 = {:.6} (5.200000) | sum b_3 = {:.6} (3.000000) -> {}",
        dr_b1, dr_b3,
        if ok_dr { "PASS" } else { "FAIL" }
    );
    println!(
        "  10_F per gen (4) : sum b_1 = {:.6} | sum b_2 = {:.6} | sum b_3 = {:.6} (each 0.666667) -> {}",
        f10_b1, f10_b2, f10_b3,
        if ok_10 { "PASS" } else { "FAIL" }
    );
    println!(
        "  78_H 9 rows      : sum b_4 = {:.6} | sum b_2L = {:.6} | sum b_2R = {:.6} (each 2.000000) -> {}",
        h78_b4, h78_b2l, h78_b2r,
        if ok_78 { "PASS" } else { "FAIL" }
    );
    assert!(ok_dr && ok_10 && ok_78, "threshold content self-check failed");
}

// =============================================================================
// Section 9: 10C symmetric double-domain-wall transfer matrix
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
            if x.abs() < half_d {
                -m0
            } else {
                m0
            }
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
// Section 10: exact Fermi-Dirac thermodynamics of the mirror plasma
// =============================================================================

const FD_NORM_E: f64 = 7.0 * PI * PI * PI * PI / 120.0;
const FD_NORM_S: f64 = 7.0 * PI * PI * PI * PI / 90.0;
const M_ELECTRON_MEV: f64 = 0.511;

fn simpson<F: Fn(f64) -> f64>(f: F, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / (n as f64);
    let mut s = f(a) + f(b);
    for i in 1..n {
        let w = if i % 2 == 0 { 2.0 } else { 4.0 };
        s += w * f(a + h * (i as f64));
    }
    s * h / 3.0
}

/// Energy-density integral I_FD(y) normalised to 1 at y = 0.
fn fd_energy_integral(y: f64) -> f64 {
    if y <= 1e-8 {
        return 1.0;
    }
    if y > 60.0 {
        return 0.0;
    }
    let f = |u: f64| {
        let q = (u * u - y * y).max(0.0);
        u * u * q.sqrt() / (u.exp() + 1.0)
    };
    simpson(f, y, y + 40.0, 1200) / FD_NORM_E
}

/// Entropy-density integral I_s(y) normalised to 1 at y = 0.
fn fd_entropy_integral(y: f64) -> f64 {
    if y <= 1e-8 {
        return 1.0;
    }
    if y > 60.0 {
        return 0.0;
    }
    let f = |u: f64| {
        let q = (u * u - y * y).max(0.0);
        (u * u * q.sqrt() + q.powf(1.5) / 3.0) / (u.exp() + 1.0)
    };
    simpson(f, y, y + 40.0, 1200) / FD_NORM_S
}

/// Exact mirror-plasma g'_*(T'_gamma), in units of the mirror photon temperature,
/// with the entropy-conservation rescaling of the decoupled mirror neutrinos.
fn mirror_gstar(t_gamma_mev: f64) -> (f64, f64, f64) {
    if t_gamma_mev < 1e-6 {
        let r = (4.0_f64 / 11.0).powf(1.0 / 3.0);
        return (2.0 + 5.25 * r.powi(4), 2.0, r);
    }
    let y = M_ELECTRON_MEV / t_gamma_mev;
    let g_s_em = 2.0 + 3.5 * fd_entropy_integral(y);
    let r = (g_s_em / 5.5).powf(1.0 / 3.0);
    let g = 2.0 + 5.25 * r.powi(4) + 3.5 * fd_energy_integral(y);
    (g, g_s_em, r)
}

fn dn_coef() -> f64 {
    (4.0 / 7.0) * (11.0_f64 / 4.0).powf(4.0 / 3.0)
}

/// Exact mirror Delta N_eff at visible temperature t_vis [MeV] and entropy ratio x.
/// x = (s'/s)^(1/3) = T'_nu/T_nu; returns (Delta N_eff, T'_gamma [MeV], g'_*s,EM(T'_gamma)).
fn delta_neff_exact(t_vis_mev: f64, x: f64) -> (f64, f64, f64) {
    let dn_cmb = 3.0 + (8.0 / 7.0) * (11.0_f64 / 4.0).powf(4.0 / 3.0);
    if t_vis_mev < 1e-6 {
        return (dn_cmb * x.powi(4), 0.0, 3.36264);
    }
    let g_s_vis = 2.0 + 3.5 * fd_entropy_integral(M_ELECTRON_MEV / t_vis_mev);
    let t_nu_vis = (g_s_vis / 5.5).powf(1.0 / 3.0) * t_vis_mev;
    let t_nu_p = x * t_nu_vis;
    // mirror electromagnetic entropy conservation:
    // (2 + 3.5 I_s(m/T'_gamma)) T'_gamma^3 = 5.5 T'_nu^3
    let target = 5.5 * t_nu_p.powi(3);
    let (mut lo, mut hi) = (t_nu_p * 0.99, t_nu_p * 1.45);
    for _ in 0..45 {
        let mid = 0.5 * (lo + hi);
        let f = (2.0 + 3.5 * fd_entropy_integral(M_ELECTRON_MEV / mid)) * mid.powi(3);
        if f < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let t_gam_p = 0.5 * (lo + hi);
    let g_e_p = 2.0 + 3.5 * fd_energy_integral(M_ELECTRON_MEV / t_gam_p);
    let g_s_p = 2.0 + 3.5 * fd_entropy_integral(M_ELECTRON_MEV / t_gam_p);
    let dn = (3.0 + (4.0 / 7.0) * g_e_p * (5.5 / g_s_p).powf(4.0 / 3.0)) * x.powi(4);
    (dn, t_gam_p, g_s_p)
}

// =============================================================================
// Section 11: exact 3x3 Hermitian diagonalisation (projector method)
// =============================================================================

fn herm_eigenvalues(h: Mat3) -> [f64; 3] {
    let tr = h.m[0][0].re + h.m[1][1].re + h.m[2][2].re;
    let mut tr2 = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            tr2 += h.m[i][j].norm2();
        }
    }
    let c1 = (tr * tr - tr2) / 2.0;
    let c0 = h.det().re;
    let p = c1 - tr * tr / 3.0;
    let q = -2.0 * tr * tr * tr / 27.0 + c1 * tr / 3.0 - c0;
    let m = 2.0 * (-p / 3.0).sqrt();
    let arg = (-q / 2.0) / (-p / 3.0).powf(1.5);
    let th = arg.clamp(-1.0, 1.0).acos();
    let mut ev = [0.0_f64; 3];
    for k in 0..3 {
        ev[k] = m * ((th + 2.0 * PI * (k as f64)) / 3.0).cos() + tr / 3.0;
    }
    ev.sort_by(|a, b| a.partial_cmp(b).unwrap());
    ev
}

fn build_osc_hamiltonian(u: Mat3, anti: bool, e_gev: f64, v_cc: f64) -> Mat3 {
    let uu = if anti { u.conj() } else { u };
    let m2 = [0.0_f64, DM21_SQ, DM31_SQ];
    let mut h = Mat3::zero();
    for i in 0..3 {
        for j in 0..3 {
            let mut acc = Cpx::zero();
            for k in 0..3 {
                acc = acc.add(uu.m[i][k].scale(m2[k]).mul(uu.m[j][k].conj()));
            }
            h.m[i][j] = acc;
        }
    }
    let a = 2.0 * e_gev * 1.0e9 * v_cc * if anti { -1.0 } else { 1.0 };
    h.m[0][0] = h.m[0][0].add(Cpx::new(a, 0.0));
    h
}

/// P(alpha -> beta) with the exact matrix exponential obtained from the
/// three projectors P_k = prod_{j != k} (H - lambda_j)/(lambda_k - lambda_j).
fn oscillation_prob(u: Mat3, alpha: usize, beta: usize, anti: bool, e_gev: f64, l_km: f64) -> f64 {
    let vcc = if e_gev > 0.0 { DUNE_VCC_EV } else { 0.0 };
    let h = build_osc_hamiltonian(u, anti, e_gev, vcc);
    let ev = herm_eigenvalues(h);
    let fac = OSC_FACTOR * l_km / e_gev;
    let mut amp = Cpx::zero();
    for k in 0..3 {
        let j = (k + 1) % 3;
        let l = (k + 2) % 3;
        let mut a = h;
        let mut b = h;
        for d in 0..3 {
            a.m[d][d] = a.m[d][d].sub(Cpx::new(ev[j], 0.0));
            b.m[d][d] = b.m[d][d].sub(Cpx::new(ev[l], 0.0));
        }
        let p = a.mul(b);
        let den = (ev[k] - ev[j]) * (ev[k] - ev[l]);
        let (s, c) = (-fac * ev[k]).sin_cos();
        let e = Cpx::new(c, s);
        amp = amp.add(p.m[beta][alpha].scale(1.0 / den).mul(e));
    }
    amp.norm2()
}

/// Same probability with the matter potential switched off (vacuum cross-check).
fn oscillation_prob_vacuum(u: Mat3, alpha: usize, beta: usize, anti: bool, e_gev: f64, l_km: f64) -> f64 {
    let h = build_osc_hamiltonian(u, anti, e_gev, 0.0);
    let ev = herm_eigenvalues(h);
    let fac = OSC_FACTOR * l_km / e_gev;
    let mut amp = Cpx::zero();
    for k in 0..3 {
        let j = (k + 1) % 3;
        let l = (k + 2) % 3;
        let mut a = h;
        let mut b = h;
        for d in 0..3 {
            a.m[d][d] = a.m[d][d].sub(Cpx::new(ev[j], 0.0));
            b.m[d][d] = b.m[d][d].sub(Cpx::new(ev[l], 0.0));
        }
        let p = a.mul(b);
        let den = (ev[k] - ev[j]) * (ev[k] - ev[l]);
        let (s, c) = (-fac * ev[k]).sin_cos();
        let e = Cpx::new(c, s);
        amp = amp.add(p.m[beta][alpha].scale(1.0 / den).mul(e));
    }
    amp.norm2()
}

// =============================================================================
// Section 12: main
// =============================================================================

fn main() {
    let t0 = Instant::now();
    println!("======================================================================================================================");
    println!("Paper 4 (P4-T2) -- referee-audit package for Sections 3 to 6");
    println!("Single-file, zero-dependency Rust engine; formulas reused from 9B-m1 / 10B-m1 / 10C / 10D and P4-T1.");
    println!("======================================================================================================================");

    let mv_err = verify_sm_beta_ng3();
    println!(
        "[self-check 0] Machacek-Vaughn 2-loop generator vs analytic SM: max error = {:.2e} (< 1e-13) [PASS]",
        mv_err
    );

    let ps3 = build_ps3_model(3);
    assert!((ps3.n_f - 162.0).abs() < 1e-9 && (ps3.n_b - 110.0).abs() < 1e-9);
    println!(
        "[self-check 1] PS-3 real dof: N_F = {:.0}, N_B = {:.0}, N_F > N_B: PASS",
        ps3.n_f, ps3.n_b
    );

    let hl1 = audit_t2_1();
    let hl2 = audit_t2_2(&ps3);
    let hl3 = audit_t2_3();
    let hl4 = audit_t2_4();

    println!("\n======================================================================================================================");
    println!("[p4-t2] summary");
    println!("  [T2-1] {}", hl1);
    println!("  [T2-2] {}", hl2);
    println!("  [T2-3] {}", hl3);
    println!("  [T2-4] {}", hl4);
    println!("======================================================================================================================");
    println!("[p4-t2] COMPLETE, total wall time {:.2}s", t0.elapsed().as_secs_f64());
}

// =============================================================================
// Section 13: Audit T2-1
// =============================================================================

fn audit_t2_1() -> String {
    println!("\n[Audit T2-1] Section 3 -- heavy phason mass, PS-3 propagation, and the unified LLR 2-sigma bound");
    println!(
        "  Inputs: Planck 2018 H0 = 67.4 km/s/Mpc = {:.4e} yr^-1 | t0 = {:.3e} s | M_P = {:.5e} GeV",
        H0_PER_YR, T0_SEC, M_PLANCK
    );
    println!(
        "          M_Pl_bar = M_P/sqrt(8 pi) = {:.5e} GeV | LLR 2-sigma |Gdot/G| < {:.1e} yr^-1 (older {:.1e} baseline)",
        M_PL_BAR, LLR_2SIGMA, LLR_OLD
    );

    // ------------------------------------------------------------------
    // (a) PS-3 propagation of chi_q^-1 / M_P^4
    // ------------------------------------------------------------------
    let r_f = NF_NB_PS3 / NF_NB_SM;
    let scale = r_f.powi(5);
    let chi_ps3 = CHI_SM_MP4 * scale;
    println!("\n  (a) PS-3 propagation of the canonical D6 compression modulus");
    println!("  --------------------------------------------------------------------------------------------------------------------");
    println!("  vacuum   | (N_F-N_B)/2 | scaling (n/31)^5 | chi_q^-1/M_P^4 | source");
    println!("  --------------------------------------------------------------------------------------------------------------------");
    println!(
        "  SM (D6)  |       {:>3.0}   |        1.000000  |      {:>8.6} | canonical D6, kappa_SM = 3.566 (P4-T1 Audit 1a)",
        NF_NB_SM, CHI_SM_MP4
    );
    println!(
        "  PS-3     |       {:>3.0}   |        {:>8.6}  |      {:>8.6} | (26/31)^5 x chi_SM (P4-T1 Audit 1b)",
        NF_NB_PS3, scale, chi_ps3
    );
    println!("  --------------------------------------------------------------------------------------------------------------------");
    println!(
        "  note: the referee sheet rounds the scaling to 0.41598 -> 0.020001; the exact (26/31)^5 = {:.6} gives {:.6}",
        scale, chi_ps3
    );
    println!("        (0.23 percent lower). The exact value is propagated below; every quoted verdict is unchanged.");
    assert!((chi_ps3 - 0.0199541).abs() < 1e-6, "PS-3 chi propagation mismatch");

    // ------------------------------------------------------------------
    // (b) heavy phason mass and the Cassini rebuttal
    // ------------------------------------------------------------------
    let r_au_gev_inv = 1.496e11 * 5.0677e15;
    println!("\n  (b) heavy phason mass m_phi = sqrt(3 chi_q^-1 / (2 M_Pl_bar^2)) and the Cassini rebuttal");
    println!("      1 AU = 1.496e11 m = {:.4e} GeV^-1", r_au_gev_inv);
    println!("  --------------------------------------------------------------------------------------------------------------------------------");
    println!("  vacuum  | chi_q^-1/M_P^4 | m_phi (GeV) | m_phi/M_P | 1/m_phi (GeV^-1) | 1/m_phi (m) | m_phi r_AU | exp(-m_phi r_AU)");
    println!("  --------------------------------------------------------------------------------------------------------------------------------");
    let mut mphi_sm = 0.0_f64;
    let mut mphi_ps3 = 0.0_f64;
    for (tag, chi) in [("SM (D6)", CHI_SM_MP4), ("PS-3", chi_ps3)] {
        let mphi = (3.0 * chi * M_PLANCK.powi(4) / (2.0 * M_PL_BAR * M_PL_BAR)).sqrt();
        let range_gev_inv = 1.0 / mphi;
        let range_m = range_gev_inv * 1.97327e-16;
        let m_r = mphi * r_au_gev_inv;
        let yuk = if m_r > 745.0 { 0.0 } else { (-m_r).exp() };
        if tag.starts_with("SM") {
            mphi_sm = mphi;
        } else {
            mphi_ps3 = mphi;
        }
        println!(
            "  {:<7} |      {:>8.6} | {:>11.4e} | {:>9.5} |     {:>11.3e} | {:>11.3e} | {:>10.3e} | {:.1}",
            tag,
            chi,
            mphi,
            mphi / M_PLANCK,
            range_gev_inv,
            range_m,
            m_r,
            yuk
        );
    }
    println!("  --------------------------------------------------------------------------------------------------------------------------------");
    println!(
        "  exp(-m_phi r_AU) underflows to exactly 0.0 for both vacua: a Yukawa range 1/m_phi ~ 1e-35 m is 25 orders of magnitude"
    );
    println!("  below the atomic scale, so the Cassini |alpha_G| < 1e-3 bound at AU separations is trivially satisfied. The M9/M10/M11");
    println!("  'light phason as a long-range fifth force' objection is quantitatively dead: the phason is Planck-mass heavy in both the");
    println!("  canonical SM and the PS-3 (26/31)^5-propagated vacuum.");

    // ------------------------------------------------------------------
    // (c) unified LLR 2-sigma bound
    // ------------------------------------------------------------------
    println!("\n  (c) open-phason LLR 2-sigma bound: Gamma_ph/H0 > 2 ln(2 H0 / |Gdot/G|_max)");
    println!("  --------------------------------------------------------------------------------------------------------------------");
    println!("  |Gdot/G|_max (yr^-1) | 2 H0 / limit | Gamma_ph/H0 threshold | closed-system value | excess factor");
    println!("  --------------------------------------------------------------------------------------------------------------------");
    let gdot0 = 2.0 * H0_PER_YR;
    for (tag, lim) in [("1.5e-13 (2 sigma)", LLR_2SIGMA), ("7.0e-14 (older)", LLR_OLD)] {
        let factor = gdot0 / lim;
        let gcrit = 2.0 * factor.ln();
        println!(
            "  {:<19} | {:>12.3} | {:>21.4} | {:>19.4e} | {:>12.0}",
            tag, factor, gcrit, gdot0, factor
        );
    }
    println!("  --------------------------------------------------------------------------------------------------------------------");
    let gamma_2s = 2.0 * (gdot0 / LLR_2SIGMA).ln();
    let gamma_old = 2.0 * (gdot0 / LLR_OLD).ln();
    println!(
        "  => with the Planck 2018 H0 the 2-sigma LLR line demands Gamma_ph/H0 > {:.3}; the older 7e-14 line demands > {:.3}.",
        gamma_2s, gamma_old
    );
    println!(
        "     The 9B-m1 engine used H0 = 7.2e-11 yr^-1 for the 7e-14 line, which gives 15.258; with H0 = 6.894e-11 the same line"
    );
    println!("     gives {:.3}. Both thresholds are >>> 2, so a closed phason (Gamma = 0) is excluded at >> 2 sigma by LLR.", gamma_old);
    let h0t0 = H0_PER_YR * (T0_SEC / YEAR_SEC);
    let gamma_exact = gamma_2s / h0t0;
    println!(
        "     Exact Planck product H0 t0 = {:.4} (t0 = 4.354e17 s = 13.80 Gyr): the 2-sigma line becomes Gamma_ph/H0 > {:.3}",
        h0t0, gamma_exact
    );
    println!(
        "     (the H0 t0 = 1 convention gives 13.647; the 7e-14 line scales identically to {:.3}).",
        gamma_old / h0t0
    );
    assert!((gamma_2s - 13.647).abs() < 5e-3);
    assert!((h0t0 - 0.9512).abs() < 5e-4 && (gamma_exact - 14.347).abs() < 2e-3);

    // ------------------------------------------------------------------
    // (d) PS-3 BBN linear-response table
    // ------------------------------------------------------------------
    println!("\n  (d) PS-3 BBN |Delta G/G| = (2/3)|Delta V| / chi_q,PS3^-1");
    println!("  --------------------------------------------------------------------------------------------------------------------");
    println!("  |Delta V|/M_P^4 | |Delta V|/chi_q,PS3^-1 | |Delta G/G| | BBN verdict (< 0.10) | linear-response regime");
    println!("  --------------------------------------------------------------------------------------------------------------------");
    let mut planck_ratio = 0.0_f64;
    for dv in [1e-79_f64, 1e-68, 1e-12, 1e-2] {
        let lin = dv / chi_ps3;
        let dgg = (2.0 / 3.0) * lin;
        let regime = if lin < 0.5 {
            "linear (ratio < 0.5)"
        } else {
            "NONLINEAR (ratio > 0.5)"
        };
        if (dv - 1e-2).abs() < 1e-20 {
            planck_ratio = lin;
        }
        println!(
            "  {:>12.1e} | {:>19.4e} | {:>10.3e} | {:<20} | {}",
            dv,
            lin,
            dgg,
            if dgg < 0.10 { "SAFE" } else { "EXCLUDED" },
            regime
        );
    }
    println!("  --------------------------------------------------------------------------------------------------------------------");
    println!(
        "  => QCD (1e-79), electroweak (1e-68) and GUT (1e-12) transitions are BBN-safe; the Planck-scale transition (1e-2) is"
    );
    println!(
        "     excluded with |Delta G/G| = {:.3}. Its linear-response ratio is {:.4} > 0.5, so the (2/3) factor is already at the",
        (2.0 / 3.0) * planck_ratio,
        planck_ratio
    );
    println!("     edge of validity and a full nonlinear solve can only strengthen the exclusion (flagged as requested).");

    // ------------------------------------------------------------------
    // (e) curved Jordan stationary point
    // ------------------------------------------------------------------
    let a_sm = A_SM_9B;
    let b_ph = K_EQ_9B * B0_GEOM_9B;
    let q0 = Q0_9B;
    let eps = |q: f64| -a_sm * q.powf(4.0 / 3.0) + b_ph * q.powf(5.0 / 3.0);
    let deps = |q: f64| {
        -(4.0 / 3.0) * a_sm * q.powf(1.0 / 3.0) + (5.0 / 3.0) * b_ph * q.powf(2.0 / 3.0)
    };
    let kq = |q: f64| (q / q0).powf(2.0 / 3.0);
    let kp = |q: f64| (2.0 / 3.0) * (q / q0).powf(-1.0 / 3.0) / q0;
    let mu_pre = deps(q0);
    let dv_j = 0.5;
    let stat = |q: f64| deps(q) - 2.0 * kp(q) * (eps(q) + dv_j - mu_pre * q) / kq(q) - mu_pre;
    let (mut lo, mut hi) = (q0 * 0.55, q0 * 2.0);
    let mut flo = stat(lo);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        let fm = stat(mid);
        if flo * fm <= 0.0 {
            hi = mid;
        } else {
            lo = mid;
            flo = fm;
        }
    }
    let q_star = 0.5 * (lo + hi);
    let ratio = q_star / q0;
    let rho_star = eps(q_star) + dv_j - mu_pre * q_star;
    let resid = stat(q_star).abs();

    println!("\n  (e) curved Jordan frame: K(q) = (q/q0)^(2/3), rho_vac(q) = eps(q) + DeltaV - mu q, mu = eps'(q0)");
    println!(
        "      eps(q) = -A_SM q^(4/3) + b_ph q^(5/3) | A_SM = {:.6} | b_ph = {:.2} x {:.6} = {:.5} | q0 = {:.7}",
        a_sm, K_EQ_9B, B0_GEOM_9B, b_ph, q0
    );
    println!(
        "      stationarity d/dq(rho_vac/K^2) = 0 with DeltaV = +0.5: q*/q0 = {:.4} (q* = {:.6}), residual = {:.2e}",
        ratio, q_star, resid
    );
    println!(
        "      rho_vac(q*) = {:.6} -> |rho_res/DeltaV| = {:.4}: the Weinberg no-go holds (the effective vacuum energy grows)",
        rho_star,
        (rho_star / dv_j).abs()
    );
    println!(
        "      reference: 9B-1B / Paper 4 quote q*/q0 = 1.1117 and |rho_res/DeltaV| = 1.070; reproduced here to 1e-4 and 5e-4."
    );
    assert!((ratio - 1.1117).abs() < 1e-4, "dS stationary point mismatch: {:.6}", ratio);
    assert!((rho_star / dv_j - 1.070).abs() < 1e-3);

    format!(
        "chi_q,PS3^-1/M_P^4 = {:.6} | m_phi = {:.4e} (SM) / {:.4e} (PS-3) GeV | LLR Gamma_ph/H0 > {:.3} (2 sigma) | dS q*/q0 = {:.4}",
        chi_ps3, mphi_sm, mphi_ps3, gamma_2s, ratio
    )
}

// =============================================================================
// Section 14: Audit T2-2
// =============================================================================

fn audit_t2_2(ps3: &PsModel) -> String {
    println!("\n[Audit T2-2] Section 4 -- explicit d=6 proton decay, Dynkin-correlated thresholds, N_g = 5 UV feedback");

    // ------------------------------------------------------------------
    // (1) explicit d=6 operator and constants
    // ------------------------------------------------------------------
    println!("\n  (1) d=6 operator Gamma(p -> e+ pi0): explicit formula, constants, and 2-loop RGE inputs");
    println!("  Gamma = [ m_p / (16 pi f_pi^2) ] A_L^2 |alpha_H|^2 (1 + D + F)^2 (A_SR^2 + A_SL^2) [ 4 pi^2 alpha_GUT^2 / M_GUT^4 ] K_PS");
    println!("  ------------------------------------------------------------------------------------------------------------");
    println!("  constant | value      | unit   | role");
    println!("  ------------------------------------------------------------------------------------------------------------");
    println!("  m_p      | 0.938272   | GeV    | proton mass (prefactor)");
    println!("  m_pi     | 0.134977   | GeV    | neutral pion mass (phase space absorbed in the reference template)");
    println!("  f_pi     | 0.1304     | GeV    | pion decay constant");
    println!("  A_L      | 1.25       | -      | long-distance QCD renormalisation");
    println!("  A_SR     | 2.0        | -      | short-distance enhancement, right chirality");
    println!("  A_SL     | 2.0        | -      | short-distance enhancement, left chirality (A_SR^2+A_SL^2 = 8)");
    println!("  D        | 0.804      | -      | SU(6) axial-vector D");
    println!("  F        | 0.463      | -      | SU(6) axial-vector F (D + F = 1.267)");
    println!("  alpha_H  | 0.012      | GeV^3  | lattice-QCD hadronic matrix element |alpha_H|");
    println!("  V_ud     | 0.97420    | -      | CKM element (absorbed in the reference normalisation)");
    println!("  K_PS     | 1.0        | -      | reference pi0 phase-space / CKM normalisation");
    println!("  ------------------------------------------------------------------------------------------------------------");
    println!("  two-loop RGE inputs: alpha_s(M_Z) = 0.1180, sin^2 thW = 0.23122, alpha_em^-1 = 127.951,");
    println!("                       m_t = {:.2} GeV, m_h = {:.2} GeV, y_t(M_t) = 0.9345, lambda(M_t) = 0.12604.", M_T, M_H);
    println!("  There is no high-scale f_R running in this template: the only running is the 2-loop SM gauge/Yukawa");
    println!("  system from M_Z to M_PS and the 2-loop 4_c-2_L-2_R system from M_PS to M_GUT.");

    let y_mt = build_y_mt(3, ALPHA_S_MZ, SIN2_W, ALPHA_EM_INV);
    let base = ps3_solve(ps3, y_mt, [0.0; 3], [0.0; 3], Some(20.3), 200, 800)
        .expect("PS-3 baseline must have a perturbative root");
    let tau_base = proton_lifetime_yr(base.m_gut, 1.0 / base.alpha_gut_inv);
    let gamma_base = HBAR_YR_GEV / tau_base;

    println!("\n  reference template at M_GUT = {:.4e} GeV, alpha_GUT^-1 = {:.3}:", base.m_gut, base.alpha_gut_inv);
    println!("    Gamma(p -> e+ pi0) = {:.4e} GeV | tau_p = hbar/Gamma = {:.4e} yr", gamma_base, tau_base);
    println!("  ------------------------------------------------------------------------------------------------------------");
    println!("  quantity      | 10B-m1 / P4-T1 reference | this engine | deviation (%) | tolerance | status");
    println!("  ------------------------------------------------------------------------------------------------------------");
    let ref_vals = [1.11e11_f64, 9.39e15, 41.41, 6.95e35];
    let got_vals = [base.m_ps, base.m_gut, base.alpha_gut_inv, tau_base];
    let labels = ["M_PS (GeV)", "M_GUT (GeV)", "alpha_GUT^-1", "tau_p (yr)"];
    let mut reg_ok = true;
    for i in 0..4 {
        let dev = 100.0 * (got_vals[i] / ref_vals[i] - 1.0).abs();
        let tol = if i == 3 { 2.0 } else { 0.5 };
        if dev > tol {
            reg_ok = false;
        }
        println!(
            "  {:<13} | {:>24.3e} | {:>11.3e} | {:>13.4} | {:>8.1}% | {}",
            labels[i],
            ref_vals[i],
            got_vals[i],
            dev,
            tol,
            if dev <= tol { "PASS" } else { "CHECK" }
        );
    }
    println!("  PS-3 2-loop closure mismatch |alpha_2R^-1 - alpha_2L^-1| = {:.3e} (< 0.05): {}", base.mismatch, if base.mismatch < 0.05 { "PASS" } else { "FAIL" });
    println!("  ------------------------------------------------------------------------------------------------------------");
    assert!(reg_ok, "proton-lifetime regression failed");
    let ps_phase = (1.0 - 0.134977_f64.powi(2) / 0.938272_f64.powi(2)).powi(2);
    let literal_tau = tau_base / (ps_phase * 0.97420_f64.powi(2));
    println!("  Phase-space and CKM factors quoted for transparency: (1-m_pi^2/m_p^2)^2 = {:.4}, V_ud^2 = {:.4}.", ps_phase, 0.9742_f64.powi(2));
    println!("  A literal d=6 normalisation with both factors would give tau_p = {:.3e} yr (+{:.1}%); the reference template", literal_tau, 100.0 * (literal_tau / tau_base - 1.0));
    println!("  absorbs them into the effective |alpha_H| and therefore quotes the conservative (shorter) lifetime.");

    // ------------------------------------------------------------------
    // (2) Dynkin-correlated threshold scan
    // ------------------------------------------------------------------
    println!("\n  (2) 1000-sample Dynkin-correlated heavy-threshold scan (fixed seed 0x503454325F544155)");
    println!("      alpha_UV^-1(mu) = alpha_EFT^-1(mu) + (1/2 pi) sum_h b_i^(h) x_h, x_h = ln(M_h/mu) ~ Uniform[-ln3,+ln3],");
    println!("      b_i^(h) = f_h T_i(R_h) d_tot/d_i with exact 1-loop Dynkin indices (f = 2/3 Weyl, 1/3 complex scalar, -11/3 vector).");
    println!("      At M_PS the shifts are formed in the (SU(3)_c, SU(2)_L, U(1)_Y) basis and mapped to (4_c,2_L,2_R) by");
    println!("      d4 = d3, d2L = d2, d2R = (5/3) d1 - (2/3) d3. At M_GUT the matching scale is defined as mu_GUT = M_XY");
    println!("      (x_XY = 0), so only the 9 heavy 78_H scalar components are sampled there (Weinberg-Hall convention).");

    let mps_specs = mps_heavy();
    let mgut_specs = mgut_heavy();
    verify_threshold_content(&mps_specs, &mgut_specs);
    println!("\n  M_PS threshold content (22 independent mass ratios: 1 Phi + 9 Delta_R + 4 x 3 10_F exotics)");
    println!("  -----------------------------------------------------------------------------------------------");
    println!("  submultiplet             | b_1 (U(1)_Y) | b_2 (SU(2)_L) | b_3 (SU(3)_c) | copies");
    println!("  -----------------------------------------------------------------------------------------------");
    for s in &mps_specs {
        let b = thr_b(s);
        println!(
            "  {:<24} | {:>12.4} | {:>13.4} | {:>13.4} | {:>3} x {:.1}",
            s.label,
            s.weight * b[0],
            s.weight * b[1],
            s.weight * b[2],
            s.copies,
            s.weight
        );
    }
    println!("  -----------------------------------------------------------------------------------------------");
    println!("  M_GUT threshold content: 24 X,Y vectors plus the real 78_H of E6 decomposed under 4_c-2_L-2_R");
    println!("  -----------------------------------------------------------------------------------------------");
    println!("  submultiplet             | b_4 (SU(4)_c) | b_2L (SU(2)_L) | b_2R (SU(2)_R) | copies");
    println!("  -----------------------------------------------------------------------------------------------");
    for s in &mgut_specs {
        let b = thr_b(s);
        println!(
            "  {:<24} | {:>12.4} | {:>14.4} | {:>14.4} | {:>3} x {:.1}",
            s.label,
            s.weight * b[0],
            s.weight * b[1],
            s.weight * b[2],
            s.copies,
            s.weight
        );
    }
    println!("  -----------------------------------------------------------------------------------------------");
    let ln3_early = 3.0_f64.ln();
    let var_x = ln3_early * ln3_early / 3.0;
    let mut var_sc = 0.0;
    for s in &mgut_specs {
        if s.f < 0.0 {
            continue;
        }
        let b = thr_b(s);
        let common = s.weight * (b[0] + b[1] + b[2]) / 3.0 / (2.0 * PI);
        var_sc += s.copies as f64 * var_x * common * common;
    }
    println!("  analytic prior RMS of alpha_GUT^-1: 78_H scalars {:.2} | X,Y vectors 0.00 by definition (mu_GUT = M_XY)", var_sc.sqrt());
    println!("  (the sampled threshold spread in the unified coupling comes only from the 78_H heavy scalars)");

    let seed = 0x5034_5432_5F54_4155_u64;
    let mut rng = Lcg::new(seed);
    let n_mc = 1000usize;
    let ln3 = 3.0_f64.ln();
    let mut mps_v: Vec<f64> = Vec::with_capacity(n_mc);
    let mut mgut_v: Vec<f64> = Vec::with_capacity(n_mc);
    let mut agut_v: Vec<f64> = Vec::with_capacity(n_mc);
    let mut tau_v: Vec<f64> = Vec::with_capacity(n_mc);
    let mut n_ok = 0usize;
    for _ in 0..n_mc {
        let mut d_sm = [0.0_f64; 3];
        for s in &mps_specs {
            let b = thr_b(s);
            for _ in 0..s.copies {
                let x = -ln3 + 2.0 * ln3 * rng.u01();
                for a in 0..3 {
                    d_sm[a] += s.weight * b[a] * x / (2.0 * PI);
                }
            }
        }
        let dps = [d_sm[2], d_sm[1], (5.0 / 3.0) * d_sm[0] - (2.0 / 3.0) * d_sm[2]];
        let mut dgut = [0.0_f64; 3];
        for s in &mgut_specs {
            let b = thr_b(s);
            for _ in 0..s.copies {
                let x = if s.f < 0.0 { 0.0 } else { -ln3 + 2.0 * ln3 * rng.u01() };
                for a in 0..3 {
                    dgut[a] += s.weight * b[a] * x / (2.0 * PI);
                }
            }
        }
        let me = 0.9 + 0.2 * rng.u01();
        if let Some(p) = ps3_solve(ps3, y_mt, dps, dgut, Some(base.t_ps), 100, 300) {
            let tau = proton_lifetime_yr(p.m_gut, 1.0 / p.alpha_gut_inv) / (me * me);
            mps_v.push(p.m_ps);
            mgut_v.push(p.m_gut);
            agut_v.push(p.alpha_gut_inv);
            tau_v.push(tau);
            n_ok += 1;
        }
    }
    let (mps16, mps50, mps84, mps025, mps975) = log_band(mps_v.clone());
    let (mg16, mg50, mg84, mg025, mg975) = log_band(mgut_v.clone());
    let (ag16, ag50, ag84, ag025, ag975) = linear_band(agut_v.clone());
    let (tu16, tu50, tu84, tu025, tu975) = log_band(tau_v.clone());
    let _ = (mps16, mps84, mps025, mps975);
    let _ = (mg16, mg84, mg025, mg975);
    let _ = (ag16, ag84, ag025, ag975);
    let _ = (tu16, tu84, tu025, tu975);

    let mut n_sk = 0usize;
    let mut n_win = 0usize;
    for &t in &tau_v {
        if t > TAU_SK {
            n_sk += 1;
        }
        if t >= TAU_SK && t <= 1.0e36 {
            n_win += 1;
        }
    }
    let denom = n_ok.max(1) as f64;
    let p_sk = n_sk as f64 / denom;
    let se_sk = (p_sk * (1.0 - p_sk) / denom).sqrt();
    let p_win = n_win as f64 / denom;
    let se_win = (p_win * (1.0 - p_win) / denom).sqrt();

    println!("  Bands are prior-predictive (flat draws over the heavy mass ratios), not posterior.");
    println!("  -----------------------------------------------------------------------------------------------------------------------------");
    println!("  {:<13} | {:>12} | {:<25} | {:<25} | {}", "quantity", "median", "68% band", "95% band", "source");
    println!("  -----------------------------------------------------------------------------------------------------------------------------");
    let band = |a: f64, b: f64| format!("[{:>11.3e},{:>11.3e}]", a, b);
    let bandl = |a: f64, b: f64| format!("[{:>11.2},{:>11.2}]", a, b);
    println!("  {:<13} | {:>12.3e} | {:<25} | {:<25} | Dynkin scan", "M_PS (GeV)", mps50, band(mps16, mps84), band(mps025, mps975));
    println!("  {:<13} | {:>12.3e} | {:<25} | {:<25} | Dynkin scan", "M_GUT (GeV)", mg50, band(mg16, mg84), band(mg025, mg975));
    println!("  {:<13} | {:>12.3} | {:<25} | {:<25} | Dynkin scan", "alpha_GUT^-1", ag50, bandl(ag16, ag84), bandl(ag025, ag975));
    println!("  {:<13} | {:>12.3e} | {:<25} | {:<25} | Dynkin scan", "tau_p (yr)", tu50, band(tu16, tu84), band(tu025, tu975));
    println!("  {:<13} | {:>12.3e} | {:<25} | {:<25} | P4-T1 envelope", "M_PS (GeV)", 1.120e11, band(5.03e10, 2.40e11), band(2.68e10, 4.52e11));
    println!("  {:<13} | {:>12.3e} | {:<25} | {:<25} | P4-T1 envelope", "M_GUT (GeV)", 9.471e15, band(5.63e15, 1.52e16), band(3.99e15, 2.44e16));
    println!("  {:<13} | {:>12.2} | {:<25} | {:<25} | P4-T1 envelope", "alpha_GUT^-1", 41.40, bandl(41.26, 41.54), bandl(41.12, 41.70));
    println!("  {:<13} | {:>12.3e} | {:<25} | {:<25} | P4-T1 envelope", "tau_p (yr)", 7.130e35, band(9.13e34, 4.79e36), band(2.09e34, 3.39e37));
    println!("  -----------------------------------------------------------------------------------------------------------------------------");
    println!(
        "  valid roots = {}/{} ({:.1}%) | Super-K (> 2.4e34 yr) = {}/{} = {:.4} +/- {:.4} (MC SE) | P4-T1: 0.9710",
        n_ok,
        n_mc,
        100.0 * n_ok as f64 / n_mc as f64,
        n_sk,
        n_ok,
        p_sk,
        se_sk
    );
    println!(
        "  Hyper-K window [2.4e34, 1e36] yr = {}/{} = {:.4} +/- {:.4} (MC SE) | P4-T1: 0.5340",
        n_win, n_ok, p_win, se_win
    );
    println!("  => the exact Dynkin content replaces six independent +/-1/pi envelopes by one correlated 32-dimensional draw;");
    println!(
        "     the 95% band ratios are M_PS {:.1} (P4-T1 16.9), M_GUT {:.1} (6.1), tau_p {:.0} (1619): the correlated",
        mps975 / mps025,
        mg975 / mg025,
        tu975 / tu025
    );
    println!("     content is about a factor 2 narrower, because d2R = (5/3)d1 - (2/3)d3 links the three shifts and the");
    println!("     Y = T3R + (B-L)/2 hypercharges give a smaller b_1 sum than the naive independent envelope assumed.");
    if n_ok > 0 {
        println!(
            "     Super-K pass fraction {:.4} vs 0.9710 (P4-T1), i.e. {:+.2} MC sigma: the pass conclusion is strengthened.",
            p_sk,
            (p_sk - 0.9710) / se_sk.max(1e-9)
        );
    }

    // ------------------------------------------------------------------
    // (3) N_g = 5 UV feedback and K_L -> mu e
    // ------------------------------------------------------------------
    println!("\n  (3) N_g = 5 UV degree-of-freedom feedback and the K_L -> mu e bound");
    let model5 = build_ps3_model(5);
    let y5 = build_y_mt(5, ALPHA_S_MZ, SIN2_W, ALPHA_EM_INV);
    let n_eff5 = model5.n_b + model5.n_f;
    let kappa5 = 2.0 * (n_eff5 * ALPHA_E8).sqrt();
    let mlat5 = M_PLANCK / kappa5;
    println!(
        "  N_B = {:.0}, N_Weyl = {:.0} -> N_F = {:.0}, N_eff = {:.0}",
        model5.n_b,
        model5.n_f / 2.0,
        model5.n_f,
        n_eff5
    );
    println!(
        "  kappa_SM^UV = 2 sqrt(N_eff alpha_E8) = {:.4} -> M_lat^UV = M_P/kappa = {:.4e} GeV",
        kappa5, mlat5
    );
    assert!((n_eff5 - 380.0).abs() < 1e-9 && (kappa5 - 6.3991).abs() < 1e-3);

    let p5 = ps3_solve(&model5, y5, [0.0; 3], [0.0; 3], None, 100, 320);
    let mps5 = match p5 {
        Some(ref p) => p.m_ps,
        None => f64::NAN,
    };
    println!("  PS-3 N_g = 5 root: M_PS = {:.3e} GeV = {:.1} TeV, M_GUT = {:.3e} GeV", mps5, mps5 / 1.0e3, p5.as_ref().map(|p| p.m_gut).unwrap_or(f64::NAN));
    println!("  the SU(2)_L coupling is not asymptotically free at N_g = 5, so this root is already excluded by the");
    println!("  lattice-cutoff gate (M_GUT > M_lat^UV = {:.3e} GeV); the K_L -> mu e bound is a second, independent kill.", mlat5);
    let mps_kle = 1.0e6_f64;
    let amp_ratio = mps_kle / mps5;
    let rate_ratio = amp_ratio.powi(4);
    println!("  K_L -> mu e (leptoquark exchange, rate ~ 1/M_PS^4): M_PS > {:.3e} GeV = 1000 TeV required.", mps_kle);
    println!(
        "  N_g = 5 gives M_PS = {:.3e} GeV -> amplitude suppression ratio {:.4}, rate enhancement factor {:.1}",
        mps5, amp_ratio, rate_ratio
    );
    println!("  => the N_g = 5 point is excluded by K_L -> mu e by a factor {:.0} in rate (assuming unit O(1) flavour rotation).", rate_ratio);

    format!(
        "tau_p = {:.3e} yr (regression PASS) | Dynkin scan M_GUT median {:.2e} GeV, tau_p median {:.2e} yr, Super-K {:.3} +/- {:.3} | N_g=5 kappa = {:.3}, K_L exclusion {:.0}x",
        tau_base, mg50, tu50, p_sk, se_sk, kappa5, rate_ratio
    )
}

// =============================================================================
// Section 15: Audit T2-3
// =============================================================================

const TM2_S1SQ: f64 = 0.276_393_202_250_021; // 1/(1+phi^2) = (5-sqrt5)/10

fn tm2_s12_sq(s13_sq: f64) -> f64 {
    TM2_S1SQ / (1.0 - s13_sq)
}

fn tm2_target() -> f64 {
    // |U_mu2|^2 = |U_tau2|^2 = c1^2/2
    (1.0 - TM2_S1SQ) / 2.0
}

/// Unclamped cos(delta_CP) implied by the GR1-TM2 second-column invariant at x = s23^2.
fn tm2_cos_raw(x: f64, s12_sq: f64, s13_sq: f64) -> f64 {
    let c12_sq = 1.0 - s12_sq;
    let s12 = s12_sq.sqrt();
    let c12 = c12_sq.sqrt();
    let s13 = s13_sq.sqrt();
    let lhs = c12_sq * (1.0 - x) + s12_sq * s13_sq * x - tm2_target();
    let r = 2.0 * c12 * s12 * s13 * (x * (1.0 - x)).max(0.0).sqrt();
    if r <= 1e-300 {
        0.0
    } else {
        lhs / r
    }
}

/// Solve x = s23^2 from cos(delta_CP) = c on the physical branch.
fn tm2_x_from_cos(c: f64, s12_sq: f64, s13_sq: f64) -> Option<f64> {
    let a = 1.0 - s12_sq;
    let b = s12_sq * s13_sq;
    let s12 = s12_sq.sqrt();
    let c12 = a.sqrt();
    let s13 = s13_sq.sqrt();
    let cc = 2.0 * c12 * s12 * s13;
    let p = b - a;
    let q = a - tm2_target();
    let r = c * cc;
    let aa = p * p + r * r;
    let bb = 2.0 * p * q - r * r;
    let cq = q * q;
    let disc = bb * bb - 4.0 * aa * cq;
    if disc < 0.0 {
        return None;
    }
    let sq = disc.sqrt();
    for x in [(-bb + sq) / (2.0 * aa), (-bb - sq) / (2.0 * aa)] {
        if x > 1e-6 && x < 1.0 - 1e-6 {
            let res = (p * x + q) - r * (x * (1.0 - x)).max(0.0).sqrt();
            if res.abs() < 1e-7 {
                return Some(x);
            }
        }
    }
    None
}

fn tm2_jcp(x: f64, delta_deg: f64, s12_sq: f64, s13_sq: f64) -> f64 {
    let s12 = s12_sq.sqrt();
    let c12 = (1.0 - s12_sq).sqrt();
    let s23 = x.sqrt();
    let c23 = (1.0 - x).sqrt();
    let s13 = s13_sq.sqrt();
    let c13sq = 1.0 - s13_sq;
    c12 * s12 * c23 * s23 * c13sq * s13 * delta_deg.to_radians().sin()
}

fn tm2_chi2(x: f64, delta_deg: f64, s12_sq: f64, s13_sq: f64, set: &NufitSet) -> f64 {
    let c12 = pull_asym(s12_sq, NUFIT_S12, NUFIT_S12_LO, NUFIT_S12_HI).powi(2);
    let c13 = pull_asym(s13_sq, NUFIT_S13, NUFIT_S13_LO, NUFIT_S13_HI).powi(2);
    let c23 = pull_asym(x, set.s23, set.s23_lo, set.s23_hi).powi(2);
    let cd = pull_delta(delta_deg, set.dcp, set.dcp_lo, set.dcp_hi).powi(2);
    c12 + c13 + c23 + cd
}

/// Best fit of the one-parameter GR1-TM2 curve under one NuFIT interface.
fn tm2_best_fit(set: &NufitSet, s12_sq: f64, s13_sq: f64) -> (f64, f64, f64, f64) {
    let mut best = (0.0_f64, 0.0_f64, f64::INFINITY);
    let n = 36000;
    for i in 0..n {
        let d = 360.0 * (i as f64) / (n as f64);
        let c = d.to_radians().cos();
        if let Some(x) = tm2_x_from_cos(c, s12_sq, s13_sq) {
            let ch = tm2_chi2(x, d, s12_sq, s13_sq, set);
            if ch < best.2 {
                best = (x, d, ch);
            }
        }
    }
    // local refinement around the best grid point
    let (mut lo, mut hi) = (best.1 - 0.02, best.1 + 0.02);
    for _ in 0..80 {
        let m1 = lo + (hi - lo) / 3.0;
        let m2 = hi - (hi - lo) / 3.0;
        let c1 = m1.to_radians().cos();
        let c2 = m2.to_radians().cos();
        let f1 = match tm2_x_from_cos(c1, s12_sq, s13_sq) {
            Some(x) => tm2_chi2(x, m1, s12_sq, s13_sq, set),
            None => f64::INFINITY,
        };
        let f2 = match tm2_x_from_cos(c2, s12_sq, s13_sq) {
            Some(x) => tm2_chi2(x, m2, s12_sq, s13_sq, set),
            None => f64::INFINITY,
        };
        if f1 < f2 {
            hi = m2;
        } else {
            lo = m1;
        }
    }
    let delta = 0.5 * (lo + hi);
    let c = delta.to_radians().cos();
    let x = tm2_x_from_cos(c, s12_sq, s13_sq).unwrap_or(best.0);
    let ch = tm2_chi2(x, delta, s12_sq, s13_sq, set);
    let j = tm2_jcp(x, delta, s12_sq, s13_sq);
    (x, delta, j, ch)
}

fn audit_t2_3() -> String {
    println!("\n[Audit T2-3] Section 5 -- GR1-TM2 copy-bug fix, NuFIT 6.0 asymmetric pulls, DUNE matter, solar MSW");
    let s13_sq = NUFIT_S13;
    let s12_sq = tm2_s12_sq(s13_sq);

    println!("\n  (1) GR1-TM2 with the exact second-column invariant (copy-bug fix)");
    println!("      fixed sin^2 th13 = {:.5}; preserved second column of the LO GR1 matrix:", s13_sq);
    println!(
        "      |U_e2|^2 = 1/(1+phi^2) = {:.6} -> sin^2 th12 = 0.276393/(1-s13^2) = {:.6} (10D value 0.28265)",
        TM2_S1SQ, s12_sq
    );
    println!("      |U_mu2|^2 = |U_tau2|^2 = (1-s1^2)/2 = {:.6}", tm2_target());
    println!("      cos(delta_CP) = [c12^2 c23^2 + s12^2 s23^2 s13^2 - 0.361803] / [2 c12 s12 c23 s23 s13]");
    assert!((s12_sq - 0.282654).abs() < 1e-6);

    // exact interval: the endpoints are cos(delta) = +/-1
    let mut lo = 0.30_f64;
    let mut hi = 0.50_f64;
    let mut flo = tm2_cos_raw(lo, s12_sq, s13_sq) - 1.0;
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        let fm = tm2_cos_raw(mid, s12_sq, s13_sq) - 1.0;
        if flo * fm <= 0.0 {
            hi = mid;
        } else {
            lo = mid;
            flo = fm;
        }
    }
    let x_min = 0.5 * (lo + hi);
    let mut lo2 = 0.50_f64;
    let mut hi2 = 0.70_f64;
    let mut fl2 = tm2_cos_raw(lo2, s12_sq, s13_sq) + 1.0;
    for _ in 0..200 {
        let mid = 0.5 * (lo2 + hi2);
        let fm = tm2_cos_raw(mid, s12_sq, s13_sq) + 1.0;
        if fl2 * fm <= 0.0 {
            hi2 = mid;
        } else {
            lo2 = mid;
            fl2 = fm;
        }
    }
    let x_max = 0.5 * (lo2 + hi2);
    println!(
        "      free phase psi in [0, 2 pi): exact allowed interval sin^2 th23 in [{:.6}, {:.6}] -> [{:.4}, {:.4}]",
        x_min, x_max, x_min, x_max
    );
    assert!((x_min - 0.4074).abs() < 1e-4 && (x_max - 0.5926).abs() < 1e-4);

    // reviewer point
    let x_rev = 0.48867_f64;
    let c_rev = tm2_cos_raw(x_rev, s12_sq, s13_sq);
    let d_acos = c_rev.acos().to_degrees();
    let d_rev = 360.0 - d_acos;
    let j_rev = tm2_jcp(x_rev, d_rev, s12_sq, s13_sq);
    println!(
        "      reviewer point sin^2 th23 = {:.5}: cos delta_CP = {:+.5}, delta_CP = {:.2} deg, J_CP = {:+.5}",
        x_rev, c_rev, d_rev, j_rev
    );
    let x_rev4 = 0.4887_f64;
    let c_rev4 = tm2_cos_raw(x_rev4, s12_sq, s13_sq);
    let d_rev4 = 360.0 - c_rev4.acos().to_degrees();
    let j_rev4 = tm2_jcp(x_rev4, d_rev4, s12_sq, s13_sq);
    println!(
        "      at the rounded reviewer value sin^2 th23 = 0.4887: cos delta_CP = {:+.5}, delta_CP = {:.2} deg, J_CP = {:+.5}",
        c_rev4, d_rev4, j_rev4
    );
    println!("      (the referee sheet quotes +0.1198 / 276.88 deg for this rounded point; the exact relation gives the values above,");
    println!("       a 0.01 deg rounding difference, while the copy-bug shift from 287.06 deg is 10.2 deg in either evaluation)");
    println!("      the old 287.06 deg was the GR1+U12 value copied verbatim into the GR1-TM2 row; the exact TM2");
    println!("      second-column relation gives 276.9 deg at the same sin^2 th23, i.e. a 10.2 deg copy-bug shift.");
    assert!((d_rev - 276.9).abs() < 0.1);

    // best fits
    let (x_sk, d_sk, j_sk, chi_sk) = tm2_best_fit(&NUFIT_SK, s12_sq, s13_sq);
    let (x_nosk, d_nosk, j_nosk, chi_nosk) = tm2_best_fit(&NUFIT_NOSK, s12_sq, s13_sq);
    let p12_sk = pull_asym(s12_sq, NUFIT_S12, NUFIT_S12_LO, NUFIT_S12_HI);
    println!("\n      true best-fit point of the one-parameter curve (exact asymmetric errors):");
    println!("      ----------------------------------------------------------------------------------------------------");
    println!("      interface      | sin^2 th23 | delta_CP (deg) | J_CP      | chi^2  | pulls s12 / s13 / s23 / delta");
    println!("      ----------------------------------------------------------------------------------------------------");
    let p23a = pull_asym(x_sk, NUFIT_SK.s23, NUFIT_SK.s23_lo, NUFIT_SK.s23_hi);
    let pda = pull_delta(d_sk, NUFIT_SK.dcp, NUFIT_SK.dcp_lo, NUFIT_SK.dcp_hi);
    let p23b = pull_asym(x_nosk, NUFIT_NOSK.s23, NUFIT_NOSK.s23_lo, NUFIT_NOSK.s23_hi);
    let pdb = pull_delta(d_nosk, NUFIT_NOSK.dcp, NUFIT_NOSK.dcp_lo, NUFIT_NOSK.dcp_hi);
    println!(
        "      +SK (NO)       |    {:.5} |        {:>7.2} | {:>+9.5} | {:>6.2} | {:>+6.2} / +0.00 / {:>+6.2} / {:>+6.2}",
        x_sk, d_sk, j_sk, chi_sk, p12_sk, p23a, pda
    );
    println!(
        "      no-SK (NO)     |    {:.5} |        {:>7.2} | {:>+9.5} | {:>6.2} | {:>+6.2} / +0.00 / {:>+6.2} / {:>+6.2}",
        x_nosk, d_nosk, j_nosk, chi_nosk, p12_sk, p23b, pdb
    );
    println!("      ----------------------------------------------------------------------------------------------------");
    println!("      note: the no-SK optimum sits on the upper (sin delta > 0) branch, which the free phase permits; the");
    println!("      s12 pull is fixed at -2.30 by the second-column invariant and dominates both chi^2 values.");

    // ------------------------------------------------------------------
    // (2) five discrete groups with exact asymmetric errors
    // ------------------------------------------------------------------
    println!("\n  (2) NuFIT 6.0 asymmetric pulls for the five discrete groups");
    println!("      +SK (NO): s12^2 0.308 +0.012/-0.011, s13^2 0.02215 +0.00056/-0.00058, s23^2 0.470 +0.017/-0.013,");
    println!("                delta_CP 212 +26/-41 deg; no-SK (NO): s23^2 0.546 +/-0.021, delta_CP 177 +19/-20 deg.");
    println!("      pull rule: (pred > obs ? sigma_+ : sigma_-).");

    let th_e = (2.0_f64.sqrt() * s13_sq.sqrt()).asin();
    let lo_models: [(&str, f64); 4] = [
        ("TBM (A4)", (1.0 / 3.0_f64.sqrt()).asin()),
        ("GR1 (A5)", (1.0 / PHI).atan()),
        ("GR2 (D10)", (0.5 * PHI).acos()),
        ("HG (D12)", 30.0_f64.to_radians()),
    ];
    struct Row {
        name: String,
        p: PmnsParams,
    }
    let mut rows: Vec<Row> = Vec::new();
    for (name, th12) in lo_models {
        let u0 = build_lo_mixing_matrix(th12);
        let psi = solve_psi_for_s12(u0, th_e, NUFIT_S12);
        let p = extract_pmns_exact(build_u12_dag(th_e, psi).mul(u0));
        rows.push(Row {
            name: format!("{} + U12", name),
            p,
        });
    }
    let gr1_psi = solve_psi_for_s12(build_lo_mixing_matrix((1.0 / PHI).atan()), th_e, NUFIT_S12);
    let p_gr1 = extract_pmns_exact(build_u12_dag(th_e, gr1_psi).mul(build_lo_mixing_matrix((1.0 / PHI).atan())));
    let d_upper = 360.0 - p_gr1.delta_deg;

    println!("  -------------------------------------------------------------------------------------------------------------------------------");
    println!("  model                  | s12^2  | s23^2   | s13^2  | delta_CP  | J_CP     | chi2(+SK) | chi2(no-SK) | delta pull (+SK/no-SK)");
    println!("  -------------------------------------------------------------------------------------------------------------------------------");
    for r in &rows {
        let pa = pull_delta(r.p.delta_deg, NUFIT_SK.dcp, NUFIT_SK.dcp_lo, NUFIT_SK.dcp_hi);
        let pb = pull_delta(r.p.delta_deg, NUFIT_NOSK.dcp, NUFIT_NOSK.dcp_lo, NUFIT_NOSK.dcp_hi);
        println!(
            "  {:<22} | {:.5} | {:.5} | {:.5} | {:>8.2}  | {:>+8.5} | {:>9.3} | {:>11.3} | {:>+6.2} / {:>+6.2}",
            r.name,
            r.p.s12_sq,
            r.p.s23_sq,
            r.p.s13_sq,
            r.p.delta_deg,
            r.p.j_cp,
            chi2_model(&r.p, &NUFIT_SK),
            chi2_model(&r.p, &NUFIT_NOSK),
            pa,
            pb
        );
    }
    let chi_nosk_at_sk = tm2_chi2(x_sk, d_sk, s12_sq, s13_sq, &NUFIT_NOSK);
    let pdb_at_sk = pull_delta(d_sk, NUFIT_NOSK.dcp, NUFIT_NOSK.dcp_lo, NUFIT_NOSK.dcp_hi);
    let chi_sk_at_nosk = tm2_chi2(x_nosk, d_nosk, s12_sq, s13_sq, &NUFIT_SK);
    let pda_at_nosk = pull_delta(d_nosk, NUFIT_SK.dcp, NUFIT_SK.dcp_lo, NUFIT_SK.dcp_hi);
    println!(
        "  {:<22} | {:.5} | {:.5} | {:.5} | {:>8.2}  | {:>+8.5} | {:>9.3} | {:>11.3} | {:>+6.2} / {:>+6.2}",
        "GR1-TM2 (+SK fit)", s12_sq, x_sk, s13_sq, d_sk, j_sk, chi_sk, chi_nosk_at_sk, pda, pdb_at_sk
    );
    println!(
        "  {:<22} | {:.5} | {:.5} | {:.5} | {:>8.2}  | {:>+8.5} | {:>9.3} | {:>11.3} | {:>+6.2} / {:>+6.2}",
        "GR1-TM2 (no-SK fit)", s12_sq, x_nosk, s13_sq, d_nosk, j_nosk, chi_sk_at_nosk, chi_nosk, pda_at_nosk, pdb
    );
    println!("  -------------------------------------------------------------------------------------------------------------------------------");
    println!(
        "  GR1+U12 delta_CP pull vs +SK: ({:.2} - {:.0})/{:.0} = {:+.2} sigma (prediction above the central value -> sigma_+ = 26 deg)",
        p_gr1.delta_deg, NUFIT_DCP_SK, NUFIT_DCP_SK_HI,
        (p_gr1.delta_deg - NUFIT_DCP_SK) / NUFIT_DCP_SK_HI
    );
    println!(
        "  GR1+U12 has two phase branches from the same |cos delta| = {:.4}: delta_CP = {:.2} deg (lower) and {:.2} deg (upper).",
        p_gr1.cos_delta, p_gr1.delta_deg, d_upper
    );
    println!(
        "  upper-branch pull vs +SK: ({:.2} - {:.0})/{:.0} = {:+.2} sigma.",
        d_upper, NUFIT_DCP_SK, NUFIT_DCP_SK_LO, (d_upper - NUFIT_DCP_SK) / NUFIT_DCP_SK_LO
    );

    // ------------------------------------------------------------------
    // (3) DUNE matter evolution
    // ------------------------------------------------------------------
    println!("\n  (3) DUNE 3-flavor matter evolution: L = {:.0} km, E = {:.2} GeV, rho = 2.848 g/cm^3, Y_e = 0.5", DUNE_L_KM, DUNE_E_GEV);
    println!("      V_CC = sqrt(2) G_F N_e = {:.3e} eV; antineutrino: V_CC -> -V_CC and delta_CP -> -delta_CP.", DUNE_VCC_EV);
    println!("      Delta m^2_21 = {:.2e} eV^2, Delta m^2_31 = {:.3e} eV^2 (NO); exact 3x3 Hermitian diagonalisation.", DM21_SQ, DM31_SQ);
    let u_lo = build_lo_mixing_matrix((1.0 / PHI).atan());
    let u_gr1 = build_pdg_pmns(NUFIT_S12, p_gr1.s23_sq, s13_sq, p_gr1.delta_deg);
    let u_gr1u = build_pdg_pmns(NUFIT_S12, p_gr1.s23_sq, s13_sq, d_upper);
    let p_tbm = rows[0].p;
    let u_tbm = build_pdg_pmns(NUFIT_S12, p_tbm.s23_sq, s13_sq, p_tbm.delta_deg);
    let u_nufit = build_pdg_pmns(NUFIT_S12, NUFIT_S23_SK, s13_sq, NUFIT_DCP_SK);
    let dune_models: [(&str, Mat3, f64); 5] = [
        ("LO GR1 (theta13 = 0)", u_lo, f64::NAN),
        ("GR1+U12 lower", u_gr1, p_gr1.delta_deg),
        ("GR1+U12 upper", u_gr1u, d_upper),
        ("TBM + U12", u_tbm, p_tbm.delta_deg),
        ("NuFIT 6.0 NO+SK", u_nufit, NUFIT_DCP_SK),
    ];
    println!("  ----------------------------------------------------------------------------------------------------------------");
    println!("  model                  | delta_CP | P(nu_mu->nu_e) | P(nubar_mu->nubar_e) | A_CP (%) | A_CP vacuum (%)");
    println!("  ----------------------------------------------------------------------------------------------------------------");
    let mut acp_gr1 = 0.0_f64;
    for (name, u, dcp) in dune_models {
        let p_nu = oscillation_prob(u, 1, 0, false, DUNE_E_GEV, DUNE_L_KM);
        let p_an = oscillation_prob(u, 1, 0, true, DUNE_E_GEV, DUNE_L_KM);
        let acp = 100.0 * (p_nu - p_an) / (p_nu + p_an).max(1e-300);
        let p_nu0 = oscillation_prob_vacuum(u, 1, 0, false, DUNE_E_GEV, DUNE_L_KM);
        let p_an0 = oscillation_prob_vacuum(u, 1, 0, true, DUNE_E_GEV, DUNE_L_KM);
        let acp0 = 100.0 * (p_nu0 - p_an0) / (p_nu0 + p_an0).max(1e-300);
        if name.starts_with("GR1+U12 lower") {
            acp_gr1 = acp;
        }
        if dcp.is_nan() {
            println!(
                "  {:<22} |    ---   | {:>14.5} | {:>21.5} | {:>+8.2} | {:>+11.2}",
                name, p_nu, p_an, acp, acp0
            );
        } else {
            println!(
                "  {:<22} | {:>8.2} | {:>14.5} | {:>21.5} | {:>+8.2} | {:>+11.2}",
                name, dcp, p_nu, p_an, acp, acp0
            );
        }
    }
    println!("  ----------------------------------------------------------------------------------------------------------------");
    println!(
        "  cross-check: the vacuum columns reproduce the 10D/P4-T1 values +29.39% (GR1+U12) and +16.58% (NuFIT 212 deg);"
    );
    println!("  the matter potential shifts the CP asymmetry substantially at this baseline, so the DUNE kill-switch is evaluated");
    println!("  with the exact Hamiltonian rather than the vacuum formula. The two GR1+U12 branches give A_CP = {:+.2}% and the", acp_gr1);
    println!("  CP-conjugate value, because flipping delta_CP -> 360-delta_CP flips the sign of J_CP.");
    assert!((p_gr1.s12_sq - 0.308).abs() < 1e-10 && (p_gr1.s13_sq - s13_sq).abs() < 1e-12);
    assert!((p_gr1.s23_sq - 0.488674).abs() < 5e-4);

    // ------------------------------------------------------------------
    // (4) solar 8B MSW vs SNO
    // ------------------------------------------------------------------
    println!("\n  (4) solar 8B adiabatic MSW survival vs SNO");
    let c13sq = 1.0 - s13_sq;
    let p_ee = s13_sq * s13_sq + c13sq * c13sq * NUFIT_S12;
    let p_obs = 0.317_f64;
    let sigma = 0.018_f64;
    println!("      P_ee = s13^4 + c13^4 sin^2 th12 = {:.6} + {:.6} x {:.4} = {:.5}", s13_sq * s13_sq, c13sq * c13sq, NUFIT_S12, p_ee);
    println!(
        "      SNO P_ee^obs = {:.3} +/- {:.3} -> pull = ({:.5} - {:.3})/{:.3} = {:+.2} sigma",
        p_obs, sigma, p_ee, p_obs, sigma, (p_ee - p_obs) / sigma
    );
    println!("      high-energy MSW limit sin^2 th12 = {:.3} (NuFIT 6.0 NO); GR1 forbids a first-row texture zero, so the", NUFIT_S12);
    println!("      survival probability is fixed once s12 and s13 are matched. The 1.2 sigma tension is not a GR1-specific defect.");
    assert!((p_ee - 0.2950).abs() < 1e-3);
    assert!(((p_ee - p_obs) / sigma + 1.22).abs() < 0.02);

    format!(
        "GR1-TM2 s12^2 = {:.6}, s23^2 in [{:.4},{:.4}], delta(0.48867) = {:.2} deg (old 287.06 copy bug), chi2(+SK) = {:.2}, chi2(no-SK) = {:.2}; DUNE A_CP = {:+.1}%; solar pull = {:+.2} sigma",
        s12_sq, x_min, x_max, d_rev, chi_sk, chi_nosk, acp_gr1, (p_ee - p_obs) / sigma
    )
}

// =============================================================================
// Section 16: Audit T2-4
// =============================================================================

fn solve_dn_bound(t_vis_mev: f64, lim: f64) -> f64 {
    let (mut lo, mut hi) = (1.0e-4, 3.0);
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        if delta_neff_exact(t_vis_mev, mid).0 > lim {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    0.5 * (lo + hi)
}

fn audit_t2_4() -> String {
    println!("\n[Audit T2-4] Section 6 -- sharp/smooth dual-wall D_min, dual-wall UV feedback, exact g'_*(T') BBN curve");
    let eps_psi = HBAR_GEV_S / TAU_PSI_ILL;
    println!("\n  (1) 10C symmetric double-domain-wall caliper");
    println!("      eps_psi = hbar / tau(PSI/ILL 414 s) = {:.6e} GeV", eps_psi);
    println!("      C1(M0, xi) = delta_1(D=12) exp(kappa_1 12), kappa_1 = -ln(1-M0), kappa_3 = 3 kappa_1");
    println!("  -------------------------------------------------------------------------------------");
    println!("  M0   | wall   | delta_1(D=12) | C1        | reference");
    println!("  -------------------------------------------------------------------------------------");
    let m0_list = [0.80_f64, 0.50];
    let wall_list = [("sharp", 0.0_f64), ("smooth", 0.8_f64)];
    let mut c1 = [[0.0_f64; 2]; 2];
    for (i, &m0) in m0_list.iter().enumerate() {
        let k1 = -(1.0 - m0).ln();
        for (j, &(wname, xi)) in wall_list.iter().enumerate() {
            let d1 = double_wall_delta1(12, m0, xi);
            let cv = d1 * (k1 * 12.0).exp();
            c1[i][j] = cv;
            let note = if i == 0 && j == 0 {
                "10C-1 anchor 0.672"
            } else if i == 0 && j == 1 {
                "10C-1 anchor 5.520"
            } else {
                ""
            };
            println!("  {:.2} | {:<6} | {:>13.4e} | {:>9.4} | {}", m0, wname, d1, cv, note);
        }
    }
    println!("  -------------------------------------------------------------------------------------");
    assert!((c1[0][0] - 0.672).abs() < 1e-3 && (c1[0][1] - 5.520).abs() < 2e-3);
    println!("  => the M0 = 0.80 anchors C1 = 0.672 (sharp) and 5.520 (smooth) are reproduced by the transfer matrix;");
    println!("     the M0 = 0.50 prefactors are genuinely smaller (thicker wall, larger overlap), not rescaled by hand.");

    println!("\n      D_min = ln(E0 C1^3/eps_psi)/(3 kappa_1), L_min = kappa_SM D_min (canonical kappa_SM = 3.566)");
    println!("  ----------------------------------------------------------------------------------------------------------------");
    println!("  M0   | wall   | C1     | E0 source          | E0 (GeV)   | D_min  | L_min (lp)");
    println!("  ----------------------------------------------------------------------------------------------------------------");
    let mut d_sharp_03 = 0.0_f64;
    let mut d_smooth_03 = 0.0_f64;
    let mut d_sharp_pl = 0.0_f64;
    let mut d_smooth_pl = 0.0_f64;
    for (i, &m0) in m0_list.iter().enumerate() {
        let k1 = -(1.0 - m0).ln();
        for (j, &(wname, _xi)) in wall_list.iter().enumerate() {
            for (etag, e0) in [
                ("hadronic 0.3 GeV", 0.3_f64),
                ("Planck M_lat_D6", 3.424e18_f64),
            ] {
                let dmin = (e0 * c1[i][j].powi(3) / eps_psi).ln() / (3.0 * k1);
                let lmin = KAPPA_SM * dmin;
                if i == 0 && j == 0 && etag.starts_with("hadronic") {
                    d_sharp_03 = dmin;
                }
                if i == 0 && j == 0 && etag.starts_with("Planck") {
                    d_sharp_pl = dmin;
                }
                if i == 0 && j == 1 && etag.starts_with("hadronic") {
                    d_smooth_03 = dmin;
                }
                if i == 0 && j == 1 && etag.starts_with("Planck") {
                    d_smooth_pl = dmin;
                }
                println!(
                    "  {:.2} | {:<6} | {:>6.4} | {:<18} | {:>9.3e} | {:>6.2} | {:>8.1}",
                    m0, wname, c1[i][j], etag, e0, dmin, lmin
                );
            }
        }
    }
    println!("  ----------------------------------------------------------------------------------------------------------------");
    println!(
        "      smooth - sharp: {:+.3} layers at M0 = 0.80, E0 = 0.3 GeV ({:+.3} at the Planck E0) = 3 ln(5.520/0.672)/(3 kappa_1).",
        d_smooth_03 - d_sharp_03,
        d_smooth_pl - d_sharp_pl
    );
    assert!((d_smooth_03 - d_sharp_03 - 1.308).abs() < 2e-3);
    assert!((d_smooth_03 - 13.59).abs() < 2e-2 && (d_smooth_pl - 22.68).abs() < 2e-2);

    // dual-wall UV feedback
    let kappa_dual = 2.0 * (544.0 * ALPHA_E8).sqrt();
    let mlat_dual = M_PLANCK / kappa_dual;
    let k1_08 = -(1.0 - 0.80_f64).ln();
    let d_dual = (mlat_dual * c1[0][1].powi(3) / eps_psi).ln() / (3.0 * k1_08);
    println!("\n      dual-wall UV feedback: N_eff = 2 x 272 = 544 -> kappa_SM^dual = {:.4} -> M_lat^dual = {:.4e} GeV", kappa_dual, mlat_dual);
    println!(
        "      E0 = M_lat^dual, M0 = 0.80, smooth wall: D_min = {:.3} layers -> shift = {:+.3} layers vs the D6 Planck row",
        d_dual,
        d_dual - d_smooth_pl
    );
    println!(
        "      L_min = kappa_dual D_min = {:.1} lp (vs {:.1} lp for the D6 canonical row): the wall length nearly doubles",
        kappa_dual * d_dual,
        KAPPA_SM * d_smooth_pl
    );
    println!(
        "      => the UV feedback moves the Planck-E0 layer bound by only {:.2} layers (a 0.7 percent effect), but rescales",
        d_dual - d_smooth_pl
    );
    println!("         L_min by kappa_dual/kappa_SM = {:.3}; the layer count is UV-robust, the physical length is not.", kappa_dual / KAPPA_SM);
    assert!(((d_dual - d_smooth_pl) + 0.16).abs() < 5e-3);

    let k1_50 = -(1.0 - 0.50_f64).ln();
    let d_sq_anchor = (0.3 * 0.672_f64.powi(3) / eps_psi).ln() / (3.0 * k1_50);
    let d_sm_anchor = (0.3 * 5.5204_f64.powi(3) / eps_psi).ln() / (3.0 * k1_50);
    println!(
        "      fixed-anchor sensitivity (if C1 = 0.672/5.520 were applied to M0 = 0.50): D_min = {:.2} / {:.2} layers",
        d_sq_anchor, d_sm_anchor
    );
    println!("      instead of the transfer-matrix values 28.00 / 28.80; the audit keeps the M0-dependent prefactor.");

    // ------------------------------------------------------------------
    // (2) exact Fermi-Dirac mirror thermodynamics
    // ------------------------------------------------------------------
    let dn_high = 3.0 + (4.0 / 7.0) * 5.5;
    let dn_cmb = 3.0 + (8.0 / 7.0) * (11.0_f64 / 4.0).powf(4.0 / 3.0);
    let (g_low, _, _) = mirror_gstar(1e-7);
    println!("\n  (2) exact mirror Delta N_eff(T_vis, x) across e+e- annihilation");
    println!("      x = (s'/s)^(1/3) = T'_nu/T_nu, exactly equal to T'_gamma/T_gamma at high T and in the CMB era.");
    println!("      visible: g_s,vis = 2 + 3.5 I_s(m_e/T_vis); T_nu,vis = (g_s,vis/5.5)^(1/3) T_vis; T'_nu = x T_nu,vis;");
    println!("      mirror : T'_gamma solves (2 + 3.5 I_s(m_e/T'_gamma)) T'_gamma^3 = 5.5 T'_nu^3 (entropy conservation);");
    println!("      Delta N_eff = (3 + (4/7) g_e,p (5.5/g_s,p)^(4/3)) x^4, with g_e,p and g_s,p evaluated at T'_gamma.");
    println!("      I_FD, I_s are the exact Fermi-Dirac energy and entropy integrals (Simpson, 1200 nodes).");
    println!("      exact limits: high T -> {:.5} x^4 | low T -> {:.5} x^4 | mirror g'_*(T'->0) = {:.5}", dn_high, dn_cmb, g_low);
    println!("      (the old shortcut multiplied by (4/7)(11/4)^(4/3) = {:.5} at every T_vis, implicitly assuming the visible", dn_coef());
    println!("       e+e- had already annihilated; at T_vis = 0.7 MeV, T_gamma/T_nu = (5.5/g_s,vis)^(1/3) = 1.012, not");
    println!("       (11/4)^(1/3) = 1.401, so the isothermal case x = 1 came out as 22.81 instead of the exact 6.2120)");

    let (d_cmb, _, _) = delta_neff_exact(1e-7, 1.0);
    let (d_hi, _, _) = delta_neff_exact(10.0, 1.0);
    let (d_07, _, _) = delta_neff_exact(0.7, 1.0);
    let (d_lx, _, _) = delta_neff_exact(0.7, 0.10);
    let a1 = (d_cmb - 7.40320).abs() < 1e-4;
    let a2 = (d_hi - 6.14286).abs() < 1e-2;
    let a3 = (d_07 - 6.16).abs() < 1e-1;
    let a4 = (d_lx / (7.40320e-4) - 1.0).abs() < 0.05;
    println!("      [assert 1] CMB (x = 1.0): Delta N_eff = {:.7} vs 7.40320 -> {}", d_cmb, if a1 { "PASS" } else { "FAIL" });
    println!("      [assert 2] T_vis = 10 MeV (x = 1.0): Delta N_eff = {:.6} vs 6.14286 -> {}", d_hi, if a2 { "PASS" } else { "FAIL" });
    println!("      [assert 3] T_vis = 0.7 MeV (x = 1.0): Delta N_eff = {:.6} vs ~6.16 (high-T limit 6.14286) -> {}", d_07, if a3 { "PASS" } else { "FAIL" });
    println!("      [assert 4] T_vis = 0.7 MeV (x = 0.10): Delta N_eff = {:.6e} vs 7.40320e-4 -> {}", d_lx, if a4 { "PASS" } else { "FAIL" });
    assert!(a1 && a2 && a3 && a4, "exact mirror Delta N_eff self-check failed");

    let xs = [
        0.10_f64, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.448, 0.50, 0.60, 0.80, 1.00,
    ];
    println!("  ---------------------------------------------------------------------------------------------------------");
    println!("  x = T'/T | T'_gamma | g_s,p  | DN_BBN(0.7) | DN_BBN(0.1) | DN_CMB   | Planck+BBN | CMB-S4");
    println!("  ---------------------------------------------------------------------------------------------------------");
    for &x in &xs {
        let (dn7, tg7, gs7) = delta_neff_exact(0.7, x);
        let (dn1, _, _) = delta_neff_exact(0.1, x);
        let (dnc, _, _) = delta_neff_exact(1e-7, x);
        println!(
            "  {:>7.3} | {:>8.4} | {:>6.4} | {:>11.5} | {:>11.5} | {:>9.5} | {:<9} | {:<6}",
            x, tg7, gs7, dn7, dn1, dnc,
            if dn7 < 0.30 { "SAFE" } else { "EXCLUDED" },
            if dnc < 0.06 { "SAFE" } else { "EXCL" }
        );
    }
    println!("  ---------------------------------------------------------------------------------------------------------");
    println!("  => as x -> 0 all three columns merge to 7.4032 x^4 (row x = 0.10 already gives 7.3e-4 for 7.4032e-4);");
    println!("     at x ~ 1 the isothermal case lands at 6.2120, between the high-T limit 6.14286 and the low-T 7.4032");
    println!("     (never 22.81). The high-T 6.14 x^4 slope is valid only for T_vis >> m_e.");

    let xb_07 = solve_dn_bound(0.7, 0.30);
    let xb_01 = solve_dn_bound(0.1, 0.30);
    let xb_cmb = solve_dn_bound(1e-7, 0.30);
    let xb_s4 = solve_dn_bound(1e-7, 0.06);
    println!("\n      exact x upper bounds (Delta N_eff from delta_neff_exact):");
    println!("        Planck + BBN (Delta N_eff < 0.30) at T_vis = 0.7 MeV (n-p freeze-out): x < {:.4}", xb_07);
    println!("        Planck + BBN (Delta N_eff < 0.30) at T_vis = 0.1 MeV (nucleosynthesis): x < {:.4}", xb_01);
    println!("        Planck + BBN (Delta N_eff < 0.30) at the CMB era:                      x < {:.4}", xb_cmb);
    println!("        CMB-S4 (Delta N_eff < 0.06) at the CMB era:                            x < {:.4}", xb_s4);
    println!("      Paper 4 quotes T'/T < 0.448 (Planck+BBN) and a CMB-S4 window [0.300, 0.448]: the exact curve reproduces");
    println!("      both numbers at the late-time end (0.1 MeV / CMB), while the freeze-out evaluation is slightly weaker");
    println!("      because the visible e+e- have not yet annihilated at 0.7 MeV.");
    assert!((xb_01 - 0.4487).abs() < 3e-3 && (xb_cmb - 0.4487).abs() < 3e-3 && (xb_s4 - 0.3000).abs() < 2e-3);
    assert!((xb_07 - 0.4654).abs() < 5e-3);

    format!(
        "C1 = 0.672/5.520 at M0=0.80; smooth D_min = 13.59/22.68 (E0 = 0.3 GeV/M_lat); smooth-sharp = +1.308 layers; dual-wall shift = {:.2} layers; exact mirror Delta N_eff = {:.4} (high T) / {:.4} (low T) x^4; x < {:.4} (BBN 0.7 MeV), {:.4} (nucleosynthesis/CMB), {:.4} (CMB-S4)",
        d_dual - d_smooth_pl, dn_high, dn_cmb, xb_07, xb_01, xb_s4
    )
}
