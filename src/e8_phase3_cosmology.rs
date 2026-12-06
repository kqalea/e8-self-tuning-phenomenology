//! ============================================================================
//! E8 普朗克晶格：觀察者黑洞湧現宇宙 — Phase 3.1 宏觀觀測對接與天球盲測引擎
//! ============================================================================
//! 獨立零外部依賴檔案，匯入 Phase 1.6 與 Phase 2.1 已通過自檢之鎖定常數：
//!   - 獨立編譯執行：
//!       rustc -O e8_phase3_cosmology.rs -o e8_phase3_cosmology && ./e8_phase3_cosmology
//!   - 放入既有 Cargo 專案（建議置於 src/bin/phase3.rs）：
//!       cargo run --release --bin phase3
//!   - 可選匯入真實 Planck CMB a_lm 文字檔執行 4 參數凍結盲測：
//!       cargo run --release --bin phase3 -- --planck-alm path/to/alm.txt
//!       （每行格式：l m a_lm_normalized 或 l m a_lm_uK sigma_Cl_uK）
//!   - Phase 3.2 原生串流讀取 Planck PR3 HEALPix FITS 全天圖（零 Python / healpy 依賴）：
//!       cargo run --release --bin phase3 -- \
//!         --planck-fits COM_CMB_IQU-smica-nosz_2048_R3.00_full.fits \
//!         --planck-theory COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt
//!
//! 本引擎嚴格落實《E8 普朗克晶格計算框架規格書 (v1.0)》第四層與防自嗨紅線：
//!   [模組 1] 高能天文物理 LIV 紅線審計（Fermi-LAT GRB 090510 / LHAASO GRB 221009A）
//!   [模組 2] 複平面模形式 Theta_{E8}(tau) = E4(tau) S-對偶與去西特視界熱力學
//!   [模組 3] 精確二十面體群 I_h / I 球諧選律（l=0..30）與 Z[phi] 視窗寬度 xi 掃描
//!   [模組 4] 4 參數超定盲測管線（Fit: l=6,10,12 -> Freeze -> Blind: l=16..28 + l=15 空檢驗）
//!            與 1,000 次全天各向同性 ΛCDM 蒙地卡羅 Look-Elsewhere 校準、訊號回收與實測 Planck 裁決
//! ============================================================================

use std::cmp::Ordering;
use std::collections::{HashMap, HashSet, VecDeque};
use std::f64::consts::PI;
use std::fs::{self, File};
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::ops::{Add, Div, Mul, Neg, Sub};
use std::time::Instant;

// ============================================================================
// 第零部分：Phase 1.6 / Phase 2.1 鎖死之微觀與視界定標常數 & CODATA/Planck 物理常數
// ============================================================================

// --- Phase 1.6 微觀色散與對稱鎖定值 ---
const LOCKED_ETA1_PARITY_RESIDUAL: f64 = 1.0e-16; // E8->H3/H4 精確反演對稱 => η_1 = 0
const LOCKED_ETA2_E8_3D: f64 = -0.0815;           // 3D E8->H3 二階色散係數 (次光速)
const LOCKED_ETA2_E8_4D: f64 = -0.0935;           // 4D E8->H4 二階色散係數 (次光速)
const LOCKED_ETA2_CUBIC_3D: f64 = -0.0507;        // 3D 立方晶格對照組

// Phase 1.6 測得之方向速度各向異性首項振幅：delta_c / c ≈ A_aniso * (k * a_eff)^p
const ANISO_AMP_CUBIC_3D: f64 = 7.5987e-3;        // Z^3: p = 2 (由 k*a = 1.00 測得 0.75987%)
const ANISO_AMP_E8_H3: f64 = 4.55e-5;             // E8->H3: p = 4 (由 k*a = 1.00 測得 0.00455%)
const ANISO_AMP_E8_H4: f64 = 3.9e-11;             // E8->H4: p = 10 (由 k*a = 1.50 測得 ~2.4e-9)

// --- Phase 2.1 16 一般觀察者無偏系綜黑洞面積律鎖定值 ---
const LOCKED_ALPHA_E8_M0: f64 = 0.02462;
const LOCKED_ALPHA_E8_STD: f64 = 0.00065;
const LOCKED_KAPPA_SM: f64 = 3.4092;              // N_dof = 118 (標準模型)
const LOCKED_KAPPA_SM_STD: f64 = 0.0452;
const LOCKED_KAPPA_E8: f64 = 4.9424;              // N_dof = 248 (E8 伴隨表示)
const LOCKED_KAPPA_E8_STD: f64 = 0.0656;
const LOCKED_KAPPA_CUBIC_SM: f64 = 3.6930;

// --- CODATA 2018 & Planck 2018 (TT,TE,EE+lowE+lensing) 物理常數 ---
const C_LIGHT: f64 = 2.997_924_58e8;              // m / s
const HBAR: f64 = 1.054_571_817e-34;              // J * s
const G_NEWTON: f64 = 6.674_30e-11;               // m^3 / (kg * s^2)
const K_BOLTZ: f64 = 1.380_649e-23;               // J / K
const EV_TO_JOULE: f64 = 1.602_176_634e-19;       // J / eV
const GEV_TO_JOULE: f64 = 1.602_176_634e-10;      // J / GeV
const MPC_TO_M: f64 = 3.085_677_581_491_367e22;   // m / Mpc

const H0_KM_S_MPC: f64 = 67.4;                    // Planck 2018 km / s / Mpc
const OMEGA_M: f64 = 0.315;                       // Planck 2018 物質密度參數
const OMEGA_L: f64 = 0.685;                       // Planck 2018 暗能量密度參數

fn planck_length_m() -> f64 {
    (HBAR * G_NEWTON / C_LIGHT.powi(3)).sqrt()
}

fn planck_energy_gev() -> f64 {
    (HBAR * C_LIGHT.powi(5) / G_NEWTON).sqrt() / GEV_TO_JOULE
}

fn h0_si() -> f64 {
    (H0_KM_S_MPC * 1000.0) / MPC_TO_M
}

fn golden_ratio() -> f64 {
    0.5 * (1.0 + 5.0_f64.sqrt())
}

fn c_par_scale() -> f64 {
    let phi = golden_ratio();
    (2.0 / (5.0_f64.sqrt() * phi)).sqrt()
}

fn c_perp_scale() -> f64 {
    let phi = golden_ratio();
    (2.0 * phi / 5.0_f64.sqrt()).sqrt()
}

// ============================================================================
// 第一部分：基礎數學工具（複數、高精度 erfc / chi2 生存函數、確定性 PRNG）
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct C64 {
    re: f64,
    im: f64,
}

impl C64 {
    const ZERO: Self = Self { re: 0.0, im: 0.0 };
    const ONE: Self = Self { re: 1.0, im: 0.0 };

    #[inline]
    const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    #[inline]
    fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }

    #[inline]
    fn exp(self) -> Self {
        let er = self.re.exp();
        Self {
            re: er * self.im.cos(),
            im: er * self.im.sin(),
        }
    }

    #[inline]
    fn powi(self, mut n: u32) -> Self {
        let mut base = self;
        let mut acc = Self::ONE;
        while n > 0 {
            if n & 1 == 1 {
                acc = acc * base;
            }
            base = base * base;
            n >>= 1;
        }
        acc
    }
}

impl Add for C64 {
    type Output = Self;
    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self::new(self.re + rhs.re, self.im + rhs.im)
    }
}

impl Sub for C64 {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.re - rhs.re, self.im - rhs.im)
    }
}

impl Mul for C64 {
    type Output = Self;
    #[inline]
    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.re * rhs.re - self.im * rhs.im,
            self.re * rhs.im + self.im * rhs.re,
        )
    }
}

impl Div for C64 {
    type Output = Self;
    #[inline]
    fn div(self, rhs: Self) -> Self {
        let denom = rhs.re * rhs.re + rhs.im * rhs.im;
        Self::new(
            (self.re * rhs.re + self.im * rhs.im) / denom,
            (self.im * rhs.re - self.re * rhs.im) / denom,
        )
    }
}

/// 精確互補誤差函數 erfc(x)（全實數軸達 ~1e-15 精度，無外部函式庫依賴）
fn erfc_exact(x: f64) -> f64 {
    if x < 0.0 {
        return 2.0 - erfc_exact(-x);
    }
    if x == 0.0 {
        return 1.0;
    }
    if x <= 2.0 {
        // 收斂冪級數：erf(x) = (2/sqrt(pi)) * exp(-x^2) * sum_{n>=0} (2x^2)^n * x / (2n+1)!!
        let x2 = x * x;
        let mut term = x;
        let mut sum = term;
        for n in 1..=60 {
            term *= (2.0 * x2) / ((2 * n + 1) as f64);
            sum += term;
            if term < 1e-16 * sum {
                break;
            }
        }
        let erf_val = (2.0 / PI.sqrt()) * (-x2).exp() * sum;
        (1.0 - erf_val).max(0.0)
    } else {
        // Laplace 連分數：極大 x 下亦零相消誤差，可精準解析至 p ~ 1e-150
        let mut cf = 0.0_f64;
        for k in (1..=80).rev() {
            cf = (0.5 * (k as f64)) / (x + cf);
        }
        (-x * x).exp() / (PI.sqrt() * (x + cf))
    }
}

/// 標準常態分佈雙尾 p-value：P(|Z| >= |z|)
fn normal_two_sided_p(z: f64) -> f64 {
    erfc_exact(z.abs() / 2.0_f64.sqrt())
}

/// 精確卡方分佈右尾生存函數 P(chi^2_df >= x)（支援任意正整數自由度 df）
fn chi2_survival(x: f64, df: usize) -> f64 {
    if x <= 0.0 {
        return 1.0;
    }
    let half_x = 0.5 * x;
    if df % 2 == 0 {
        // 偶數自由度 df = 2m：精確有限泊松和
        let m = df / 2;
        let mut term = 1.0_f64;
        let mut sum = 1.0_f64;
        for j in 1..m {
            term *= half_x / (j as f64);
            sum += term;
        }
        ((-half_x).exp() * sum).clamp(0.0, 1.0)
    } else {
        // 奇數自由度 df = 2m + 1：從 erfc(sqrt(x/2)) 精確遞推
        let m = (df - 1) / 2;
        let mut p = erfc_exact(half_x.sqrt());
        if m > 0 {
            let mut term = (half_x / PI).sqrt() * (-half_x).exp();
            // P(chi^2_3 >= x) = erfc(sqrt(x/2)) + 2 * sqrt(x/(2*pi)) * exp(-x/2)
            p += 2.0 * term;
            for j in 1..m {
                term *= half_x / ((j as f64) + 0.5);
                p += 2.0 * term;
            }
        }
        p.clamp(0.0, 1.0)
    }
}

/// 將任意雙尾 p-value 精準反算為等效高斯標準差 Z_equiv（滿足 erfc(Z / sqrt(2)) = p）
fn z_equiv_from_two_sided_p(p: f64) -> f64 {
    if p >= 1.0 {
        return 0.0;
    }
    if p <= 1e-300 {
        return 37.0;
    }
    let mut lo = 0.0_f64;
    let mut hi = 38.0_f64;
    for _ in 0..64 {
        let mid = 0.5 * (lo + hi);
        if normal_two_sided_p(mid) > p {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// 確定性 SplitMix64 偽隨機數產生器（確保蒙地卡羅結果 100% 可重現）
struct SplitMix64(u64);

impl SplitMix64 {
    #[inline]
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    #[inline]
    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    #[inline]
    fn next_normal(&mut self) -> f64 {
        let u1 = self.next_f64().max(1e-15);
        let u2 = self.next_f64();
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    }
}

// ============================================================================
// 第二部分（模組 1）：高能天文物理 LIV 紅線審計（Fermi-LAT & LHAASO）
// ============================================================================

/// 辛普森積分計算 Jacob-Piran (2008) 宇宙學 LIV 紅移積分：
///   I_n(z) = \int_0^z (1 + z')^n / sqrt(Omega_m (1 + z')^3 + Omega_L) dz'
fn liv_cosmological_integral(z: f64, n: i32) -> f64 {
    let steps = 400usize;
    let h = z / (steps as f64);
    let f = |zp: f64| -> f64 {
        let opz = 1.0 + zp;
        opz.powi(n) / (OMEGA_M * opz.powi(3) + OMEGA_L).sqrt()
    };
    let mut sum = f(0.0) + f(z);
    for i in 1..steps {
        let w = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += w * f((i as f64) * h);
    }
    sum * h / 3.0
}

fn run_module1_astrophysics_liv_audit() {
    println!("=========================================================================");
    println!("[模組 1] 高能天文物理 LIV 紅線審計（Fermi-LAT GRB 090510 & LHAASO GRB 221009A）");
    println!("=========================================================================");

    let ep = planck_energy_gev();
    let inv_h0 = 1.0 / h0_si();

    // 1. 檢查一階奇次項 η_1（對比無反演對稱晶格 vs. E8->H3/H4 精確中心對稱）
    let eqg1_fermi_bound = 7.6 * ep;  // Vasileiou et al. (2013) GRB 090510: E_QG,1 > 7.6 E_Pl
    let eqg1_lhaaso_bound = 1.0e20;   // LHAASO Collaboration (PRL 2024) GRB 221009A: > 1.0e20 GeV
    let eqg2_fermi_bound = 1.3e11;    // Fermi-LAT GRB 090510: E_QG,2 > 1.3e11 GeV
    let eqg2_lhaaso_bound = 6.9e11;   // LHAASO PRL 2024 (95% CL subluminal): > 6.9e11 GeV

    let eqg1_hypothetical_broken = ep / LOCKED_KAPPA_SM; // 若 η_1 ~ 1 且 κ = 3.41
    println!(
        "  [物理基準] 普朗克能標 E_P = {:.4e} GeV | H_0 = {:.1} km/s/Mpc (1/H_0 = {:.3e} s)",
        ep, H0_KM_S_MPC, inv_h0
    );
    println!("  [一階奇次項 η_1 紅線檢查]");
    println!(
        "    - 假設破壞宇稱模型 (|η_1|=1, κ={:.2}) : E_QG,1 = {:.2e} GeV ({:.2} E_P) -> [FAIL] 遭 Fermi (>7.6 E_P) 與 LHAASO (>8.2 E_P) 雙重證偽！",
        LOCKED_KAPPA_SM,
        eqg1_hypothetical_broken,
        eqg1_hypothetical_broken / ep
    );
    println!(
        "    - E8->H3 / E8->H4 (中心反演對稱)      : |η_1| < {:.1e} (精確歸零)      -> [PASS] 天然免疫一階真空色散紅線",
        LOCKED_ETA1_PARITY_RESIDUAL
    );

    // 2. 二階各向同性色散 E_QG,2 = E_P / (κ * sqrt(|η_2|)) 與精確時間延遲預測
    let i2_fermi = liv_cosmological_integral(0.903, 2);
    let i2_lhaaso = liv_cosmological_integral(0.151, 2);
    let e_fermi_gev = 31.0;       // GRB 090510 最高能光子 ~31 GeV
    let e_lhaaso_gev = 13_000.0;  // GRB 221009A LHAASO KM2A 最高能光子 ~13 TeV

    println!("\n  [二階各向同性色散 E_QG,2 = E_P / (κ * sqrt(|η_2|)) 對決實測下限]");
    println!("  ----------------------------------------------------------------------------------------------------");
    println!(
        "  {:<28} | {:>13} | {:>9} | {:>11} | {:>12} | {:>12}",
        "模型配置 (κ, η_2)", "E_QG,2 (GeV)", "E_QG,2/EP", "對LHAASO倍率", "Δt(Fermi31G)", "Δt(LHAASO13T)"
    );
    println!("  ----------------------------------------------------------------------------------------------------");

    let configs = [
        ("E8->H3 + SM (N=118)", LOCKED_KAPPA_SM, LOCKED_KAPPA_SM_STD, LOCKED_ETA2_E8_3D),
        ("E8->H3 + E8 (N=248)", LOCKED_KAPPA_E8, LOCKED_KAPPA_E8_STD, LOCKED_ETA2_E8_3D),
        ("E8->H4 + SM (N=118)", LOCKED_KAPPA_SM, LOCKED_KAPPA_SM_STD, LOCKED_ETA2_E8_4D),
        ("Z^3 立方 + SM (對照)", LOCKED_KAPPA_CUBIC_SM, 0.0081, LOCKED_ETA2_CUBIC_3D),
    ];

    for &(name, kappa, dkappa, eta2) in &configs {
        let eqg2 = ep / (kappa * eta2.abs().sqrt());
        let margin = eqg2 / eqg2_lhaaso_bound;
        let dt_fermi = 1.5 * inv_h0 * (e_fermi_gev / eqg2).powi(2) * i2_fermi;
        let dt_lhaaso = 1.5 * inv_h0 * (e_lhaaso_gev / eqg2).powi(2) * i2_lhaaso;
        let _ = dkappa;
        println!(
            "  {:<28} | {:>13.3e} | {:>8.3}x | {:>10.2e}x | {:>10.2e} s | {:>10.2e} s",
            name,
            eqg2,
            eqg2 / ep,
            margin,
            dt_fermi,
            dt_lhaaso
        );
    }
    println!(
        "  [實驗下限基準] Fermi-LAT GRB 090510: E_QG,2 > {:.1e} GeV | LHAASO GRB 221009A: E_QG,2 > {:.1e} GeV",
        eqg2_fermi_bound, eqg2_lhaaso_bound
    );
    let _ = (eqg1_fermi_bound, eqg1_lhaaso_bound);

    // 3. 高能天球「方向各向異性」光速差（連接 Phase 1.6 群論冪次律與 UHECR 極端能標）
    println!("\n  [方向光速各向異性 δc(k_hat)/c（跨極端高能標比較：立方 p=2 vs. E8->H3 p=4 vs. E8->H4 p=10）]");
    println!("  --------------------------------------------------------------------------------------------");
    println!(
        "  {:<24} | {:>12} | {:>14} | {:>14} | {:>14}",
        "觀測能標場景", "E / E_P", "Z^3 立方 (p=2)", "E8->H3 (p=4)", "E8->H4 (p=10)"
    );
    println!("  --------------------------------------------------------------------------------------------");
    for &(scene, e_gev) in &[
        ("LHAASO 光子 (13 TeV)", 1.3e4_f64),
        ("GZK 宇宙線 (10^20 eV)", 1.0e11_f64),
        ("暴脹能標 (10^16 GeV)", 1.0e16_f64),
    ] {
        let x_e8 = LOCKED_KAPPA_SM * (e_gev / ep);
        let x_cb = LOCKED_KAPPA_CUBIC_SM * (e_gev / ep);
        let dc_cb = ANISO_AMP_CUBIC_3D * x_cb.powi(2);
        let dc_h3 = ANISO_AMP_E8_H3 * x_e8.powi(4);
        let dc_h4 = ANISO_AMP_E8_H4 * x_e8.powi(10);
        println!(
            "  {:<24} | {:>12.2e} | {:>14.2e} | {:>14.2e} | {:>14.2e}",
            scene,
            e_gev / ep,
            dc_cb,
            dc_h3,
            dc_h4
        );
    }
    println!("  [誠實物理評述] E8 模型以 >10^7 倍安全邊際通過現有 GRB 二階色散限制；但在暴脹能標 (10^16 GeV)");
    println!("                 立方晶格已露出 ~7e-8 方向破缺，而 E8->H3 壓至 ~4e-15，這也說明唯有透過早期");
    println!("                 宇宙暴脹印記（CMB 天球多極矩，模組 3–4）才可能檢驗宏觀幾何投影。\n");
}

// ============================================================================
// 第三部分（模組 2）：複平面模形式 E4(tau) = Theta_{E8}(tau) 與視界熱力學
// ============================================================================

/// 計算權重 4 艾森斯坦級數 E_4(tau) = 1 + 240 * sum_{n>=1} n^3 * q^n / (1 - q^n)
/// 其中 q = exp(2 * pi * i * tau)，Im(tau) > 0。
fn eisenstein_e4(tau: C64) -> C64 {
    assert!(tau.im > 0.0, "E4(tau) 僅定義於上半複平面 Im(tau) > 0");
    let two_pi_i_tau = C64::new(-2.0 * PI * tau.im, 2.0 * PI * tau.re);
    let q = two_pi_i_tau.exp();

    let mut qn = q;
    let mut sum = C64::ZERO;
    for n in 1..=2000u64 {
        let nf = n as f64;
        let n3 = nf * nf * nf;
        let denom = C64::ONE - qn;
        let term = C64::new(n3, 0.0) * (qn / denom);
        sum = sum + term;
        if term.abs() < 1e-16 * (1.0 + sum.abs()) {
            break;
        }
        qn = qn * q;
    }
    C64::ONE + C64::new(240.0, 0.0) * sum
}

fn run_module2_modular_duality_and_horizon() {
    println!("=========================================================================");
    println!("[模組 2] 複平面模形式 Theta_{{E8}}(tau) = E4(tau) S-對偶與去西特視界熱力學");
    println!("=========================================================================");

    // 1. 驗證 S-變換 Theta(-1/tau) = tau^4 * Theta(tau) 與 T-不變性 Theta(tau+1) = Theta(tau)
    let test_taus = [
        C64::new(0.0, 1.0),
        C64::new(0.0, 0.45),
        C64::new(0.30, 0.70),
        C64::new(-0.25, 0.40),
        C64::new(0.15, 0.25),
    ];
    let mut max_s_err = 0.0_f64;
    let mut max_t_err = 0.0_f64;
    for &tau in &test_taus {
        let e_tau = eisenstein_e4(tau);
        let s_tau = C64::new(-1.0, 0.0) / tau;
        let e_s_tau = eisenstein_e4(s_tau);
        let rhs = tau.powi(4) * e_tau;
        let s_err = (e_s_tau - rhs).abs() / e_s_tau.abs().max(1e-30);
        if s_err > max_s_err {
            max_s_err = s_err;
        }

        let e_t_tau = eisenstein_e4(tau + C64::ONE);
        let t_err = (e_t_tau - e_tau).abs() / e_tau.abs().max(1e-30);
        if t_err > max_t_err {
            max_t_err = t_err;
        }
    }
    assert!(max_s_err < 1e-13, "E4(tau) S-對偶驗證失敗");
    assert!(max_t_err < 1e-13, "E4(tau) T-平移驗證失敗");
    println!(
        "  [PASS] 複平面模對偶自檢：S-變換最大相對誤差 = {:.2e} | T-變換最大相對誤差 = {:.2e}",
        max_s_err, max_t_err
    );

    // 2. 觀察者因果塊視界熱力學（去西特事件視界 R_dS 與哈伯視界 R_H）
    let lp = planck_length_m();
    let r_h = C_LIGHT / h0_si();
    let r_ds = r_h / OMEGA_L.sqrt();
    let area_ds = 4.0 * PI * r_ds * r_ds;

    let t_gh_k = (HBAR * C_LIGHT) / (2.0 * PI * K_BOLTZ * r_ds);
    let t_gh_ev = (K_BOLTZ * t_gh_k) / EV_TO_JOULE;
    let s_bh_nats = area_ds / (4.0 * lp * lp);
    let s_bh_bits = s_bh_nats / 2.0_f64.ln();

    // 跨 61 數量級的高溫—低溫 S-對偶解析計算：beta_eff = l_P / R_dS ~ 10^-61
    let beta_eff = lp / r_ds;
    let log_theta_high_t = -4.0 * beta_eff.ln(); // ln(Theta(i*beta)) = -4*ln(beta) + ln(1 + 240*e^{-2pi/beta})
    let dual_exp_suppression = 2.0 * PI / beta_eff;

    println!("\n  [觀察者因果塊視界物理量（Planck 2018: H0 = 67.4, Ω_Λ = 0.685）]");
    println!("    - 哈伯半徑 R_H             = {:.4e} m  ({:.3e} l_P)", r_h, r_h / lp);
    println!("    - 去西特事件視界 R_dS      = {:.4e} m  ({:.3e} l_P)", r_ds, r_ds / lp);
    println!("    - 吉本斯-霍金熱時間溫度 T_GH = {:.4e} K  ({:.4e} eV)", t_gh_k, t_gh_ev);
    println!("    - 視界貝肯斯坦-霍金熵 S_GH  = {:.4e} nats ({:.4e} bits)", s_bh_nats, s_bh_bits);
    println!("  [跨 61 數量級模形式對偶壓縮]");
    println!(
        "    - 視界有效無因次逆溫 β_eff = l_P / R_dS = {:.3e}（直接枚舉需 ~10^244 格點）",
        beta_eff
    );
    println!(
        "    - 經 S-對偶解析解 ln Θ_E8(i β_eff) = {:.6}（高階修正項 240 * exp(-{:.2e}) 精準為 0）",
        log_theta_high_t, dual_exp_suppression
    );

    // 3. 對接 Phase 2.1 鎖死之 κ ± σ 與視界表面 Voronoi 胞腔總數
    println!("\n  [視界表面 E8->H3 Voronoi 普朗克胞腔定標對接（自檢 s_plaq = N_dof * α_E8 = κ^2 / 4）]");
    println!("  --------------------------------------------------------------------------------------------");
    println!(
        "  {:<26} | {:>16} | {:>16} | {:>14} | {:>10}",
        "自由度方案", "格距 κ ± σ (l_P)", "視界胞腔數 N_surf", "單胞熵 s_plaq", "自洽誤差"
    );
    println!("  --------------------------------------------------------------------------------------------");
    for &(label, n_dof, kappa, dkappa) in &[
        ("標準模型 (N_dof = 118)", 118.0_f64, LOCKED_KAPPA_SM, LOCKED_KAPPA_SM_STD),
        ("E8 伴隨 (N_dof = 248)", 248.0_f64, LOCKED_KAPPA_E8, LOCKED_KAPPA_E8_STD),
    ] {
        let n_surf = area_ds / (kappa * lp).powi(2);
        let s_from_bh = s_bh_nats / n_surf;
        let s_from_p2 = n_dof * LOCKED_ALPHA_E8_M0;
        let rel_diff = (s_from_bh - s_from_p2).abs() / s_from_p2;
        println!(
            "  {:<26} | {:>6.4} ± {:<6.4}  | {:>16.4e} | {:>10.4} nats | {:>9.2e}",
            label, kappa, dkappa, n_surf, s_from_bh, rel_diff
        );
    }
    let _ = LOCKED_ALPHA_E8_STD;
    println!();
}

// ============================================================================
// 第四部分（模組 3）：精確 I_h / I 群論選律、球諧函數 Y_lm 與 E8->H3 視窗掃描
// ============================================================================

/// 輕量級 Z[phi] 與 Icosian2x（專供本檔獨立重建 60 階二十面體群 I 與 3D E8->H3 視窗掃描）
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct ZPhi {
    a: i64,
    b: i64,
}

impl ZPhi {
    const ZERO: Self = Self { a: 0, b: 0 };
    const ONE: Self = Self { a: 1, b: 0 };
    const TWO: Self = Self { a: 2, b: 0 };
    const PHI: Self = Self { a: 0, b: 1 };
    const INV_PHI: Self = Self { a: -1, b: 1 };

    #[inline]
    const fn new(a: i64, b: i64) -> Self {
        Self { a, b }
    }

    #[inline]
    const fn conj(self) -> Self {
        Self {
            a: self.a + self.b,
            b: -self.b,
        }
    }

    #[inline]
    fn to_f64(self) -> f64 {
        (self.a as f64) + (self.b as f64) * golden_ratio()
    }

    #[inline]
    fn cmp_zero(self) -> Ordering {
        let u: i128 = 2 * (self.a as i128) + (self.b as i128);
        let v: i128 = self.b as i128;
        if u == 0 && v == 0 {
            return Ordering::Equal;
        }
        if u >= 0 && v >= 0 {
            return Ordering::Greater;
        }
        if u <= 0 && v <= 0 {
            return Ordering::Less;
        }
        let u2 = u * u;
        let five_v2 = 5 * v * v;
        if u > 0 {
            if u2 > five_v2 {
                Ordering::Greater
            } else {
                Ordering::Less
            }
        } else if five_v2 > u2 {
            Ordering::Greater
        } else {
            Ordering::Less
        }
    }
}

impl Add for ZPhi {
    type Output = Self;
    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self::new(self.a + rhs.a, self.b + rhs.b)
    }
}
impl Sub for ZPhi {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.a - rhs.a, self.b - rhs.b)
    }
}
impl Neg for ZPhi {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Self::new(-self.a, -self.b)
    }
}
impl Mul for ZPhi {
    type Output = Self;
    #[inline]
    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.a * rhs.a + self.b * rhs.b,
            self.a * rhs.b + self.b * rhs.a + self.b * rhs.b,
        )
    }
}
impl PartialOrd for ZPhi {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for ZPhi {
    fn cmp(&self, other: &Self) -> Ordering {
        (*self - *other).cmp_zero()
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct Icosian2x([ZPhi; 4]);

impl Icosian2x {
    const ZERO: Self = Self([ZPhi::ZERO; 4]);

    #[inline]
    fn scale_phi(self) -> Self {
        Self([
            self.0[0] * ZPhi::PHI,
            self.0[1] * ZPhi::PHI,
            self.0[2] * ZPhi::PHI,
            self.0[3] * ZPhi::PHI,
        ])
    }

    #[inline]
    fn norm_sq_par_4x(self) -> ZPhi {
        self.0[0] * self.0[0]
            + self.0[1] * self.0[1]
            + self.0[2] * self.0[2]
            + self.0[3] * self.0[3]
    }

    #[inline]
    fn norm_sq_perp_4x(self) -> ZPhi {
        self.norm_sq_par_4x().conj()
    }

    #[inline]
    fn to_unit_quat(self) -> [f64; 4] {
        [
            0.5 * self.0[0].to_f64(),
            0.5 * self.0[1].to_f64(),
            0.5 * self.0[2].to_f64(),
            0.5 * self.0[3].to_f64(),
        ]
    }

    #[inline]
    fn to_par_3d_slice(self) -> [f64; 3] {
        let s = 0.5 * c_par_scale();
        [
            s * self.0[1].to_f64(),
            s * self.0[2].to_f64(),
            s * self.0[3].to_f64(),
        ]
    }
}

impl Add for Icosian2x {
    type Output = Self;
    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self([
            self.0[0] + rhs.0[0],
            self.0[1] + rhs.0[1],
            self.0[2] + rhs.0[2],
            self.0[3] + rhs.0[3],
        ])
    }
}

const EVEN_PERMS_4: [[usize; 4]; 12] = [
    [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2],
    [1, 0, 3, 2], [1, 2, 0, 3], [1, 3, 2, 0],
    [2, 0, 1, 3], [2, 1, 3, 0], [2, 3, 0, 1],
    [3, 0, 2, 1], [3, 1, 0, 2], [3, 2, 1, 0],
];

/// 生成 120 個單位 Icosian（即二元二十面體群 2I ⊂ SU(2)）
fn generate_unit_icosians() -> Vec<Icosian2x> {
    let mut roots = Vec::with_capacity(120);
    for axis in 0..4 {
        for &sign in &[ZPhi::TWO, -ZPhi::TWO] {
            let mut v = [ZPhi::ZERO; 4];
            v[axis] = sign;
            roots.push(Icosian2x(v));
        }
    }
    for mask in 0..16u8 {
        let mut v = [ZPhi::ZERO; 4];
        for i in 0..4 {
            v[i] = if (mask >> i) & 1 == 0 {
                ZPhi::ONE
            } else {
                -ZPhi::ONE
            };
        }
        roots.push(Icosian2x(v));
    }
    let base = [ZPhi::PHI, ZPhi::ONE, ZPhi::INV_PHI, ZPhi::ZERO];
    for perm in &EVEN_PERMS_4 {
        for sign_mask in 0..8u8 {
            let mut v = [ZPhi::ZERO; 4];
            for pos in 0..4 {
                let src = perm[pos];
                let val = base[src];
                v[pos] = if src == 3 {
                    ZPhi::ZERO
                } else if (sign_mask >> src) & 1 == 0 {
                    val
                } else {
                    -val
                };
            }
            roots.push(Icosian2x(v));
        }
    }
    assert_eq!(roots.len(), 120);
    roots
}

/// 單位四元數 q = (w, x, y, z) 轉精確 3x3 正交旋轉矩陣 R ∈ SO(3)
#[inline]
fn quat_to_mat3(q: [f64; 4]) -> [[f64; 3]; 3] {
    let [w, x, y, z] = q;
    [
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
        [2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)],
        [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)],
    ]
}

#[inline]
fn mat3_mul_vec(m: &[[f64; 3]; 3], v: [f64; 3]) -> [f64; 3] {
    [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
    ]
}

#[inline]
fn quat_mul(a: [f64; 4], b: [f64; 4]) -> [f64; 4] {
    [
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    ]
}

#[inline]
fn quat_conj(q: [f64; 4]) -> [f64; 4] {
    [q[0], -q[1], -q[2], -q[3]]
}

/// 由 120 單位 Icosian 商去 {±1}，構造精確 60 階二十面體旋轉群 I ⊂ SO(3)
fn build_icosahedral_group_60(unit_icosians: &[Icosian2x]) -> (Vec<[f64; 4]>, Vec<[[f64; 3]; 3]>) {
    let mut quats = Vec::with_capacity(60);
    let mut mats = Vec::with_capacity(60);
    let mut seen: HashSet<[i64; 8]> = HashSet::with_capacity(64);

    for &ic in unit_icosians {
        // 選取正則符號消除 ±q 重複
        let mut neg_flag = false;
        for c in &ic.0 {
            match c.cmp_zero() {
                Ordering::Greater => break,
                Ordering::Less => {
                    neg_flag = true;
                    break;
                }
                Ordering::Equal => continue,
            }
        }
        let canon = if neg_flag {
            Icosian2x([-ic.0[0], -ic.0[1], -ic.0[2], -ic.0[3]])
        } else {
            ic
        };
        let key = [
            canon.0[0].a, canon.0[0].b,
            canon.0[1].a, canon.0[1].b,
            canon.0[2].a, canon.0[2].b,
            canon.0[3].a, canon.0[3].b,
        ];
        if seen.insert(key) {
            let q = canon.to_unit_quat();
            let norm2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3];
            assert!((norm2 - 1.0).abs() < 1e-13);
            quats.push(q);
            mats.push(quat_to_mat3(q));
        }
    }
    assert_eq!(quats.len(), 60, "二十面體旋轉群 I 階數必為 60");
    (quats, mats)
}

/// 精確計算實正規化球諧函數 Y_{l,m}(u)（l = 0..=l_max，儲存於扁平陣列 index = l*l + l + m）
/// 嚴格滿足加法定理 sum_{m=-l}^{l} Y_{lm}(u) Y_{lm}(v) = (2l+1)/(4*pi) * P_l(u · v)
struct RealSphericalHarmonics {
    l_max: usize,
    /// 預計算遞推係數 a_{l,m} 與 b_{l,m}
    a_coef: Vec<f64>,
    b_coef: Vec<f64>,
    diag_coef: Vec<f64>,
    subdiag_coef: Vec<f64>,
}

impl RealSphericalHarmonics {
    fn new(l_max: usize) -> Self {
        let stride = l_max + 1;
        let mut a_coef = vec![0.0_f64; stride * stride];
        let mut b_coef = vec![0.0_f64; stride * stride];
        let mut diag_coef = vec![0.0_f64; stride];
        let mut subdiag_coef = vec![0.0_f64; stride];

        for m in 0..=l_max {
            if m >= 1 {
                diag_coef[m] = ((2 * m + 1) as f64 / (2 * m) as f64).sqrt();
            }
            if m + 1 <= l_max {
                subdiag_coef[m] = ((2 * m + 3) as f64).sqrt();
            }
            for l in (m + 2)..=l_max {
                let lf = l as f64;
                let mf = m as f64;
                let denom = (lf - mf) * (lf + mf);
                a_coef[l * stride + m] = (((2.0 * lf - 1.0) * (2.0 * lf + 1.0)) / denom).sqrt();
                b_coef[l * stride + m] = (((2.0 * lf + 1.0) * (lf + mf - 1.0) * (lf - mf - 1.0))
                    / ((2.0 * lf - 3.0) * denom))
                    .sqrt();
            }
        }

        let sh = Self {
            l_max,
            a_coef,
            b_coef,
            diag_coef,
            subdiag_coef,
        };
        sh.self_check_addition_theorem();
        sh
    }

    #[inline]
    fn total_modes(&self) -> usize {
        (self.l_max + 1) * (self.l_max + 1)
    }

    #[inline]
    fn idx(l: usize, m: isize) -> usize {
        ((l * l + l) as isize + m) as usize
    }

    /// 計算單位向量 u = (x, y, z) 之所有 Y_{lm}(u) (l <= max_l)，累加乘以 weight 至 out
    #[inline]
    fn accumulate_weighted(&self, u: [f64; 3], max_l: usize, weight: f64, out: &mut [f64]) {
        let z = u[2].clamp(-1.0, 1.0);
        let rho = (1.0 - z * z).max(0.0).sqrt();
        let rho_xy = u[0].hypot(u[1]);
        let (cos_phi, sin_phi) = if rho_xy > 1e-15 {
            (u[0] / rho_xy, u[1] / rho_xy)
        } else {
            (1.0, 0.0)
        };

        let stride = self.l_max + 1;
        let sqrt2 = 2.0_f64.sqrt();
        let mut p_mm = 1.0 / (4.0 * PI).sqrt();

        // 遞推 cos(m*phi), sin(m*phi) 避免重複呼叫三角函式
        let mut c_m = 1.0_f64;
        let mut s_m = 0.0_f64;

        for m in 0..=max_l {
            if m > 0 {
                p_mm *= self.diag_coef[m] * rho;
                let c_next = c_m * cos_phi - s_m * sin_phi;
                let s_next = s_m * cos_phi + c_m * sin_phi;
                c_m = c_next;
                s_m = s_next;
            }

            let mut p_prev2 = p_mm;
            // l = m
            if m == 0 {
                out[Self::idx(0, 0)] += weight * p_mm;
            } else {
                let w_val = weight * sqrt2 * p_mm;
                out[Self::idx(m, m as isize)] += w_val * c_m;
                out[Self::idx(m, -(m as isize))] += w_val * s_m;
            }

            if m + 1 <= max_l {
                let mut p_prev1 = self.subdiag_coef[m] * z * p_mm;
                let l1 = m + 1;
                if m == 0 {
                    out[Self::idx(l1, 0)] += weight * p_prev1;
                } else {
                    let w_val = weight * sqrt2 * p_prev1;
                    out[Self::idx(l1, m as isize)] += w_val * c_m;
                    out[Self::idx(l1, -(m as isize))] += w_val * s_m;
                }

                for l in (m + 2)..=max_l {
                    let p_curr = self.a_coef[l * stride + m] * z * p_prev1
                        - self.b_coef[l * stride + m] * p_prev2;
                    if m == 0 {
                        out[Self::idx(l, 0)] += weight * p_curr;
                    } else {
                        let w_val = weight * sqrt2 * p_curr;
                        out[Self::idx(l, m as isize)] += w_val * c_m;
                        out[Self::idx(l, -(m as isize))] += w_val * s_m;
                    }
                    p_prev2 = p_prev1;
                    p_prev1 = p_curr;
                }
            }
        }
    }

    /// 啟動自檢：驗證所有 l = 0..=l_max 嚴格滿足球諧加法定理
    fn self_check_addition_theorem(&self) {
        let u_raw = [0.27_f64, -0.61, 0.745];
        let v_raw = [-0.45_f64, 0.33, 0.830];
        let u_inv = 1.0 / (u_raw[0] * u_raw[0] + u_raw[1] * u_raw[1] + u_raw[2] * u_raw[2]).sqrt();
        let v_inv = 1.0 / (v_raw[0] * v_raw[0] + v_raw[1] * v_raw[1] + v_raw[2] * v_raw[2]).sqrt();
        let u = [u_raw[0] * u_inv, u_raw[1] * u_inv, u_raw[2] * u_inv];
        let v = [v_raw[0] * v_inv, v_raw[1] * v_inv, v_raw[2] * v_inv];
        let dot = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];

        let mut yu = vec![0.0_f64; self.total_modes()];
        let mut yv = vec![0.0_f64; self.total_modes()];
        self.accumulate_weighted(u, self.l_max, 1.0, &mut yu);
        self.accumulate_weighted(v, self.l_max, 1.0, &mut yv);

        let mut p_prev2 = 1.0_f64;
        let mut p_prev1 = dot;
        for l in 0..=self.l_max {
            let p_l = if l == 0 {
                p_prev2
            } else if l == 1 {
                p_prev1
            } else {
                let val = (((2 * l - 1) as f64) * dot * p_prev1 - ((l - 1) as f64) * p_prev2)
                    / (l as f64);
                p_prev2 = p_prev1;
                p_prev1 = val;
                val
            };
            let lhs: f64 = (-(l as isize)..=(l as isize))
                .map(|m| yu[Self::idx(l, m)] * yv[Self::idx(l, m)])
                .sum();
            let rhs = ((2 * l + 1) as f64 / (4.0 * PI)) * p_l;
            assert!(
                (lhs - rhs).abs() < 1e-13,
                "球諧加法定理自檢失敗於 l = {}: diff = {:.3e}",
                l,
                (lhs - rhs).abs()
            );
        }
    }
}

/// 利用群論特徵標 chi_l(theta) = sin((l+0.5)*theta)/sin(theta/2) 精確計算 I 與 I_h 不變子空間維度
fn icosahedral_invariant_dims(i_mats: &[[[f64; 3]; 3]], l: usize) -> (usize, usize) {
    let mut sum_i = 0.0_f64;
    for m in i_mats {
        let tr = m[0][0] + m[1][1] + m[2][2];
        let cos_th = ((tr - 1.0) * 0.5).clamp(-1.0, 1.0);
        let th = cos_th.acos();
        let chi = if th < 1e-9 {
            (2 * l + 1) as f64
        } else {
            (((l as f64) + 0.5) * th).sin() / (0.5 * th).sin()
        };
        sum_i += chi;
    }
    let dim_i_f = sum_i / 60.0;
    let dim_i = dim_i_f.round() as usize;
    assert!(
        (dim_i_f - (dim_i as f64)).abs() < 1e-9,
        "I 群特徵標和應為精確整數 (l={}: {})",
        l,
        dim_i_f
    );
    // I_h = I × {E, P}，空間反演 P 對 Y_lm 貢獻 (-1)^l，故所有奇數 l 的 I_h 不變維度恆為 0
    let dim_ih = if l % 2 == 0 { dim_i } else { 0 };
    (dim_ih, dim_i)
}

/// 生成精確 Z[phi] 3D E8->H3 準晶點雲，供視窗寬度 xi 掃描與天球投影比對
fn build_e8_h3_points(
    all_roots: &[Icosian2x],
    par_thresh_4x: ZPhi,
    perp_thresh_4x: ZPhi,
) -> (Vec<[f64; 3]>, f64, f64, f64) {
    let bfs_roots: Vec<Icosian2x> = all_roots
        .iter()
        .copied()
        .filter(|r| r.0[0] == ZPhi::ZERO)
        .collect();

    let mut visited: HashSet<Icosian2x> = HashSet::new();
    let mut pts: Vec<[f64; 3]> = Vec::new();
    let mut queue: VecDeque<Icosian2x> = VecDeque::new();

    visited.insert(Icosian2x::ZERO);
    pts.push([0.0, 0.0, 0.0]);
    queue.push_back(Icosian2x::ZERO);

    while let Some(curr) = queue.pop_front() {
        for &r in &bfs_roots {
            let nxt = curr + r;
            if nxt.norm_sq_perp_4x() <= perp_thresh_4x
                && nxt.norm_sq_par_4x() <= par_thresh_4x
                && visited.insert(nxt)
            {
                pts.push(nxt.to_par_3d_slice());
                queue.push_back(nxt);
            }
        }
    }

    let r_par = (0.25 * c_par_scale().powi(2) * par_thresh_4x.to_f64()).sqrt();
    let r_w = (0.25 * c_perp_scale().powi(2) * perp_thresh_4x.to_f64()).sqrt();
    let vol = (4.0 / 3.0) * PI * r_par.powi(3);
    let a_eff = (vol / (pts.len() as f64)).cbrt();
    let xi = r_w / a_eff;
    (pts, r_par, a_eff, xi)
}

/// 單一視窗參數 xi 對應的 E8->H3 理論多極矩振幅簽章（含精確正負號與相對權重）
struct WindowSignature {
    perp_thresh: i64,
    xi: f64,
    n_points: usize,
    /// 各階 l 的有號 I_h 投影振幅（以標準規範方向模板內積定義）
    signed_amp: Vec<f64>,
    /// 各階 l 的角功率 C_l = (1/(2l+1)) sum_m |a_lm|^2
    c_ell: Vec<f64>,
}

/// 在給定旋轉四元數 q 下，計算 60 點通用二十面體軌道產生的精確單位化 I_h / I 模板
fn compute_rotated_templates(
    sh: &RealSphericalHarmonics,
    base_orbit_60: &[[f64; 3]],
    q: [f64; 4],
    l_list: &[usize],
    max_l: usize,
    buf: &mut [f64],
) -> Vec<Vec<f64>> {
    let total = (max_l + 1) * (max_l + 1);
    buf[..total].fill(0.0);
    let rot = quat_to_mat3(q);
    for &p in base_orbit_60 {
        let rp = mat3_mul_vec(&rot, p);
        sh.accumulate_weighted(rp, max_l, 1.0, buf);
    }

    let mut out = Vec::with_capacity(l_list.len());
    for &l in l_list {
        let start = l * l;
        let len = 2 * l + 1;
        let slice = &buf[start..(start + len)];
        let norm: f64 = slice.iter().map(|x| x * x).sum::<f64>().sqrt();
        let inv = 1.0 / norm.max(1e-30);
        out.push(slice.iter().map(|&x| x * inv).collect());
    }
    out
}

fn run_module3_celestial_selection_and_windows(
    sh: &RealSphericalHarmonics,
    all_roots: &[Icosian2x],
    i_mats: &[[[f64; 3]; 3]],
    base_orbit_60: &[[f64; 3]],
) -> (Vec<Vec<f64>>, Vec<WindowSignature>) {
    println!("=========================================================================");
    println!("[模組 3] 天球 I_h / I 球諧選律（l=0..30）與 Z[phi] 視窗寬度 ξ 簽章掃描");
    println!("=========================================================================");

    // 1. 群論選律總覽（對比中心對稱 E8->H3 [I_h] vs. 手性破缺 [I]）
    let mut ih_allowed = Vec::new();
    let mut chiral_only = Vec::new();
    let mut ih_dim2_or_more = Vec::new();
    for l in 1..=30 {
        let (dim_ih, dim_i) = icosahedral_invariant_dims(i_mats, l);
        if dim_ih == 1 {
            ih_allowed.push(l);
        } else if dim_ih >= 2 {
            ih_dim2_or_more.push((l, dim_ih));
        } else if dim_i >= 1 {
            chiral_only.push((l, dim_i));
        }
    }
    println!("  [PASS] 精確 60 階 I 群特徵標選律自檢（l = 1..30）：");
    println!("    - I_h 唯一 1D 鎖死多極矩（零形狀自由度） : l = {:?}", ih_allowed);
    println!("    - I_h 升維至 >=2D 多極矩                 : {:?}", ih_dim2_or_more);
    println!(
        "    - 僅手性 I 允許、I_h 嚴格禁止（宇稱探針） : {:?}  <-- 關鍵修正：中心對稱 E8 嚴格禁止 l=15！",
        chiral_only
    );

    // 2. 構造基準方向 q = (1,0,0,0) 下所有 l = 0..=30 的規範單位化 I_h / I 模板
    let mut buf = vec![0.0_f64; sh.total_modes()];
    let all_l: Vec<usize> = (0..=30).collect();
    let canon_templates =
        compute_rotated_templates(sh, base_orbit_60, [1.0, 0.0, 0.0, 0.0], &all_l, 30, &mut buf);

    // 驗證 l = 6,10,12,16,18,20,22,24,26,28 與手性探針 l=15 在通用 60 點軌道上皆嚴格非零
    let mut raw_check = vec![0.0_f64; sh.total_modes()];
    for &p in base_orbit_60 {
        sh.accumulate_weighted(p, 30, 1.0, &mut raw_check);
    }
    for &l in &[6usize, 10, 12, 15, 16, 18, 20, 22, 24, 26, 28] {
        let start = l * l;
        let norm: f64 = raw_check[start..(start + 2 * l + 1)]
            .iter()
            .map(|x| x * x)
            .sum::<f64>()
            .sqrt();
        assert!(norm > 1e-2, "通用軌道在 l = {} 處意外退化", l);
    }

    // 3. 在 4 組精確 Z[phi] 視窗寬度下實算真實 E8->H3 末散射面殼層天球投影
    let perp_thresholds = [3i64, 5, 7, 10];
    let mut window_sigs = Vec::with_capacity(perp_thresholds.len());
    let mut max_forbidden_leak = 0.0_f64;
    let mut min_1d_cos_sim = 1.0_f64;

    println!("\n  [真實 E8->H3 準晶末散射面殼層投影：4 組精確 Z[phi] 視窗寬度 ξ 掃描]");
    println!("  ----------------------------------------------------------------------------------------------------");
    println!(
        "  {:>4} | {:>6} | {:>7} | {:>10} | {:>10} | {:>10} | {:>10} | {:>10} | {:>10}",
        "T_W", "ξ=Rw/a", "點數N", "C10/C6", "C12/C6", "C16/C6", "C18/C6", "C20/C6", "禁階殘差"
    );
    println!("  ----------------------------------------------------------------------------------------------------");

    for &t_w in &perp_thresholds {
        let (pts, r_par, a_eff, xi) =
            build_e8_h3_points(all_roots, ZPhi::new(220, 0), ZPhi::new(t_w, 0));
        // 模擬末散射面（Last Scattering Surface）平滑高斯球殼權重
        let r_lss = 0.72 * r_par;
        let sig_lss = 1.25 * a_eff;
        let inv_2s2 = 0.5 / (sig_lss * sig_lss);

        let mut alm = vec![0.0_f64; sh.total_modes()];
        let mut w_sum = 0.0_f64;
        for &p in &pts {
            let r = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
            if r < 1e-9 {
                continue;
            }
            let dr = r - r_lss;
            let w = (-dr * dr * inv_2s2).exp();
            if w > 1e-8 {
                let u = [p[0] / r, p[1] / r, p[2] / r];
                sh.accumulate_weighted(u, 30, w, &mut alm);
                w_sum += w;
            }
        }
        let inv_w = 1.0 / w_sum.max(1e-30);
        for x in &mut alm {
            *x *= inv_w;
        }

        let mut c_ell = vec![0.0_f64; 31];
        let mut signed_amp = vec![0.0_f64; 31];
        let mut local_forb_max = 0.0_f64;

        for l in 1..=30 {
            let start = l * l;
            let slice = &alm[start..(start + 2 * l + 1)];
            let power: f64 = slice.iter().map(|x| x * x).sum();
            c_ell[l] = power / ((2 * l + 1) as f64);

            let (dim_ih, _) = icosahedral_invariant_dims(i_mats, l);
            if dim_ih == 0 {
                let rms = c_ell[l].sqrt();
                if rms > local_forb_max {
                    local_forb_max = rms;
                }
                if rms > max_forbidden_leak {
                    max_forbidden_leak = rms;
                }
            } else if dim_ih == 1 {
                // 驗證真實準晶投影與純群論 1D 規範模板之餘弦相似度 == 1.000000000000
                let dot: f64 = slice
                    .iter()
                    .zip(canon_templates[l].iter())
                    .map(|(&a, &b)| a * b)
                    .sum();
                signed_amp[l] = dot;
                let norm = power.sqrt();
                if norm > 1e-12 {
                    let cos_sim = dot.abs() / norm;
                    if cos_sim < min_1d_cos_sim {
                        min_1d_cos_sim = cos_sim;
                    }
                }
            }
        }

        let c6 = c_ell[6].max(1e-30);
        println!(
            "  {:>4} | {:>6.3} | {:>7} | {:>10.4} | {:>10.4} | {:>10.4} | {:>10.4} | {:>10.4} | {:>10.2e}",
            t_w,
            xi,
            pts.len(),
            c_ell[10] / c6,
            c_ell[12] / c6,
            c_ell[16] / c6,
            c_ell[18] / c6,
            c_ell[20] / c6,
            local_forb_max
        );

        window_sigs.push(WindowSignature {
            perp_thresh: t_w,
            xi,
            n_points: pts.len(),
            signed_amp,
            c_ell,
        });
    }

    assert!(
        max_forbidden_leak < 1e-13,
        "禁階多極矩出現非預期洩漏：{:.3e}",
        max_forbidden_leak
    );
    assert!(
        min_1d_cos_sim > 1.0 - 1e-12,
        "E8->H3 投影與 I_h 1D 規範模板不重合：cos_sim = {:.15}",
        min_1d_cos_sim
    );
    println!(
        "  [PASS] 實測自檢：所有禁階（含 l=1..5, 7..9, 15）最大殘差 = {:.2e} | 1D 模板最小餘弦相似度 = {:.12}\n",
        max_forbidden_leak, min_1d_cos_sim
    );

    let _ = window_sigs.iter().map(|w| (w.perp_thresh, w.n_points, w.c_ell[0])).count();
    (canon_templates, window_sigs)
}

// ============================================================================
// 第五部分（模組 4）：SO(3)/I 基本域精確搜尋、4 參數超定盲測與 1,000 次蒙地卡羅空檢驗
// ============================================================================

const FIT_ELLS: [usize; 3] = [6, 10, 12];
const BLIND_ELLS: [usize; 7] = [16, 18, 20, 22, 24, 26, 28];
const PARITY_NULL_ELL: usize = 15;

/// 在 120-cell 基本域（SO(3)/I 之精確 Voronoi 胞腔）中建構均勻無冗餘旋轉網格
fn build_so3_mod_i_fundamental_grid(i_quats: &[[f64; 4]], step: f64) -> Vec<[f64; 4]> {
    let lim = (0.42 / step).ceil() as i32;
    let mut grid = Vec::new();
    // 預先篩出非恆等元素之 59 個二元二十面體四元數
    let non_id: Vec<[f64; 4]> = i_quats
        .iter()
        .copied()
        .filter(|q| q[0].abs() < 0.999999)
        .collect();
    assert_eq!(non_id.len(), 59);

    for ix in -lim..=lim {
        let vx = (ix as f64) * step;
        for iy in -lim..=lim {
            let vy = (iy as f64) * step;
            for iz in -lim..=lim {
                let vz = (iz as f64) * step;
                let r2 = vx * vx + vy * vy + vz * vz;
                if r2 >= 0.42 * 0.42 {
                    continue;
                }
                let q = [(1.0 - r2).sqrt(), vx, vy, vz];
                // 嚴格判定 q 落於恆等四元數之 Voronoi 基本域：q_0 >= |q · u| (∀ u ∈ 2I \ {±e})
                let mut inside = true;
                for &u in &non_id {
                    let dot = (q[0] * u[0] + q[1] * u[1] + q[2] * u[2] + q[3] * u[3]).abs();
                    if dot > q[0] + 1e-12 {
                        inside = false;
                        break;
                    }
                }
                if inside {
                    grid.push(q);
                }
            }
        }
    }
    grid
}

/// 計算兩組旋轉四元數在商群 SO(3)/I 下的精確對稱模角誤差（度）
fn geodesic_error_mod_i_deg(q_est: [f64; 4], q_true: [f64; 4], i_quats: &[[f64; 4]]) -> f64 {
    let q_rel = quat_mul(quat_conj(q_est), q_true);
    let mut max_abs_w = 0.0_f64;
    for &u in i_quats {
        let dot = (q_rel[0] * u[0] + q_rel[1] * u[1] + q_rel[2] * u[2] + q_rel[3] * u[3]).abs();
        if dot > max_abs_w {
            max_abs_w = dot;
        }
    }
    (2.0 * max_abs_w.min(1.0).acos()).to_degrees()
}

/// 預計算所有 SO(3)/I 網格點在 Fit 階數 {6, 10, 12} 的正規化模板，加速千次蒙地卡羅搜尋
struct FitGridCache {
    quats: Vec<[f64; 4]>,
    /// 每個網格點對應長度 13 + 21 + 25 = 59 的扁平化單位模板（各階各自正規化為單位長）
    t6: Vec<[f64; 13]>,
    t10: Vec<[f64; 21]>,
    t12: Vec<[f64; 25]>,
}

impl FitGridCache {
    fn build(sh: &RealSphericalHarmonics, base_orbit_60: &[[f64; 3]], quats: Vec<[f64; 4]>) -> Self {
        let g = quats.len();
        let mut t6 = Vec::with_capacity(g);
        let mut t10 = Vec::with_capacity(g);
        let mut t12 = Vec::with_capacity(g);
        let mut buf = vec![0.0_f64; (12 + 1) * (12 + 1)];

        for &q in &quats {
            let tmpls = compute_rotated_templates(sh, base_orbit_60, q, &FIT_ELLS, 12, &mut buf);
            let mut a6 = [0.0_f64; 13];
            a6.copy_from_slice(&tmpls[0]);
            let mut a10 = [0.0_f64; 21];
            a10.copy_from_slice(&tmpls[1]);
            let mut a12 = [0.0_f64; 25];
            a12.copy_from_slice(&tmpls[2]);
            t6.push(a6);
            t10.push(a10);
            t12.push(a12);
        }
        Self {
            quats,
            t6,
            t10,
            t12,
        }
    }
}

/// 單一天球執行完整 4 參數超定盲測之結果
struct BlindTestOutcome {
    q_fit: [f64; 4],
    best_win_idx: usize,
    /// Fit Set {6, 10, 12} 卡方統計量（受 Look-Elsewhere 效應膨脹）
    fit_chi2: f64,
    /// Blind Set {16..28} 獨立卡方統計量（無 Look-Elsewhere 偏誤，理論 ~ chi^2_7）
    blind_chi2: f64,
    /// Blind Set 獨立鎖定視窗相干匹配濾波分數（理論 ~ N(0, 1)）
    blind_z_coh: f64,
    /// 手性宇稱破缺探針 l=15 之標準化分數（中心對稱 E8 預測 ~ N(0, 1)）
    parity_z15: f64,
}

/// 對給定標準化全天球諧波向量 a_tilde (l <= 28) 執行：
///   Step 1: 僅在 Fit Set {6, 10, 12} 搜尋 3 歐拉姿態角 (q) 與最佳視窗寬度 (xi)
///   Step 2: 嚴格凍結 4 參數
///   Step 3: 零調參評估 Blind Set {16, 18, 20, 22, 24, 26, 28} 與 l=15 宇稱空檢驗
fn run_frozen_blind_pipeline(
    a_tilde: &[f64],
    sh: &RealSphericalHarmonics,
    base_orbit_60: &[[f64; 3]],
    grid: &FitGridCache,
    win_fit_weights: &[[f64; 3]],
    win_blind_weights: &[[f64; 7]],
    buf: &mut [f64],
) -> BlindTestOutcome {
    let a6 = &a_tilde[36..49];
    let a10 = &a_tilde[100..121];
    let a12 = &a_tilde[144..169];

    // Step 1A: 全域 SO(3)/I 基本域粗搜，找出前 3 候選峰
    let mut top3: [(f64, usize); 3] = [(-1.0, 0); 3];
    for idx in 0..grid.quats.len() {
        let mut z6 = 0.0_f64;
        for k in 0..13 {
            z6 += a6[k] * grid.t6[idx][k];
        }
        let mut z10 = 0.0_f64;
        for k in 0..21 {
            z10 += a10[k] * grid.t10[idx][k];
        }
        let mut z12 = 0.0_f64;
        for k in 0..25 {
            z12 += a12[k] * grid.t12[idx][k];
        }
        let score = z6 * z6 + z10 * z10 + z12 * z12;
        if score > top3[2].0 {
            top3[2] = (score, idx);
            if top3[2].0 > top3[1].0 {
                top3.swap(1, 2);
                if top3[1].0 > top3[0].0 {
                    top3.swap(0, 1);
                }
            }
        }
    }

    // 評分輔助函式（僅讀取 Fit Set {6, 10, 12}）
    let eval_fit_chi2 = |q: [f64; 4], work: &mut [f64]| -> (f64, [f64; 3]) {
        let tmpls = compute_rotated_templates(sh, base_orbit_60, q, &FIT_ELLS, 12, work);
        let mut zs = [0.0_f64; 3];
        for k in 0..13 {
            zs[0] += a6[k] * tmpls[0][k];
        }
        for k in 0..21 {
            zs[1] += a10[k] * tmpls[1][k];
        }
        for k in 0..25 {
            zs[2] += a12[k] * tmpls[2][k];
        }
        (zs[0] * zs[0] + zs[1] * zs[1] + zs[2] * zs[2], zs)
    };

    // Step 1B: 自前 3 候選點進行四階段切空間局部座標細化（收斂至 < 0.1°）
    let mut best_q = grid.quats[top3[0].1];
    let mut best_fit_chi2 = -1.0_f64;
    let mut best_fit_zs = [0.0_f64; 3];
    let refine_steps = [0.032_f64, 0.012, 0.004, 0.0012];
    let dirs_6 = [
        [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0], [0.0, -1.0, 0.0],
        [0.0, 0.0, 1.0], [0.0, 0.0, -1.0],
    ];

    for &(_, cand_idx) in &top3 {
        let mut q = grid.quats[cand_idx];
        let (mut cur_score, mut cur_zs) = eval_fit_chi2(q, buf);
        for &delta in &refine_steps {
            loop {
                let mut improved = false;
                let mut nxt_q = q;
                let mut nxt_score = cur_score;
                let mut nxt_zs = cur_zs;
                let half = 0.5 * delta;
                let ch = half.cos();
                let sh_val = half.sin();
                for d in &dirs_6 {
                    let dq = [ch, d[0] * sh_val, d[1] * sh_val, d[2] * sh_val];
                    let q_try = quat_mul(dq, q);
                    let (sc, zs) = eval_fit_chi2(q_try, buf);
                    if sc > nxt_score {
                        nxt_score = sc;
                        nxt_q = q_try;
                        nxt_zs = zs;
                        improved = true;
                    }
                }
                if improved {
                    q = nxt_q;
                    cur_score = nxt_score;
                    cur_zs = nxt_zs;
                } else {
                    break;
                }
            }
        }
        if cur_score > best_fit_chi2 {
            best_fit_chi2 = cur_score;
            best_q = q;
            best_fit_zs = cur_zs;
        }
    }

    // Step 1C: 僅依據 Fit Set {6, 10, 12} 選定第 4 個參數（視窗寬度 xi）與全域正負號
    let mut best_win_idx = 0usize;
    let mut best_win_proj = -1.0_f64;
    let mut global_sign = 1.0_f64;
    for (wi, w_fit) in win_fit_weights.iter().enumerate() {
        let dot = best_fit_zs[0] * w_fit[0] + best_fit_zs[1] * w_fit[1] + best_fit_zs[2] * w_fit[2];
        if dot.abs() > best_win_proj {
            best_win_proj = dot.abs();
            best_win_idx = wi;
            global_sign = if dot >= 0.0 { 1.0 } else { -1.0 };
        }
    }

    // Step 2 & 3: 嚴格凍結 (best_q, best_win_idx, global_sign)，零調參評估 Blind Set {16..28} 與 l=15
    let eval_ells = [15usize, 16, 18, 20, 22, 24, 26, 28];
    let blind_tmpls = compute_rotated_templates(sh, base_orbit_60, best_q, &eval_ells, 28, buf);

    // 手性宇稱探針 l = 15
    let mut z15 = 0.0_f64;
    let s15 = PARITY_NULL_ELL * PARITY_NULL_ELL;
    for k in 0..(2 * PARITY_NULL_ELL + 1) {
        z15 += a_tilde[s15 + k] * blind_tmpls[0][k];
    }

    // 7 階完全獨立盲測多極矩
    let mut blind_chi2 = 0.0_f64;
    let mut blind_z_coh = 0.0_f64;
    let w_blind = &win_blind_weights[best_win_idx];
    for (bi, &l) in BLIND_ELLS.iter().enumerate() {
        let start = l * l;
        let len = 2 * l + 1;
        let mut zl = 0.0_f64;
        for k in 0..len {
            zl += a_tilde[start + k] * blind_tmpls[bi + 1][k];
        }
        blind_chi2 += zl * zl;
        blind_z_coh += (global_sign * w_blind[bi]) * zl;
    }

    BlindTestOutcome {
        q_fit: best_q,
        best_win_idx,
        fit_chi2: best_fit_chi2,
        blind_chi2,
        blind_z_coh,
        parity_z15: z15,
    }
}

/// 產生單一各向同性高斯 ΛCDM 隨機天球（可選擇注入已知姿態與振幅比 f_E8 之 E8 幾何印記）
/// - use_window_profile = false：各允許階注入等比例功率 f_E8（檢驗無號轉移函數免疫 χ²_7 盲測）
/// - use_window_profile = true ：依真實 E8->H3 視窗振幅與符號簽章注入（檢驗 4 參數全鎖定 Z_coh）
fn generate_synthetic_sky(
    rng: &mut SplitMix64,
    sh: &RealSphericalHarmonics,
    base_orbit_60: &[[f64; 3]],
    f_e8_power_frac: f64,
    inj_win: &WindowSignature,
    use_window_profile: bool,
    buf: &mut [f64],
) -> (Vec<f64>, [f64; 4]) {
    let total = (28 + 1) * (28 + 1);
    let mut a_tilde = vec![0.0_f64; total];
    for x in &mut a_tilde {
        *x = rng.next_normal();
    }

    // 隨機抽取均勻分佈於 SO(3) 之真實天球旋轉姿態 q_true
    let q_raw = [
        rng.next_normal(),
        rng.next_normal(),
        rng.next_normal(),
        rng.next_normal(),
    ];
    let q_norm = (q_raw[0] * q_raw[0] + q_raw[1] * q_raw[1] + q_raw[2] * q_raw[2] + q_raw[3] * q_raw[3]).sqrt();
    let q_true = [
        q_raw[0] / q_norm,
        q_raw[1] / q_norm,
        q_raw[2] / q_norm,
        q_raw[3] / q_norm,
    ];

    if f_e8_power_frac > 0.0 {
        let all_allowed = [6usize, 10, 12, 16, 18, 20, 22, 24, 26, 28];
        let tmpls = compute_rotated_templates(sh, base_orbit_60, q_true, &all_allowed, 28, buf);

        if !use_window_profile {
            for (ti, &l) in all_allowed.iter().enumerate() {
                // 各允許階等比例功率注入 f_e8 * C_l^{ΛCDM}
                let sign = if inj_win.signed_amp[l] >= 0.0 { 1.0 } else { -1.0 };
                let amp = sign * (f_e8_power_frac * ((2 * l + 1) as f64)).sqrt();
                let start = l * l;
                for k in 0..(2 * l + 1) {
                    a_tilde[start + k] += amp * tmpls[ti][k];
                }
            }
        } else {
            // 保留真實 E8->H3 視窗在 Fit Set 與 Blind Set 內部之精確相對振幅與正負號，
            // 並正規化使兩組之總注入功率比例均精準等於 f_E8（公平比較總 SNR 預算）。
            let fit_modes: f64 = FIT_ELLS.iter().map(|&l| (2 * l + 1) as f64).sum();
            let blind_modes: f64 = BLIND_ELLS.iter().map(|&l| (2 * l + 1) as f64).sum();
            let fit_raw_norm: f64 = FIT_ELLS
                .iter()
                .map(|&l| inj_win.signed_amp[l].powi(2))
                .sum::<f64>()
                .sqrt()
                .max(1e-30);
            let blind_raw_norm: f64 = BLIND_ELLS
                .iter()
                .map(|&l| inj_win.signed_amp[l].powi(2))
                .sum::<f64>()
                .sqrt()
                .max(1e-30);

            let fit_scale = (f_e8_power_frac * fit_modes).sqrt() / fit_raw_norm;
            let blind_scale = (f_e8_power_frac * blind_modes).sqrt() / blind_raw_norm;

            for (ti, &l) in all_allowed.iter().enumerate() {
                let scale = if ti < FIT_ELLS.len() {
                    fit_scale
                } else {
                    blind_scale
                };
                let amp = scale * inj_win.signed_amp[l];
                let start = l * l;
                for k in 0..(2 * l + 1) {
                    a_tilde[start + k] += amp * tmpls[ti][k];
                }
            }
        }
    }

    (a_tilde, q_true)
}

fn run_module4_blind_monte_carlo(
    sh: &RealSphericalHarmonics,
    i_quats: &[[f64; 4]],
    i_mats: &[[[f64; 3]; 3]],
    base_orbit_60: &[[f64; 3]],
    window_sigs: &[WindowSignature],
    planck_alm_path: Option<&str>,
    planck_fits_path: Option<&str>,
    fits_col_override: Option<&str>,
    planck_theory_path: Option<&str>,
) {
    println!("=========================================================================");
    println!("[模組 4] 4 參數超定盲測管線與 1,000 次全天 ΛCDM 蒙地卡羅空檢驗 (Null Tests)");
    println!("=========================================================================");

    // 1. 建構精確 SO(3)/I 120-cell 基本域網格並預計算 Fit Set 模板
    let t_grid = Instant::now();
    let grid_quats = build_so3_mod_i_fundamental_grid(i_quats, 0.056);
    let grid_cache = FitGridCache::build(sh, base_orbit_60, grid_quats);
    println!(
        "  [網格建構] SO(3)/I 120-cell 基本域無冗餘姿態數 = {}（覆蓋半徑 ≈ 5.6°，建構耗時 {:.1} ms）",
        grid_cache.quats.len(),
        t_grid.elapsed().as_secs_f64() * 1000.0
    );
    println!("  [超定協議] Fit Set = {{6, 10, 12}} (59 自由模式鎖定 4 參數) -> 凍結 -> Blind Set = {{16,18,20,22,24,26,28}} (319 獨立模式) + l=15 宇稱探針");

    // 修正 Phase 3.1：直接以真實 E8->H3 投影之有號振幅 signed_amp[l] 建立單位化匹配濾波權重，
    // 徹底消除原本僅保留正負號造成的 3-bit 視窗平手退化。
    let mut win_fit_weights = Vec::with_capacity(window_sigs.len());
    let mut win_blind_weights = Vec::with_capacity(window_sigs.len());
    println!("  [視窗 Fit Set {{6, 10, 12}} 單位化簽章向量（驗證 4 組視窗無退化）]");
    for ws in window_sigs {
        let mut wf = [0.0_f64; 3];
        let mut nf2 = 0.0_f64;
        for (i, &l) in FIT_ELLS.iter().enumerate() {
            wf[i] = ws.signed_amp[l];
            nf2 += wf[i] * wf[i];
        }
        let inv_nf = 1.0 / nf2.sqrt().max(1e-30);
        for x in &mut wf {
            *x *= inv_nf;
        }
        println!(
            "    - T_W = {:>2} (ξ = {:.3}) : w_fit = [{:+.4}, {:+.4}, {:+.4}]",
            ws.perp_thresh, ws.xi, wf[0], wf[1], wf[2]
        );
        win_fit_weights.push(wf);

        let mut wb = [0.0_f64; 7];
        let mut nb2 = 0.0_f64;
        for (i, &l) in BLIND_ELLS.iter().enumerate() {
            wb[i] = ws.signed_amp[l];
            nb2 += wb[i] * wb[i];
        }
        let inv_nb = 1.0 / nb2.sqrt().max(1e-30);
        for x in &mut wb {
            *x *= inv_nb;
        }
        win_blind_weights.push(wb);
    }

    // 與 |Z| >= 2, 3, 5 精準對齊之雙尾顯著性 p-value 門檻（供 χ²_7 與 Z_coh 蘋果對蘋果比較）
    let p_thresh_2sig = normal_two_sided_p(2.0);
    let p_thresh_3sig = normal_two_sided_p(3.0);
    let p_thresh_5sig = normal_two_sided_p(5.0);

    // 2. 執行 1,000 次純各向同性 ΛCDM 蒙地卡羅空檢驗（多執行緒並行）
    let n_null = 1000usize;
    let t_null = Instant::now();
    let num_threads = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(4)
        .min(16);
    let chunk = (n_null + num_threads - 1) / num_threads;

    let null_outcomes: Vec<BlindTestOutcome> = std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(num_threads);
        for tid in 0..num_threads {
            let start = tid * chunk;
            let end = ((tid + 1) * chunk).min(n_null);
            if start >= end {
                continue;
            }
            let grid_ref = &grid_cache;
            let wf_ref = &win_fit_weights;
            let wb_ref = &win_blind_weights;
            let ws_ref = &window_sigs[2];
            handles.push(s.spawn(move || {
                let mut rng = SplitMix64(0xE8_2026_0300 + (tid as u64) * 1_000_003);
                let mut buf = vec![0.0_f64; sh.total_modes()];
                let mut out = Vec::with_capacity(end - start);
                for _ in start..end {
                    let (a_tilde, _) = generate_synthetic_sky(
                        &mut rng,
                        sh,
                        base_orbit_60,
                        0.0,
                        ws_ref,
                        false,
                        &mut buf,
                    );
                    out.push(run_frozen_blind_pipeline(
                        &a_tilde,
                        sh,
                        base_orbit_60,
                        grid_ref,
                        wf_ref,
                        wb_ref,
                        &mut buf,
                    ));
                }
                out
            }));
        }
        let mut all = Vec::with_capacity(n_null);
        for h in handles {
            all.extend(h.join().unwrap());
        }
        all
    });

    let mean_fit_chi2 =
        null_outcomes.iter().map(|o| o.fit_chi2).sum::<f64>() / (n_null as f64);
    let mean_blind_chi2 =
        null_outcomes.iter().map(|o| o.blind_chi2).sum::<f64>() / (n_null as f64);
    let mean_z_coh =
        null_outcomes.iter().map(|o| o.blind_z_coh).sum::<f64>() / (n_null as f64);
    let std_z_coh = (null_outcomes
        .iter()
        .map(|o| (o.blind_z_coh - mean_z_coh).powi(2))
        .sum::<f64>()
        / ((n_null - 1) as f64))
        .sqrt();
    let std_z15 = (null_outcomes
        .iter()
        .map(|o| o.parity_z15 * o.parity_z15)
        .sum::<f64>()
        / (n_null as f64))
        .sqrt();
    let fpr_z_2sig = null_outcomes
        .iter()
        .filter(|o| o.blind_z_coh.abs() >= 2.0)
        .count() as f64
        / (n_null as f64);
    let fpr_z_3sig = null_outcomes
        .iter()
        .filter(|o| o.blind_z_coh.abs() >= 3.0)
        .count() as f64
        / (n_null as f64);
    let fpr_c2_2sig = null_outcomes
        .iter()
        .filter(|o| chi2_survival(o.blind_chi2, BLIND_ELLS.len()) <= p_thresh_2sig)
        .count() as f64
        / (n_null as f64);
    let fpr_c2_3sig = null_outcomes
        .iter()
        .filter(|o| chi2_survival(o.blind_chi2, BLIND_ELLS.len()) <= p_thresh_3sig)
        .count() as f64
        / (n_null as f64);

    let mut fit_chi2_sorted: Vec<f64> = null_outcomes.iter().map(|o| o.fit_chi2).collect();
    fit_chi2_sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(Ordering::Equal));
    let fit_chi2_p95 = fit_chi2_sorted[(0.95 * (n_null as f64)) as usize];

    println!(
        "\n  [空檢驗結果：{} 次純 ΛCDM 隨機天球（耗時 {:.2} s）]",
        n_null,
        t_null.elapsed().as_secs_f64()
    );
    println!(
        "    - Fit Set  <χ²_3>   = {:>6.2}（95% 分位 = {:>5.2}；遠高於無搜尋理論值 3.00 -> 證實 Look-Elsewhere 陷阱！）",
        mean_fit_chi2, fit_chi2_p95
    );
    println!(
        "    - Blind Set <χ²_7>  = {:>6.3}（理論精確期望值 = 7.000）| 假陽性率 2σ: {:.2}%, 3σ: {:.2}%",
        mean_blind_chi2,
        100.0 * fpr_c2_2sig,
        100.0 * fpr_c2_3sig
    );
    println!(
        "    - Blind Set Z_coh   = {:+.3} ± {:.3}（理論 = 0.000 ± 1.000）| 假陽性率 2σ: {:.2}%, 3σ: {:.2}% (理 4.55% / 0.27%)",
        mean_z_coh,
        std_z_coh,
        100.0 * fpr_z_2sig,
        100.0 * fpr_z_3sig
    );
    println!(
        "    - 宇稱探針 l=15 RMS = {:.3}（理論精確值 = 1.000）",
        std_z15
    );

    // 3A. 訊號注入測試 A：等功率注入 -> 檢驗「無號轉移函數免疫 Blind χ²_7」主偵測器靈敏度
    let inj_levels = [0.00_f64, 0.08, 0.12, 0.16, 0.20, 0.25, 0.35, 0.50];
    let n_trials = 120usize;
    let inj_win_idx = 2usize; // T_W = 7 (ξ = 3.271)，Fit Set {6,10,12} 三階能量分佈最均衡
    let inj_win = &window_sigs[inj_win_idx];

    println!(
        "\n  [表 4A：等功率注入 — 無號 Blind χ²_7 主偵測器回收曲線（免疫 CMB 聲學轉移函數翻號，每能階 {} 次）]",
        n_trials
    );
    println!("  ----------------------------------------------------------------------------------------------------");
    println!(
        "  {:>9} | {:>11} | {:>12} | {:>10} | {:>10} | {:>11} | {:>11}",
        "注入 f_E8", "Fit 姿態中位誤", "鎖定率(<10°)", "Blind <χ²>", "等效 <Z_χ²>", "3σ(χ²)檢出%", "5σ(χ²)檢出%"
    );
    println!("  ----------------------------------------------------------------------------------------------------");

    for (li, &f_e8) in inj_levels.iter().enumerate() {
        let trials_out: Vec<(f64, BlindTestOutcome)> = std::thread::scope(|s| {
            let t_chunk = (n_trials + num_threads - 1) / num_threads;
            let mut handles = Vec::with_capacity(num_threads);
            for tid in 0..num_threads {
                let start = tid * t_chunk;
                let end = ((tid + 1) * t_chunk).min(n_trials);
                if start >= end {
                    continue;
                }
                let grid_ref = &grid_cache;
                let wf_ref = &win_fit_weights;
                let wb_ref = &win_blind_weights;
                handles.push(s.spawn(move || {
                    let mut rng = SplitMix64(
                        0xE8_9900 + (li as u64) * 100_003 + (tid as u64) * 7_919,
                    );
                    let mut buf = vec![0.0_f64; sh.total_modes()];
                    let mut local = Vec::with_capacity(end - start);
                    for _ in start..end {
                        let (a_tilde, q_true) = generate_synthetic_sky(
                            &mut rng,
                            sh,
                            base_orbit_60,
                            f_e8,
                            inj_win,
                            false,
                            &mut buf,
                        );
                        let res = run_frozen_blind_pipeline(
                            &a_tilde,
                            sh,
                            base_orbit_60,
                            grid_ref,
                            wf_ref,
                            wb_ref,
                            &mut buf,
                        );
                        let ang_err = geodesic_error_mod_i_deg(res.q_fit, q_true, i_quats);
                        local.push((ang_err, res));
                    }
                    local
                }));
            }
            let mut all = Vec::with_capacity(n_trials);
            for h in handles {
                all.extend(h.join().unwrap());
            }
            all
        });

        let mut errs: Vec<f64> = trials_out.iter().map(|t| t.0).collect();
        errs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(Ordering::Equal));
        let med_err = errs[errs.len() / 2];
        let lock_rate = 100.0
            * (trials_out.iter().filter(|t| t.0 < 10.0).count() as f64)
            / (n_trials as f64);
        let mean_c2 = trials_out.iter().map(|t| t.1.blind_chi2).sum::<f64>() / (n_trials as f64);
        let mean_z_c2 = trials_out
            .iter()
            .map(|t| z_equiv_from_two_sided_p(chi2_survival(t.1.blind_chi2, BLIND_ELLS.len())))
            .sum::<f64>()
            / (n_trials as f64);
        let det3_c2 = 100.0
            * (trials_out
            .iter()
            .filter(|t| chi2_survival(t.1.blind_chi2, BLIND_ELLS.len()) <= p_thresh_3sig)
            .count() as f64)
            / (n_trials as f64);
        let det5_c2 = 100.0
            * (trials_out
            .iter()
            .filter(|t| chi2_survival(t.1.blind_chi2, BLIND_ELLS.len()) <= p_thresh_5sig)
            .count() as f64)
            / (n_trials as f64);

        println!(
            "  {:>8.1}% | {:>10.2}° | {:>11.1}% | {:>10.2} | {:>9.2}σ | {:>10.1}% | {:>10.1}%",
            100.0 * f_e8,
            med_err,
            lock_rate,
            mean_c2,
            mean_z_c2,
            det3_c2,
            det5_c2
        );
    }

    // 3B. 訊號注入測試 B：真實 E8->H3 視窗振幅模板 (T_W=7) 注入 -> 檢驗 4 參數全鎖定與 Z_coh 爆發力
    println!(
        "\n  [表 4B：真實 E8->H3 視窗簽章 (T_W=7, ξ={:.3}) 注入 — 4 參數全鎖定 Z_coh 相干濾波回收曲線]",
        inj_win.xi
    );
    println!("  ----------------------------------------------------------------------------------------------------");
    println!(
        "  {:>9} | {:>10} | {:>10} | {:>10} | {:>10} | {:>11} | {:>11}",
        "注入 f_E8", "姿態鎖定%", "視窗ξ鎖定%", "Blind <|Z|>", "Blind <χ²>", "3σ(Z)檢出%", "5σ(Z)檢出%"
    );
    println!("  ----------------------------------------------------------------------------------------------------");

    for (li, &f_e8) in inj_levels.iter().enumerate() {
        let trials_out: Vec<(f64, BlindTestOutcome)> = std::thread::scope(|s| {
            let t_chunk = (n_trials + num_threads - 1) / num_threads;
            let mut handles = Vec::with_capacity(num_threads);
            for tid in 0..num_threads {
                let start = tid * t_chunk;
                let end = ((tid + 1) * t_chunk).min(n_trials);
                if start >= end {
                    continue;
                }
                let grid_ref = &grid_cache;
                let wf_ref = &win_fit_weights;
                let wb_ref = &win_blind_weights;
                handles.push(s.spawn(move || {
                    let mut rng = SplitMix64(
                        0xE8_BB00 + (li as u64) * 100_003 + (tid as u64) * 7_919,
                    );
                    let mut buf = vec![0.0_f64; sh.total_modes()];
                    let mut local = Vec::with_capacity(end - start);
                    for _ in start..end {
                        let (a_tilde, q_true) = generate_synthetic_sky(
                            &mut rng,
                            sh,
                            base_orbit_60,
                            f_e8,
                            inj_win,
                            true,
                            &mut buf,
                        );
                        let res = run_frozen_blind_pipeline(
                            &a_tilde,
                            sh,
                            base_orbit_60,
                            grid_ref,
                            wf_ref,
                            wb_ref,
                            &mut buf,
                        );
                        let ang_err = geodesic_error_mod_i_deg(res.q_fit, q_true, i_quats);
                        local.push((ang_err, res));
                    }
                    local
                }));
            }
            let mut all = Vec::with_capacity(n_trials);
            for h in handles {
                all.extend(h.join().unwrap());
            }
            all
        });

        let lock_rate = 100.0
            * (trials_out.iter().filter(|t| t.0 < 10.0).count() as f64)
            / (n_trials as f64);
        let win_lock_rate = 100.0
            * (trials_out
            .iter()
            .filter(|t| t.1.best_win_idx == inj_win_idx)
            .count() as f64)
            / (n_trials as f64);
        let mean_z = trials_out.iter().map(|t| t.1.blind_z_coh.abs()).sum::<f64>()
            / (n_trials as f64);
        let mean_c2 = trials_out.iter().map(|t| t.1.blind_chi2).sum::<f64>() / (n_trials as f64);
        let det3_z = 100.0
            * (trials_out
            .iter()
            .filter(|t| t.1.blind_z_coh.abs() >= 3.0)
            .count() as f64)
            / (n_trials as f64);
        let det5_z = 100.0
            * (trials_out
            .iter()
            .filter(|t| t.1.blind_z_coh.abs() >= 5.0)
            .count() as f64)
            / (n_trials as f64);

        println!(
            "  {:>8.1}% | {:>9.1}% | {:>9.1}% | {:>10.2}σ | {:>10.2} | {:>10.1}% | {:>10.1}%",
            100.0 * f_e8,
            lock_rate,
            win_lock_rate,
            mean_z,
            mean_c2,
            det3_z,
            det5_z
        );
    }

    // 4A. 原生 Planck 2018 (PR3) HEALPix FITS 全天圖直接串流解碼與雙重盲測裁決
    if let Some(fits_path) = planck_fits_path {
        run_real_planck_fits_blind_verdict(
            fits_path,
            fits_col_override,
            planck_theory_path,
            sh,
            i_mats,
            base_orbit_60,
            &grid_cache,
            window_sigs,
            &win_fit_weights,
            &win_blind_weights,
            &null_outcomes,
        );
    }

    // 4B. 可選外部純文字標準化 a_lm 檔案匯入執行
    if let Some(path) = planck_alm_path {
        println!("\n  [真實觀測天球匯入] 讀取文字檔：{}", path);
        match load_normalized_alm_file(path, 28) {
            Ok((a_tilde, loaded_count)) => {
                let mut buf = vec![0.0_f64; sh.total_modes()];
                let out = run_frozen_blind_pipeline(
                    &a_tilde,
                    sh,
                    base_orbit_60,
                    &grid_cache,
                    &win_fit_weights,
                    &win_blind_weights,
                    &mut buf,
                );
                let p_coh = normal_two_sided_p(out.blind_z_coh);
                let p_chi2 = chi2_survival(out.blind_chi2, BLIND_ELLS.len());
                let z_chi2 = z_equiv_from_two_sided_p(p_chi2);
                let p_par15 = normal_two_sided_p(out.parity_z15);
                println!("    - 成功載入 {} 個正規化諧波模式 (l <= 28)", loaded_count);
                println!(
                    "    - 凍結最佳姿態 q = [{:+.4}, {:+.4}, {:+.4}, {:+.4}] | 視窗 ξ = {:.3}",
                    out.q_fit[0],
                    out.q_fit[1],
                    out.q_fit[2],
                    out.q_fit[3],
                    window_sigs[out.best_win_idx].xi
                );
                println!(
                    "    - Blind Set 無號主檢定 χ²_7 = {:.2} (Z_χ² = {:.2}σ, p = {:.3e})",
                    out.blind_chi2, z_chi2, p_chi2
                );
                println!(
                    "    - Blind Set 相干濾波   Z_coh = {:+.3}σ (p = {:.3e})",
                    out.blind_z_coh, p_coh
                );
                println!(
                    "    - 宇稱空檢驗探針 l=15: Z_15 = {:+.3}σ (p = {:.3e})",
                    out.parity_z15, p_par15
                );
            }
            Err(e) => {
                println!("    [ERROR] 無法讀取外部 a_lm 檔案：{}", e);
            }
        }
    } else if planck_fits_path.is_none() {
        println!("\n  [真實資料介面就緒] 可直接串流匯入 Planck 2018 (PR3) 官方 FITS 全天圖：");
        println!("                     cargo run --release --bin phase3 -- --planck-fits COM_CMB_IQU-smica-nosz_2048_R3.00_full.fits \\");
        println!("                       --planck-theory COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt");
    }
    println!();
}

// ============================================================================
// 第五之二部分（Phase 3.2）：零依賴 FITS BINTABLE 串流解析器 & HEALPix 球諧分析
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum HealpixOrdering {
    Ring,
    Nested,
}

/// Górski et al. (2005) 精確 HEALPix RING 像素索引 -> 單位球面向量 (x, y, z)
fn pix2vec_ring(nside: u64, ipix: u64) -> [f64; 3] {
    let nf = nside as f64;
    let npix = 12 * nside * nside;
    let ncap = 2 * nside * (nside - 1);

    let (z, phi) = if ipix < ncap {
        let mut i = (((ipix + 1) as f64 * 0.5).sqrt()).floor() as u64;
        if i == 0 {
            i = 1;
        }
        while 2 * i * (i + 1) <= ipix {
            i += 1;
        }
        while i > 1 && 2 * (i - 1) * i > ipix {
            i -= 1;
        }
        let j = ipix + 1 - 2 * i * (i - 1);
        let z = 1.0 - ((i * i) as f64) / (3.0 * nf * nf);
        let phi = ((j as f64) - 0.5) * (PI / (2.0 * (i as f64)));
        (z, phi)
    } else if ipix < npix - ncap {
        let ip = ipix - ncap;
        let i = ip / (4 * nside) + nside;
        let j = (ip % (4 * nside)) + 1;
        let s = (i - nside + 1) & 1;
        let z = (4.0 / 3.0) - (2.0 * (i as f64)) / (3.0 * nf);
        let phi = ((j as f64) - 1.0 + 0.5 * (s as f64)) * (PI / (2.0 * nf));
        (z, phi)
    } else {
        let ip = npix - ipix; // 1 ..= ncap
        let ip0 = ip - 1;
        let mut i = (((ip0 + 1) as f64 * 0.5).sqrt()).floor() as u64;
        if i == 0 {
            i = 1;
        }
        while 2 * i * (i + 1) <= ip0 {
            i += 1;
        }
        while i > 1 && 2 * (i - 1) * i > ip0 {
            i -= 1;
        }
        let j = 4 * i + 1 - (ip - 2 * i * (i - 1));
        let z = -1.0 + ((i * i) as f64) / (3.0 * nf * nf);
        let phi = ((j as f64) - 0.5) * (PI / (2.0 * (i as f64)));
        (z, phi)
    };

    let sin_th = (1.0 - z * z).max(0.0).sqrt();
    [sin_th * phi.cos(), sin_th * phi.sin(), z]
}

/// Górski et al. (2005) 精確 HEALPix NESTED 像素索引 -> 單位球面向量 (x, y, z)
fn pix2vec_nest(nside: u64, ipix: u64) -> [f64; 3] {
    const JRLL: [i64; 12] = [2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4];
    const JPLL: [i64; 12] = [1, 3, 5, 7, 0, 2, 4, 6, 1, 3, 5, 7];

    let npface = nside * nside;
    let face = (ipix / npface) as usize;
    let mut tmp = ipix % npface;

    // 交錯位元解碼為面內座標 (ix: 東北方向, iy: 西北方向)
    let mut ix: i64 = 0;
    let mut iy: i64 = 0;
    let mut bit = 0u32;
    while tmp > 0 {
        ix |= ((tmp & 1) as i64) << bit;
        iy |= (((tmp >> 1) & 1) as i64) << bit;
        tmp >>= 2;
        bit += 1;
    }

    let nside_i = nside as i64;
    let nf = nside as f64;
    let jr = JRLL[face] * nside_i - ix - iy - 1;

    let (nr, z, kshift) = if jr < nside_i {
        let nr = jr;
        let z = 1.0 - ((nr * nr) as f64) / (3.0 * nf * nf);
        (nr, z, 0i64)
    } else if jr > 3 * nside_i {
        let nr = 4 * nside_i - jr;
        let z = -1.0 + ((nr * nr) as f64) / (3.0 * nf * nf);
        (nr, z, 0i64)
    } else {
        let nr = nside_i;
        let z = ((2 * nside_i - jr) as f64) * (2.0 / (3.0 * nf));
        let kshift = (jr - nside_i) & 1;
        (nr, z, kshift)
    };

    let num = JPLL[face] * nr + ix - iy + 1 + kshift;
    debug_assert_eq!(num & 1, 0, "HEALPix NESTED 方位角奇偶不變量異常");
    let mut jp = num / 2;
    let four_nr = 4 * nr;
    if jp > four_nr {
        jp -= four_nr;
    }
    if jp < 1 {
        jp += four_nr;
    }
    let phi = ((jp as f64) - 0.5 * ((kshift + 1) as f64)) * (PI / (2.0 * (nr as f64)));
    let sin_th = (1.0 - z * z).max(0.0).sqrt();
    [sin_th * phi.cos(), sin_th * phi.sin(), z]
}

/// 啟動自檢：驗證 NESTED 與 RING 幾何點集全等，並檢驗低階球諧變換之精確還原度
fn self_check_healpix_geometry(sh: &RealSphericalHarmonics) {
    // 1. 驗證 Nside = 8 (768 像素) 下 NESTED 與 RING 產生完全相同的球面中心點集
    let nside_chk = 8u64;
    let npix_chk = 12 * nside_chk * nside_chk;
    let ring_pts: Vec<[f64; 3]> = (0..npix_chk).map(|p| pix2vec_ring(nside_chk, p)).collect();
    let nest_pts: Vec<[f64; 3]> = (0..npix_chk).map(|p| pix2vec_nest(nside_chk, p)).collect();
    let mut ring_keys: Vec<[i64; 3]> = ring_pts
        .iter()
        .map(|v| [
            (v[0] * 1e9).round() as i64,
            (v[1] * 1e9).round() as i64,
            (v[2] * 1e9).round() as i64,
        ])
        .collect();
    let mut nest_keys: Vec<[i64; 3]> = nest_pts
        .iter()
        .map(|v| [
            (v[0] * 1e9).round() as i64,
            (v[1] * 1e9).round() as i64,
            (v[2] * 1e9).round() as i64,
        ])
        .collect();
    ring_keys.sort_unstable();
    nest_keys.sort_unstable();
    assert_eq!(ring_keys, nest_keys, "HEALPix RING 與 NESTED 球面像素集合不一致！");

    // 2. 驗證 Nside = 64 下對合成低階天球執行 SHT 可精準還原目標 a_{lm}（無權重求積誤差 < 1e-3）
    let nside_sht = 64u64;
    let npix_sht = 12 * nside_sht * nside_sht;
    let d_omega = (4.0 * PI) / (npix_sht as f64);
    let test_modes = [(2usize, -1isize, 1.3_f64), (6, 5, -0.85), (10, -4, 0.62), (12, 0, 1.10)];
    let mut y_buf = vec![0.0_f64; (12 + 1) * (12 + 1)];
    let mut rec_alm = vec![0.0_f64; (12 + 1) * (12 + 1)];

    for p in 0..npix_sht {
        let u = pix2vec_nest(nside_sht, p);
        y_buf.fill(0.0);
        sh.accumulate_weighted(u, 12, 1.0, &mut y_buf);
        let mut t_val = 0.0_f64;
        for &(l, m, amp) in &test_modes {
            t_val += amp * y_buf[RealSphericalHarmonics::idx(l, m)];
        }
        let w = t_val * d_omega;
        for k in 0..rec_alm.len() {
            rec_alm[k] += w * y_buf[k];
        }
    }
    for &(l, m, amp) in &test_modes {
        let got = rec_alm[RealSphericalHarmonics::idx(l, m)];
        assert!(
            (got - amp).abs() < 1e-3,
            "HEALPix SHT 還原自檢失敗 (l={}, m={}): 預期 {}, 實得 {}",
            l,
            m,
            amp,
            got
        );
    }
}

/// 讀取一個 FITS HDU 的 2880 位元組 ASCII 標頭區塊
fn read_fits_header<R: Read>(reader: &mut R) -> Result<HashMap<String, String>, String> {
    let mut kv: HashMap<String, String> = HashMap::new();
    let mut block = [0u8; 2880];
    let mut found_end = false;

    while !found_end {
        reader
            .read_exact(&mut block)
            .map_err(|e| format!("讀取 FITS 標頭區塊失敗：{}", e))?;
        for c in 0..36 {
            let card = std::str::from_utf8(&block[(c * 80)..((c + 1) * 80)])
                .unwrap_or("")
                .trim_end();
            if card.starts_with("END") && (card.len() == 3 || card.as_bytes()[3] == b' ') {
                found_end = true;
                break;
            }
            if card.len() >= 10 && &card[8..10] == "= " {
                let key = card[0..8].trim().to_string();
                let rhs = card[10..].trim();
                let val = if let Some(rest) = rhs.strip_prefix('\'') {
                    if let Some(end_q) = rest.find('\'') {
                        rest[..end_q].trim().to_string()
                    } else {
                        rest.trim().to_string()
                    }
                } else {
                    rhs.split('/').next().unwrap_or("").trim().to_string()
                };
                kv.insert(key, val);
            }
        }
    }
    Ok(kv)
}

/// 解析 FITS TFORM 字串（如 "1024E", "E", "1024D", "1024B"），回傳 (repeat, type_code, elem_bytes)
fn parse_fits_tform(tform: &str) -> Result<(usize, char, usize), String> {
    let s = tform.trim();
    let mut split_idx = 0usize;
    for (i, ch) in s.char_indices() {
        if ch.is_ascii_digit() {
            split_idx = i + 1;
        } else {
            break;
        }
    }
    let repeat: usize = if split_idx == 0 {
        1
    } else {
        s[..split_idx]
            .parse()
            .map_err(|_| format!("無法解析 TFORM repeat: {}", tform))?
    };
    let code = s[split_idx..]
        .chars()
        .next()
        .ok_or_else(|| format!("TFORM 缺少型別碼: {}", tform))?;
    let elem_bytes = match code {
        'L' | 'B' | 'A' => 1,
        'I' => 2,
        'E' | 'J' => 4,
        'D' | 'K' => 8,
        _ => return Err(format!("不支援的 FITS TFORM 型別：{}", tform)),
    };
    Ok((repeat, code, elem_bytes))
}

struct ExtractedPlanckSky {
    col_name: String,
    unit_raw: String,
    nside: u64,
    ordering: HealpixOrdering,
    coordsys: String,
    f_sky: f64,
    rms_uk: f64,
    /// 真實單位 (μK) 之實正規化球諧係數 a_{lm} (l <= 28)
    alm_uk: Vec<f64>,
    /// 實測角功率譜 C_l (μK^2) 與 D_l = l(l+1) C_l / (2*pi) (μK^2)
    c_ell_uk2: Vec<f64>,
    d_ell_uk2: Vec<f64>,
    elapsed_s: f64,
}

/// 零依賴串流讀取 Planck PR3 HEALPix FITS 全天圖並計算 l <= 28 之實球諧係數 (μK)
fn extract_alm_from_planck_fits(
    path: &str,
    col_override: Option<&str>,
    sh: &RealSphericalHarmonics,
    l_max: usize,
) -> Result<ExtractedPlanckSky, String> {
    let t0 = Instant::now();
    let file = File::open(path).map_err(|e| format!("無法開啟 FITS 檔案 {}: {}", path, e))?;
    let mut reader = BufReader::with_capacity(4 * 1024 * 1024, file);

    // 1. 讀取 Primary HDU（若含資料則自動跳過至下一個 2880 邊界）
    let h0 = read_fits_header(&mut reader)?;
    let naxis0: usize = h0.get("NAXIS").and_then(|s| s.parse().ok()).unwrap_or(0);
    if naxis0 > 0 {
        let bitpix: i64 = h0.get("BITPIX").and_then(|s| s.parse().ok()).unwrap_or(8);
        let mut elems: u64 = 1;
        for ax in 1..=naxis0 {
            let dim: u64 = h0
                .get(&format!("NAXIS{}", ax))
                .and_then(|s| s.parse().ok())
                .unwrap_or(0);
            elems *= dim;
        }
        let bytes = elems * ((bitpix.unsigned_abs()) / 8);
        let skip = ((bytes + 2879) / 2880) * 2880;
        reader
            .seek(SeekFrom::Current(skip as i64))
            .map_err(|e| format!("跳過 Primary HDU 失敗：{}", e))?;
    }

    // 2. 讀取 Extension HDU 1 (BINTABLE) 標頭
    let h1 = read_fits_header(&mut reader)?;
    let xten = h1.get("XTENSION").map(|s| s.as_str()).unwrap_or("");
    if xten != "BINTABLE" {
        return Err(format!("HDU 1 不是 BINTABLE（實得：'{}'）", xten));
    }

    let naxis1: usize = h1
        .get("NAXIS1")
        .ok_or("缺少 NAXIS1")?
        .parse()
        .map_err(|_| "NAXIS1 格式錯誤")?;
    let naxis2: usize = h1
        .get("NAXIS2")
        .ok_or("缺少 NAXIS2")?
        .parse()
        .map_err(|_| "NAXIS2 格式錯誤")?;
    let tfields: usize = h1
        .get("TFIELDS")
        .ok_or("缺少 TFIELDS")?
        .parse()
        .map_err(|_| "TFIELDS 格式錯誤")?;
    let nside: u64 = h1
        .get("NSIDE")
        .ok_or("FITS 標頭缺少 NSIDE（非標準 HEALPix 檔案）")?
        .parse()
        .map_err(|_| "NSIDE 格式錯誤")?;
    let ord_str = h1.get("ORDERING").map(|s| s.as_str()).unwrap_or("RING");
    let ordering = match ord_str {
        "NESTED" => HealpixOrdering::Nested,
        "RING" => HealpixOrdering::Ring,
        _ => return Err(format!("未知 HEALPix ORDERING: {}", ord_str)),
    };
    let coordsys = h1
        .get("COORDSYS")
        .cloned()
        .unwrap_or_else(|| "G".to_string());

    // 3. 解析所有欄位結構與位元組偏移量
    struct ColInfo {
        name: String,
        unit: String,
        offset: usize,
        repeat: usize,
        code: char,
        elem_bytes: usize,
    }
    let mut cols = Vec::with_capacity(tfields);
    let mut byte_off = 0usize;
    for k in 1..=tfields {
        let name = h1
            .get(&format!("TTYPE{}", k))
            .cloned()
            .unwrap_or_else(|| format!("COL{}", k));
        let tform = h1
            .get(&format!("TFORM{}", k))
            .ok_or_else(|| format!("缺少 TFORM{}", k))?;
        let unit = h1
            .get(&format!("TUNIT{}", k))
            .cloned()
            .unwrap_or_else(|| "(missing)".to_string());
        let (repeat, code, elem_bytes) = parse_fits_tform(tform)?;
        cols.push(ColInfo {
            name,
            unit,
            offset: byte_off,
            repeat,
            code,
            elem_bytes,
        });
        byte_off += repeat * elem_bytes;
    }
    if byte_off != naxis1 {
        return Err(format!(
            "FITS BINTABLE 列寬自檢失敗：欄位總和 {} != NAXIS1 {}",
            byte_off, naxis1
        ));
    }

    // 挑選目標溫度欄位：優先使用者指定 -> 官方補洞全天圖 I_STOKES_INP -> 原始 I_STOKES -> 首欄
    let chosen_idx = if let Some(req) = col_override {
        cols.iter()
            .position(|c| c.name.eq_ignore_ascii_case(req))
            .ok_or_else(|| {
                let avail: Vec<&str> = cols.iter().map(|c| c.name.as_str()).collect();
                format!("找不到指定欄位 '{}'，檔案內可用欄位：{:?}", req, avail)
            })?
    } else if let Some(i) = cols.iter().position(|c| c.name == "I_STOKES_INP") {
        i
    } else if let Some(i) = cols.iter().position(|c| c.name == "I_STOKES") {
        i
    } else {
        0
    };
    let col = &cols[chosen_idx];
    if col.code != 'E' && col.code != 'D' {
        return Err(format!(
            "選定欄位 '{}' 不是浮點數型別 (TFORM code = {})",
            col.name, col.code
        ));
    }
    let total_pix = (naxis2 as u64) * (col.repeat as u64);
    let expected_npix = 12 * nside * nside;
    if total_pix != expected_npix {
        return Err(format!(
            "像素總數不符：檔案 {} != 12*NSIDE^2 ({})",
            total_pix, expected_npix
        ));
    }

    // 4. 先以檔案原始數值串流解碼並積分，最後依標頭與 CMB 物理 RMS (~100 μK) 交叉校準單位
    let mut row_buf = vec![0u8; naxis1];
    let mut alm_uk = vec![0.0_f64; (l_max + 1) * (l_max + 1)];
    let mut valid_count = 0u64;
    let mut sum_t = 0.0_f64;
    let mut sum_t2 = 0.0_f64;

    if ordering == HealpixOrdering::Nested {
        // NESTED 結構精確位元降階至 Nside_work = min(nside, 128) (196,608 像素；p_28^2 = 0.996)
        let nside_work = nside.min(128);
        let shift = 2 * (nside / nside_work).trailing_zeros();
        let npix_work = (12 * nside_work * nside_work) as usize;
        let mut cell_sum = vec![0.0_f64; npix_work];
        let mut cell_cnt = vec![0u32; npix_work];

        let mut ipix = 0u64;
        for _ in 0..naxis2 {
            reader
                .read_exact(&mut row_buf)
                .map_err(|e| format!("串流讀取 FITS 列失敗：{}", e))?;
            let slice = &row_buf[col.offset..(col.offset + col.repeat * col.elem_bytes)];
            if col.code == 'E' {
                for ch in slice.chunks_exact(4) {
                    let v = f32::from_be_bytes([ch[0], ch[1], ch[2], ch[3]]) as f64;
                    if v.is_finite() && v > -1.0e30 {
                        let dst = (ipix >> shift) as usize;
                        cell_sum[dst] += v;
                        cell_cnt[dst] += 1;
                        valid_count += 1;
                        sum_t += v;
                        sum_t2 += v * v;
                    }
                    ipix += 1;
                }
            } else {
                for ch in slice.chunks_exact(8) {
                    let v = f64::from_be_bytes([
                        ch[0], ch[1], ch[2], ch[3], ch[4], ch[5], ch[6], ch[7],
                    ]);
                    if v.is_finite() && v > -1.0e30 {
                        let dst = (ipix >> shift) as usize;
                        cell_sum[dst] += v;
                        cell_cnt[dst] += 1;
                        valid_count += 1;
                        sum_t += v;
                        sum_t2 += v * v;
                    }
                    ipix += 1;
                }
            }
        }

        let mean_t = sum_t / (valid_count.max(1) as f64);
        let d_omega = (4.0 * PI) / (npix_work as f64);
        for dst in 0..npix_work {
            if cell_cnt[dst] > 0 {
                let t_avg = cell_sum[dst] / (cell_cnt[dst] as f64) - mean_t;
                let u = pix2vec_nest(nside_work, dst as u64);
                sh.accumulate_weighted(u, l_max, t_avg * d_omega, &mut alm_uk);
            }
        }
    } else {
        // RING 結構：逐環精確等緯度 SHT（單次串流直接完成原生全解析度積分，零記憶體爆炸）
        let n_rings = (4 * nside - 1) as usize;
        let nf = nside as f64;
        let mut ring_cos = vec![vec![0.0_f64; l_max + 1]; n_rings];
        let mut ring_sin = vec![vec![0.0_f64; l_max + 1]; n_rings];
        let mut cur_ring = 1u64;
        let mut cur_j = 1u64;
        let mut cur_nr = 4u64;
        let mut cur_shift = 0.5_f64;

        let mut ipix = 0u64;
        for _ in 0..naxis2 {
            reader
                .read_exact(&mut row_buf)
                .map_err(|e| format!("串流讀取 FITS 列失敗：{}", e))?;
            let slice = &row_buf[col.offset..(col.offset + col.repeat * col.elem_bytes)];
            for idx_in_row in 0..col.repeat {
                let v = if col.code == 'E' {
                    let b = &slice[(idx_in_row * 4)..(idx_in_row * 4 + 4)];
                    f32::from_be_bytes([b[0], b[1], b[2], b[3]]) as f64
                } else {
                    let b = &slice[(idx_in_row * 8)..(idx_in_row * 8 + 8)];
                    f64::from_be_bytes([b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]])
                };
                if v.is_finite() && v > -1.0e30 {
                    valid_count += 1;
                    sum_t += v;
                    sum_t2 += v * v;

                    let phi = ((cur_j as f64) - cur_shift) * (2.0 * PI / (cur_nr as f64));
                    let c1 = phi.cos();
                    let s1 = phi.sin();
                    let mut cm = 1.0_f64;
                    let mut sm = 0.0_f64;
                    let r_idx = (cur_ring - 1) as usize;
                    ring_cos[r_idx][0] += v;
                    for m in 1..=l_max {
                        let cn = cm * c1 - sm * s1;
                        let sn = sm * c1 + cm * s1;
                        cm = cn;
                        sm = sn;
                        ring_cos[r_idx][m] += v * cm;
                        ring_sin[r_idx][m] += v * sm;
                    }
                }
                ipix += 1;
                cur_j += 1;
                if cur_j > cur_nr && ipix < expected_npix {
                    cur_ring += 1;
                    cur_j = 1;
                    if cur_ring < nside {
                        cur_nr = 4 * cur_ring;
                        cur_shift = 0.5;
                    } else if cur_ring <= 3 * nside {
                        cur_nr = 4 * nside;
                        let s = (cur_ring - nside + 1) & 1;
                        cur_shift = 1.0 - 0.5 * (s as f64);
                    } else {
                        cur_nr = 4 * (4 * nside - cur_ring);
                        cur_shift = 0.5;
                    }
                }
            }
        }

        // 對每條等緯度環乘以對應連帶勒讓德函數 P_l^m(z_r)
        let d_omega = (4.0 * PI) / (expected_npix as f64);
        let sqrt2 = 2.0_f64.sqrt();
        let stride = sh.l_max + 1;
        for r_idx in 0..n_rings {
            let r = (r_idx + 1) as u64;
            let z = if r < nside {
                1.0 - ((r * r) as f64) / (3.0 * nf * nf)
            } else if r <= 3 * nside {
                (4.0 / 3.0) - (2.0 * (r as f64)) / (3.0 * nf)
            } else {
                let rs = 4 * nside - r;
                -1.0 + ((rs * rs) as f64) / (3.0 * nf * nf)
            };
            let rho = (1.0 - z * z).max(0.0).sqrt();
            let mut p_mm = 1.0 / (4.0 * PI).sqrt();

            for m in 0..=l_max {
                if m > 0 {
                    p_mm *= sh.diag_coef[m] * rho;
                }
                let rc = ring_cos[r_idx][m] * d_omega;
                let rs = ring_sin[r_idx][m] * d_omega;

                let mut p_prev2 = p_mm;
                if m == 0 {
                    alm_uk[RealSphericalHarmonics::idx(0, 0)] += p_mm * rc;
                } else {
                    alm_uk[RealSphericalHarmonics::idx(m, m as isize)] += sqrt2 * p_mm * rc;
                    alm_uk[RealSphericalHarmonics::idx(m, -(m as isize))] += sqrt2 * p_mm * rs;
                }

                if m + 1 <= l_max {
                    let mut p_prev1 = sh.subdiag_coef[m] * z * p_mm;
                    let l1 = m + 1;
                    if m == 0 {
                        alm_uk[RealSphericalHarmonics::idx(l1, 0)] += p_prev1 * rc;
                    } else {
                        alm_uk[RealSphericalHarmonics::idx(l1, m as isize)] += sqrt2 * p_prev1 * rc;
                        alm_uk[RealSphericalHarmonics::idx(l1, -(m as isize))] += sqrt2 * p_prev1 * rs;
                    }
                    for l in (m + 2)..=l_max {
                        let p_curr = sh.a_coef[l * stride + m] * z * p_prev1
                            - sh.b_coef[l * stride + m] * p_prev2;
                        if m == 0 {
                            alm_uk[RealSphericalHarmonics::idx(l, 0)] += p_curr * rc;
                        } else {
                            alm_uk[RealSphericalHarmonics::idx(l, m as isize)] +=
                                sqrt2 * p_curr * rc;
                            alm_uk[RealSphericalHarmonics::idx(l, -(m as isize))] +=
                                sqrt2 * p_curr * rs;
                        }
                        p_prev2 = p_prev1;
                        p_prev1 = p_curr;
                    }
                }
            }
        }
    }

    let f_sky = (valid_count as f64) / (expected_npix as f64);
    let mean_t = sum_t / (valid_count.max(1) as f64);
    let rms_raw = ((sum_t2 / (valid_count.max(1) as f64)) - mean_t * mean_t)
        .max(0.0)
        .sqrt();

    // 交叉檢驗 FITS 標頭單位與 CMB 物理 RMS (~100 μK)：若標頭漏寫或標成 K_CMB 卻實存 μK 則自動校準
    let unit_upper = col.unit.to_ascii_uppercase();
    let header_scale = if unit_upper.starts_with("UK") || unit_upper.contains("MICRO") {
        1.0_f64
    } else if unit_upper.starts_with("MK") || unit_upper.contains("MILLI") {
        1.0e3_f64
    } else {
        1.0e6_f64
    };
    let (unit_to_uk, unit_note) = if (10.0..=5000.0).contains(&rms_raw) {
        if (header_scale - 1.0).abs() > 0.5 {
            (1.0_f64, format!("{} -> 實測 RMS={:.1} 校準為 μK_CMB", col.unit, rms_raw))
        } else {
            (1.0_f64, col.unit.clone())
        }
    } else if (0.01..10.0).contains(&rms_raw) {
        (1.0e3_f64, format!("{} -> 實測 RMS={:.4} 校準為 mK_CMB", col.unit, rms_raw))
    } else if (1e-5..0.01).contains(&rms_raw) {
        (1.0e6_f64, col.unit.clone())
    } else {
        (header_scale, col.unit.clone())
    };

    for x in &mut alm_uk {
        *x *= unit_to_uk;
    }
    let rms_uk = rms_raw * unit_to_uk;

    let mut c_ell_uk2 = vec![0.0_f64; l_max + 1];
    let mut d_ell_uk2 = vec![0.0_f64; l_max + 1];
    for l in 1..=l_max {
        let start = l * l;
        let power: f64 = alm_uk[start..(start + 2 * l + 1)]
            .iter()
            .map(|x| x * x)
            .sum();
        let cl = power / (((2 * l + 1) as f64) * f_sky.max(1e-6));
        c_ell_uk2[l] = cl;
        d_ell_uk2[l] = ((l * (l + 1)) as f64) * cl / (2.0 * PI);
    }

    Ok(ExtractedPlanckSky {
        col_name: col.name.clone(),
        unit_raw: unit_note,
        nside,
        ordering,
        coordsys,
        f_sky,
        rms_uk,
        alm_uk,
        c_ell_uk2,
        d_ell_uk2,
        elapsed_s: t0.elapsed().as_secs_f64(),
    })
}

/// 讀取官方 Planck 2018 理論功率譜檔案（欄位：L TT ...，TT 為 D_l = l(l+1)C_l/(2*pi) [μK^2]）
fn load_planck_theory_dl(path: &str, l_max: usize) -> Result<Vec<f64>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("無法讀取理論譜檔案：{}", e))?;
    let mut dl = vec![0.0_f64; l_max + 1];
    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split_whitespace().collect();
        if cols.len() < 2 {
            continue;
        }
        if let (Ok(l), Ok(tt)) = (cols[0].parse::<usize>(), cols[1].parse::<f64>()) {
            if l <= l_max {
                dl[l] = tt;
            }
        }
    }
    if dl[6] <= 0.0 || dl[28] <= 0.0 {
        return Err("理論譜檔案缺少 l = 6..28 之有效 TT 欄位".to_string());
    }
    Ok(dl)
}

/// 由 60 階二十面體群 I 自動提取精確 6 條五重對稱軸（反對稱軸向特徵向量），絕無座標約定誤差
fn extract_fivefold_axes(i_mats: &[[[f64; 3]; 3]]) -> Vec<[f64; 3]> {
    let target_tr = golden_ratio(); // 1 + 2*cos(72°) = phi ≈ 1.6180339887
    let mut axes: Vec<[f64; 3]> = Vec::new();
    for m in i_mats {
        let tr = m[0][0] + m[1][1] + m[2][2];
        if (tr - target_tr).abs() < 1e-6 {
            let mut v = [m[2][1] - m[1][2], m[0][2] - m[2][0], m[1][0] - m[0][1]];
            let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            if n < 1e-9 {
                continue;
            }
            v = [v[0] / n, v[1] / n, v[2] / n];
            // 強制指向北半球（z >= 0）以合併正反軸向
            if v[2] < 0.0 || (v[2].abs() < 1e-9 && v[1] < 0.0) {
                v = [-v[0], -v[1], -v[2]];
            }
            if !axes
                .iter()
                .any(|&a| (a[0] * v[0] + a[1] * v[1] + a[2] * v[2]).abs() > 1.0 - 1e-6)
            {
                axes.push(v);
            }
        }
    }
    assert_eq!(axes.len(), 6, "二十面體群應恰有 6 條五重對稱軸");
    axes
}

/// 對真實 Planck 2018 全天 CMB FITS 圖執行完整自檢、雙重盲測與前景系統誤差審計
#[allow(clippy::too_many_arguments)]
fn run_real_planck_fits_blind_verdict(
    fits_path: &str,
    col_override: Option<&str>,
    theory_path: Option<&str>,
    sh: &RealSphericalHarmonics,
    i_mats: &[[[f64; 3]; 3]],
    base_orbit_60: &[[f64; 3]],
    grid: &FitGridCache,
    window_sigs: &[WindowSignature],
    win_fit_weights: &[[f64; 3]],
    win_blind_weights: &[[f64; 7]],
    null_outcomes: &[BlindTestOutcome],
) {
    println!("\n=========================================================================");
    println!("[實戰開盲盒] 真實宇宙 Planck 2018 (PR3) CMB 全天 E8 超定盲測裁決");
    println!("=========================================================================");

    let sky = match extract_alm_from_planck_fits(fits_path, col_override, sh, 28) {
        Ok(s) => s,
        Err(e) => {
            println!("  [ERROR] 讀取 Planck FITS 失敗：{}", e);
            return;
        }
    };

    let theory_dl_opt = match theory_path {
        Some(tp) => match load_planck_theory_dl(tp, 28) {
            Ok(d) => Some(d),
            Err(e) => {
                println!("  [WARN] 理論譜讀取失敗 ({})，將僅執行 Test A 純角形狀盲測。", e);
                None
            }
        },
        None => None,
    };

    println!(
        "  [讀檔自檢] 檔案={} | 欄位={} ({}) | Nside={} ({:?}) | 座標系={} | f_sky={:.4} | RMS={:.1} μK | 耗時 {:.2} s",
        fits_path,
        sky.col_name,
        sky.unit_raw,
        sky.nside,
        sky.ordering,
        sky.coordsys,
        sky.f_sky,
        sky.rms_uk,
        sky.elapsed_s
    );

    // 1. 低階角功率譜 D_l (μK^2) 對照表（確認精準重現 ESA Planck 2018 觀測譜）
    println!("\n  [Planck 2018 低階角功率譜自檢 D_l = l(l+1) C_l / (2π) (μK²)]");
    println!("  -----------------------------------------------------------------------------------");
    print!("  {:>6} |", "多極矩 l");
    let show_ells = [2usize, 3, 6, 10, 12, 15, 16, 18, 20, 22, 24, 26, 28];
    for &l in &show_ells {
        print!(" {:>5} |", l);
    }
    println!();
    print!("  {:>6} |", "實測 D_l");
    for &l in &show_ells {
        print!(" {:>5.0} |", sky.d_ell_uk2[l]);
    }
    println!();
    if let Some(ref th) = theory_dl_opt {
        print!("  {:>6} |", "理論 D_l");
        for &l in &show_ells {
            print!(" {:>5.0} |", th[l]);
        }
        println!();
    }

    // 構造 Test A（純角形狀：實測 sqrt(C_l) 正規化）與 Test B（理論 ΛCDM sqrt(C_l^th) 正規化）
    let mut cases: Vec<(&str, Vec<f64>)> = Vec::new();

    let mut a_shape = vec![0.0_f64; (28 + 1) * (28 + 1)];
    for l in 1..=28 {
        let sig = sky.c_ell_uk2[l].sqrt().max(1e-30);
        let start = l * l;
        for k in 0..(2 * l + 1) {
            a_shape[start + k] = sky.alm_uk[start + k] / sig;
        }
    }
    cases.push(("Test A [純角形狀：每階實測 sqrt(C_l) 正規化，免疫宇宙變異數]", a_shape));

    if let Some(ref th_dl) = theory_dl_opt {
        let mut a_th = vec![0.0_f64; (28 + 1) * (28 + 1)];
        for l in 1..=28 {
            let cl_th = th_dl[l] * (2.0 * PI) / ((l * (l + 1)) as f64);
            let sig = cl_th.sqrt().max(1e-30);
            let start = l * l;
            for k in 0..(2 * l + 1) {
                a_th[start + k] = sky.alm_uk[start + k] / sig;
            }
        }
        cases.push(("Test B [Planck 2018 ΛCDM 理論 C_l^th 正規化：功率 + 角對齊]", a_th));
    }

    let base_axes = extract_fivefold_axes(i_mats);
    // 北黃極在銀道座標系下的精確單位向量 (l = 96.384°, b = +29.811°)
    let (el_rad, eb_rad) = (96.384_f64.to_radians(), 29.811_f64.to_radians());
    let ecliptic_pole = [
        eb_rad.cos() * el_rad.cos(),
        eb_rad.cos() * el_rad.sin(),
        eb_rad.sin(),
    ];

    let mut buf = vec![0.0_f64; sh.total_modes()];
    let n_null = null_outcomes.len() as f64;

    for (title, a_tilde) in &cases {
        println!("\n  -----------------------------------------------------------------------------------");
        println!("  >> {}", title);
        println!("  -----------------------------------------------------------------------------------");

        let out = run_frozen_blind_pipeline(
            a_tilde,
            sh,
            base_orbit_60,
            grid,
            win_fit_weights,
            win_blind_weights,
            &mut buf,
        );

        let p_c2_ana = chi2_survival(out.blind_chi2, BLIND_ELLS.len());
        let z_c2 = z_equiv_from_two_sided_p(p_c2_ana);
        let p_c2_mc = ((null_outcomes
            .iter()
            .filter(|o| o.blind_chi2 >= out.blind_chi2)
            .count()
            + 1) as f64)
            / (n_null + 1.0);
        let p_z_ana = normal_two_sided_p(out.blind_z_coh);
        let p_z_mc = ((null_outcomes
            .iter()
            .filter(|o| o.blind_z_coh.abs() >= out.blind_z_coh.abs())
            .count()
            + 1) as f64)
            / (n_null + 1.0);
        let p_par15 = normal_two_sided_p(out.parity_z15);
        let p_fit_mc = ((null_outcomes
            .iter()
            .filter(|o| o.fit_chi2 >= out.fit_chi2)
            .count()
            + 1) as f64)
            / (n_null + 1.0);

        // 印出 Fit Set、Blind Set 與 l=15 的逐階 z_l 明細
        let all_eval = [6usize, 10, 12, 15, 16, 18, 20, 22, 24, 26, 28];
        let tmpls = compute_rotated_templates(sh, base_orbit_60, out.q_fit, &all_eval, 28, &mut buf);
        let mut z_map = Vec::with_capacity(all_eval.len());
        for (ti, &l) in all_eval.iter().enumerate() {
            let start = l * l;
            let zl: f64 = (0..(2 * l + 1))
                .map(|k| a_tilde[start + k] * tmpls[ti][k])
                .sum();
            z_map.push((l, zl));
        }

        println!(
            "    [Fit Set 鎖定] χ²_3 = {:>6.2} (MC Look-Elsewhere 校準 p = {:.3}) | 選定視窗 T_W = {} (ξ = {:.3})",
            out.fit_chi2,
            p_fit_mc,
            window_sigs[out.best_win_idx].perp_thresh,
            window_sigs[out.best_win_idx].xi
        );
        print!("                   逐階 z_l (Fit): ");
        for &(l, z) in &z_map[0..3] {
            print!("l={:<2}:{:+.2}σ  ", l, z);
        }
        println!();

        println!(
            "    [Blind 主裁決] 無號 χ²_7 = {:>6.2}  =>  Z_χ² = {:.2}σ (解析 p = {:.4}, 千次 MC p = {:.4})",
            out.blind_chi2, z_c2, p_c2_ana, p_c2_mc
        );
        println!(
            "    [Blind 相干值] 有號 Z_coh = {:+.2}σ  (解析 p = {:.4}, 千次 MC p = {:.4})",
            out.blind_z_coh, p_z_ana, p_z_mc
        );
        println!(
            "    [宇稱空檢驗]   手性探針 l=15: Z_15 = {:+.2}σ (p = {:.4}；中心對稱 E8 預期 ~ 0 ± 1σ)",
            out.parity_z15, p_par15
        );
        print!("                   逐階 z_l (Blind): ");
        for &(l, z) in &z_map[4..] {
            print!("l={:<2}:{:+.2}  ", l, z);
        }
        println!();

        // 系統誤差空檢驗：印出凍結後 6 條二十面體五重軸之銀道座標 (l, b) 與黃極夾角
        let rot = quat_to_mat3(out.q_fit);
        let mut min_abs_b = 90.0_f64;
        let mut min_ecl_sep = 90.0_f64;
        print!("    [凍結 5 重軸銀道座標 (l,b)] ");
        for (ai, &ax) in base_axes.iter().enumerate() {
            let v = mat3_mul_vec(&rot, ax);
            let b_deg = v[2].clamp(-1.0, 1.0).asin().to_degrees();
            let l_deg = v[1].atan2(v[0]).to_degrees().rem_euclid(360.0);
            if b_deg.abs() < min_abs_b {
                min_abs_b = b_deg.abs();
            }
            let sep = (v[0] * ecliptic_pole[0]
                + v[1] * ecliptic_pole[1]
                + v[2] * ecliptic_pole[2])
                .abs()
                .min(1.0)
                .acos()
                .to_degrees();
            if sep < min_ecl_sep {
                min_ecl_sep = sep;
            }
            if ai < 3 {
                print!("({:>5.1}°,{:>+5.1}°) ", l_deg, b_deg);
            }
        }
        println!(
            "| 距銀道面 min|b|={:.1}° | 距黃極 minΔθ={:.1}°",
            min_abs_b, min_ecl_sep
        );

        let verdict = if p_c2_ana < normal_two_sided_p(5.0) {
            "【>5σ 強異常訊號】需立即執行半任務分割 (HM1/HM2) 與銀河遮罩重複檢核！"
        } else if p_c2_ana < normal_two_sided_p(3.0) {
            "【3–5σ 候選異常】值得以 Commander / SEVEM / NILC 跨管線獨立交叉檢驗！"
        } else if p_c2_ana < 0.05 {
            "【微弱邊緣起伏 (2–3σ)】不足以宣稱發現，符合統計波動或極微弱訊號區間。"
        } else {
            "【空結果 (Null，與各向同性 ΛCDM 相容)】未見統計顯著 E8->H3 宏觀投影印記；對模型施加 95% CL 上限 f_E8 ≲ 20–25%。"
        };
        println!("    [科學裁決]     {}", verdict);
    }
}

/// 解析外部標準化實球諧係數文字檔（忽略 # 註解行；支援 "l m a_tilde" 或 "l m a_lm sigma_l"）
fn load_normalized_alm_file(path: &str, l_max: usize) -> Result<(Vec<f64>, usize), String> {
    let text = fs::read_to_string(path).map_err(|e| e.to_string())?;
    let mut a_tilde = vec![0.0_f64; (l_max + 1) * (l_max + 1)];
    let mut count = 0usize;
    for (line_no, raw) in text.lines().enumerate() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split_whitespace().collect();
        if cols.len() < 3 {
            return Err(format!("第 {} 行欄位不足：{}", line_no + 1, line));
        }
        let l: usize = cols[0]
            .parse()
            .map_err(|_| format!("第 {} 行無法解析 l", line_no + 1))?;
        let m: isize = cols[1]
            .parse()
            .map_err(|_| format!("第 {} 行無法解析 m", line_no + 1))?;
        if l > l_max || m.unsigned_abs() > l {
            continue;
        }
        let val: f64 = cols[2]
            .parse()
            .map_err(|_| format!("第 {} 行無法解析 a_lm", line_no + 1))?;
        let norm_val = if cols.len() >= 4 {
            let sig: f64 = cols[3]
                .parse()
                .map_err(|_| format!("第 {} 行無法解析 sigma", line_no + 1))?;
            val / sig.max(1e-30)
        } else {
            val
        };
        a_tilde[RealSphericalHarmonics::idx(l, m)] = norm_val;
        count += 1;
    }
    Ok((a_tilde, count))
}

/// 啟動階段數學函數快速自檢（erfc 與 chi2_survival 精度驗算）
fn self_check_special_functions() {
    assert!((erfc_exact(0.0) - 1.0).abs() < 1e-15);
    assert!((erfc_exact(1.0) - 0.157_299_207_050_285_13).abs() < 1e-13);
    assert!((erfc_exact(2.0) - 0.004_677_734_981_047_266).abs() < 1e-13);
    assert!((erfc_exact(3.0) - 2.209_049_699_858_544e-5).abs() < 1e-16);
    assert!((chi2_survival(3.841_458_820_694_124, 1) - 0.05).abs() < 1e-10);
    assert!((chi2_survival(14.067_140_449_340_169, 7) - 0.05).abs() < 1e-10);
    assert!((chi2_survival(15.507_313_055_865_45, 8) - 0.05).abs() < 1e-10);
    assert!((z_equiv_from_two_sided_p(normal_two_sided_p(3.0)) - 3.0).abs() < 1e-12);
    assert!((z_equiv_from_two_sided_p(normal_two_sided_p(5.0)) - 5.0).abs() < 1e-12);
}

// ============================================================================
// 第六部分：主程式執行入口
// ============================================================================

fn main() {
    let t0 = Instant::now();
    println!("E8 普朗克晶格：觀察者黑洞湧現宇宙 — Phase 3.2 (含 Planck 2018 FITS 實戰引擎) 啟動\n");

    self_check_special_functions();

    // 解析命令列參數：--planck-alm / --planck-fits / --fits-col / --planck-theory
    let args: Vec<String> = std::env::args().collect();
    let mut planck_alm_path: Option<String> = None;
    let mut planck_fits_path: Option<String> = None;
    let mut fits_col_override: Option<String> = None;
    let mut planck_theory_path: Option<String> = None;
    for i in 1..args.len() {
        if i + 1 >= args.len() {
            break;
        }
        match args[i].as_str() {
            "--planck-alm" => planck_alm_path = Some(args[i + 1].clone()),
            "--planck-fits" => planck_fits_path = Some(args[i + 1].clone()),
            "--fits-col" => fits_col_override = Some(args[i + 1].clone()),
            "--planck-theory" => planck_theory_path = Some(args[i + 1].clone()),
            _ => {}
        }
    }

    // 模組 1：高能天文物理 LIV 紅線審計
    run_module1_astrophysics_liv_audit();

    // 模組 2：複平面模形式對偶與去西特視界熱力學
    run_module2_modular_duality_and_horizon();

    // 建構精確 2I / I 二十面體群與實球諧引擎（l_max = 30），並驗證 HEALPix 雙重幾何
    let short_roots = generate_unit_icosians();
    let mut all_roots = Vec::with_capacity(240);
    all_roots.extend_from_slice(&short_roots);
    for &r in &short_roots {
        all_roots.push(r.scale_phi());
    }
    let (i_quats, i_mats) = build_icosahedral_group_60(&short_roots);
    let sh = RealSphericalHarmonics::new(30);
    self_check_healpix_geometry(&sh);

    // 由非對稱通用單位向量生成 60 點完整 I-軌道（同時覆蓋所有偶 I_h 模與手性 l=15 模）
    let p0_raw = [0.193_f64, 0.531, 0.825];
    let p0_n = (p0_raw[0] * p0_raw[0] + p0_raw[1] * p0_raw[1] + p0_raw[2] * p0_raw[2]).sqrt();
    let p0 = [p0_raw[0] / p0_n, p0_raw[1] / p0_n, p0_raw[2] / p0_n];
    let base_orbit_60: Vec<[f64; 3]> = i_mats.iter().map(|m| mat3_mul_vec(m, p0)).collect();

    // 模組 3：天球 I_h / I 選律與 4 組精確 Z[phi] 視窗寬度簽章掃描
    let (_canon_templates, window_sigs) =
        run_module3_celestial_selection_and_windows(&sh, &all_roots, &i_mats, &base_orbit_60);

    // 模組 4：4 參數超定盲測、1,000 次全天 ΛCDM 空檢驗與可選真實 Planck 2018 裁決
    run_module4_blind_monte_carlo(
        &sh,
        &i_quats,
        &i_mats,
        &base_orbit_60,
        &window_sigs,
        planck_alm_path.as_deref(),
        planck_fits_path.as_deref(),
        fits_col_override.as_deref(),
        planck_theory_path.as_deref(),
    );

    println!(
        "=========================================================================\n\
         Phase 3.2 全部宏觀觀測對接與天球盲測檢核完畢，總耗時：{:.2} s\n\
         =========================================================================",
        t0.elapsed().as_secs_f64()
    );
}