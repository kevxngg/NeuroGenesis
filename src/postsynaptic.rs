//! Postsynaptic glutamate receptors at the rat MNTB principal-cell soma (v0.27).
//!
//! Deterministic occupancy of the AMPA and NMDA receptor schemes driven by an
//! exponential cleft glutamate transient, an instantaneous Mg2+ block, a
//! submembrane Ca2+ shell, the convolution of a per-site release trace with
//! the quantal response, and the 80-20 % single-exponential decay fit.
//!
//! Working temperature: 25 deg C ([`POSTSYNAPTIC_TEMPERATURE_K`]), the
//! temperature of the primary datum (Postlethwaite et al. 2007, J Physiol
//! 579:69, rat MNTB, 25 deg C). Nothing here inherits
//! `coupled::HH_SQUID_TEMPERATURE_K`. Units are SI: concentrations in mol/m3
//! (1 mM = 1 mol/m3), rates in 1/s, binding rates in m3/(mol s).
use crate::constants::FARADAY_C_MOL;

/// 25 deg C: temperature of the Postlethwaite et al. 2007 recordings and of
/// the AMPA rate set below.
pub const POSTSYNAPTIC_TEMPERATURE_K: f64 = 298.15;
pub const AMPA_STATES: usize = 13;
pub const NMDA_STATES: usize = 5;
/// Relative conductance of O1..O4 (Kufel & Wojcik 2018, Table 1).
pub const AMPA_SUBCONDUCTANCE: [f64; 4] = [0.1, 0.4, 0.7, 1.0];

/// Cleft glutamate A exp(-w t) after one vesicle fuses at t = 0.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GlutamateTransient {
    pub peak_mol_m3: f64,
    pub decay_rate_s: f64,
}

impl GlutamateTransient {
    /// Kufel & Wojcik 2018, J Comput Neurosci 44:389, Table 1 (calyx of Held
    /// model after Postlethwaite et al. 2007): A = 7.48e-4 M, w = 2471 /s.
    pub fn kufel_wojcik_2018() -> Self {
        Self {
            peak_mol_m3: 0.748,
            decay_rate_s: 2471.0,
        }
    }
    /// Clements et al. 1992, Science 258:1498 (cultured hippocampal neurons):
    /// peak 1.1 mM, decay time constant 1.2 ms. Sensitivity arm only.
    pub fn clements_1992() -> Self {
        Self {
            peak_mol_m3: 1.1,
            decay_rate_s: 1.0 / 1.2e-3,
        }
    }
    pub fn concentration_mol_m3(&self, t_s: f64) -> f64 {
        if t_s < 0.0 {
            0.0
        } else {
            self.peak_mol_m3 * (-self.decay_rate_s * t_s).exp()
        }
    }
}

/// Four-site AMPA scheme with independent binding: C0..C4, O1..O4, D1..D4.
/// C_i -> C_{i+1} at (4 - i) kb G, C_i -> C_{i-1} at i ku, C_i <-> O_i (ko,
/// kc) and C_i <-> D_i (kd, kr) for i >= 1.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AmpaRates {
    pub binding_m3_mol_s: f64,
    pub unbinding_s: f64,
    pub opening_s: f64,
    pub closing_s: f64,
    pub desensitization_s: f64,
    pub recovery_s: f64,
}

impl AmpaRates {
    /// Kufel & Wojcik 2018, Table 1 (scheme and rates of Postlethwaite et al.
    /// 2007, rat MNTB, 25 deg C): kb 1e7 /M/s per site, ku 8e3, ko 20e3,
    /// kc 10e3, kd 4e3, kr 15 /s.
    pub fn postlethwaite_2007_25c() -> Self {
        Self {
            binding_m3_mol_s: 1e4,
            unbinding_s: 8e3,
            opening_s: 20e3,
            closing_s: 10e3,
            desensitization_s: 4e3,
            recovery_s: 15.0,
        }
    }
    /// All rates multiplied by q10^((celsius - 25) / 10).
    pub fn at_celsius(self, celsius: f64, q10: f64) -> Self {
        let f = q10.powf((celsius - 25.0) / 10.0);
        Self {
            binding_m3_mol_s: self.binding_m3_mol_s * f,
            unbinding_s: self.unbinding_s * f,
            opening_s: self.opening_s * f,
            closing_s: self.closing_s * f,
            desensitization_s: self.desensitization_s * f,
            recovery_s: self.recovery_s * f,
        }
    }
}

/// NMDA scheme C0 - C1 - C2 - O with C2 <-> D (trapping block path omitted).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NmdaRates {
    pub bind1_m3_mol_s: f64,
    pub unbind1_s: f64,
    pub bind2_m3_mol_s: f64,
    pub unbind2_s: f64,
    pub opening_s: f64,
    pub closing_s: f64,
    pub desensitization_s: f64,
    pub recovery_s: f64,
}

impl NmdaRates {
    /// GluN2A/2B rates at 34 deg C used by Bartol et al. 2015 (PLoS Comput Biol
    /// 11:e1004398, after Vargas-Caballero & Robinson 2004): kC0C1 2e7 /M/s,
    /// kC1C0 11, kC1C2 1e7 /M/s, kC2C1 22, kC2O 93, kOC2 183.2, kC2D 16.8,
    /// kDC2 3.6 /s.
    pub fn vargas_caballero_robinson_34c() -> Self {
        Self {
            bind1_m3_mol_s: 2e4,
            unbind1_s: 11.0,
            bind2_m3_mol_s: 1e4,
            unbind2_s: 22.0,
            opening_s: 93.0,
            closing_s: 183.2,
            desensitization_s: 16.8,
            recovery_s: 3.6,
        }
    }
    /// All rates multiplied by q10^((celsius - 34) / 10).
    pub fn at_celsius(self, celsius: f64, q10: f64) -> Self {
        let f = q10.powf((celsius - 34.0) / 10.0);
        Self {
            bind1_m3_mol_s: self.bind1_m3_mol_s * f,
            unbind1_s: self.unbind1_s * f,
            bind2_m3_mol_s: self.bind2_m3_mol_s * f,
            unbind2_s: self.unbind2_s * f,
            opening_s: self.opening_s * f,
            closing_s: self.closing_s * f,
            desensitization_s: self.desensitization_s * f,
            recovery_s: self.recovery_s * f,
        }
    }
}

/// Jahr & Stevens 1990 unblocked fraction 1 / (1 + [Mg]/3.57 mM exp(-0.062 V/mV)).
pub fn mg_block_jahr_stevens(voltage_v: f64, mg_mol_m3: f64) -> f64 {
    1.0 / (1.0 + mg_mol_m3 / 3.57 * (-0.062 * voltage_v * 1e3).exp())
}

fn ampa_derivative(r: &AmpaRates, x: &[f64; AMPA_STATES], glu: f64) -> [f64; AMPA_STATES] {
    let mut d = [0.0; AMPA_STATES];
    for i in 0..5 {
        if i < 4 {
            let up = (4 - i) as f64 * r.binding_m3_mol_s * glu * x[i];
            d[i] -= up;
            d[i + 1] += up;
        }
        if i > 0 {
            let down = i as f64 * r.unbinding_s * x[i];
            d[i] -= down;
            d[i - 1] += down;
            let (o, dz) = (4 + i, 8 + i);
            let open = r.opening_s * x[i] - r.closing_s * x[o];
            let desens = r.desensitization_s * x[i] - r.recovery_s * x[dz];
            d[i] -= open + desens;
            d[o] += open;
            d[dz] += desens;
        }
    }
    d
}

fn nmda_derivative(r: &NmdaRates, x: &[f64; NMDA_STATES], glu: f64) -> [f64; NMDA_STATES] {
    let f01 = r.bind1_m3_mol_s * glu * x[0] - r.unbind1_s * x[1];
    let f12 = r.bind2_m3_mol_s * glu * x[1] - r.unbind2_s * x[2];
    let f2o = r.opening_s * x[2] - r.closing_s * x[3];
    let f2d = r.desensitization_s * x[2] - r.recovery_s * x[4];
    [-f01, f01 - f12, f12 - f2o - f2d, f2o, f2d]
}

fn rk4<const N: usize>(
    x: &[f64; N],
    dt: f64,
    g: [f64; 3],
    f: impl Fn(&[f64; N], f64) -> [f64; N],
) -> [f64; N] {
    let shift = |k: &[f64; N], h: f64| {
        let mut y = *x;
        for (a, b) in y.iter_mut().zip(k) {
            *a += h * b;
        }
        y
    };
    let k1 = f(x, g[0]);
    let k2 = f(&shift(&k1, dt / 2.0), g[1]);
    let k3 = f(&shift(&k2, dt / 2.0), g[1]);
    let k4 = f(&shift(&k3, dt), g[2]);
    let mut y = *x;
    for i in 0..N {
        y[i] += dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }
    y
}

/// Receptor occupancies of one postsynaptic density (fractions summing to 1),
/// starting with every receptor unbound and closed.
#[derive(Debug, Clone, PartialEq)]
pub struct Receptors {
    ampa_rates: AmpaRates,
    nmda_rates: NmdaRates,
    ampa: [f64; AMPA_STATES],
    nmda: [f64; NMDA_STATES],
}

impl Receptors {
    pub fn new(ampa_rates: AmpaRates, nmda_rates: NmdaRates) -> Self {
        let mut ampa = [0.0; AMPA_STATES];
        ampa[0] = 1.0;
        let mut nmda = [0.0; NMDA_STATES];
        nmda[0] = 1.0;
        Self {
            ampa_rates,
            nmda_rates,
            ampa,
            nmda,
        }
    }
    pub fn ampa(&self) -> &[f64; AMPA_STATES] {
        &self.ampa
    }
    pub fn nmda(&self) -> &[f64; NMDA_STATES] {
        &self.nmda
    }
    /// Sum of a_i O_i: fraction of the maximal AMPA conductance.
    pub fn ampa_open_weight(&self) -> f64 {
        (0..4)
            .map(|i| AMPA_SUBCONDUCTANCE[i] * self.ampa[5 + i])
            .sum()
    }
    pub fn nmda_open(&self) -> f64 {
        self.nmda[3]
    }
    /// RK4 step from `t_s` (time since fusion) with the analytic glutamate
    /// transient evaluated at t, t + dt/2 and t + dt.
    pub fn step(
        &mut self,
        dt_s: f64,
        t_s: f64,
        glutamate: &GlutamateTransient,
    ) -> Result<(), &'static str> {
        if !dt_s.is_finite() || dt_s <= 0.0 || dt_s > 1e-5 || !t_s.is_finite() {
            return Err("postsynaptic timestep must be in (0, 10 us]");
        }
        let g = [
            glutamate.concentration_mol_m3(t_s),
            glutamate.concentration_mol_m3(t_s + dt_s / 2.0),
            glutamate.concentration_mol_m3(t_s + dt_s),
        ];
        let (a, n) = (self.ampa_rates, self.nmda_rates);
        let ampa = rk4(&self.ampa, dt_s, g, |x, c| ampa_derivative(&a, x, c));
        let nmda = rk4(&self.nmda, dt_s, g, |x, c| nmda_derivative(&n, x, c));
        if ampa.iter().chain(nmda.iter()).any(|x| !x.is_finite()) {
            return Err("non-finite receptor occupancy");
        }
        self.ampa = ampa;
        self.nmda = nmda;
        Ok(())
    }
}

/// Quantal open-fraction traces (AMPA weighted open fraction, NMDA open
/// fraction) for one vesicle fusing at t = 0, sampled every `dt_s` for
/// `steps + 1` points.
pub fn quantal_response(
    ampa: AmpaRates,
    nmda: NmdaRates,
    glutamate: &GlutamateTransient,
    dt_s: f64,
    steps: usize,
) -> Result<(Vec<f64>, Vec<f64>), &'static str> {
    let mut r = Receptors::new(ampa, nmda);
    let (mut a, mut n) = (vec![0.0], vec![0.0]);
    for k in 0..steps {
        r.step(dt_s, k as f64 * dt_s, glutamate)?;
        a.push(r.ampa_open_weight());
        n.push(r.nmda_open());
    }
    Ok((a, n))
}

/// Mean evoked response of `sites` independent release sites with linear
/// superposition: out[k] = sites * sum_j (r[j] - r[j-1]) kernel[k - j], where
/// `released` is the cumulative released fraction per site at each step (the
/// release during step j is placed at its end, index j).
pub fn convolve_release(
    released: &[f64],
    kernel: &[f64],
    sites: f64,
) -> Result<Vec<f64>, &'static str> {
    if kernel.is_empty() || released.is_empty() || !sites.is_finite() {
        return Err("empty release trace or kernel");
    }
    let mut out = vec![0.0; released.len()];
    for j in 1..released.len() {
        let d = released[j] - released[j - 1];
        if d == 0.0 {
            continue;
        }
        for (o, k) in out[j..].iter_mut().zip(kernel) {
            *o += sites * d * k;
        }
    }
    Ok(out)
}

/// Single-exponential decay time constant (s) of the inward current `i`
/// (negative peak): least-squares line through ln|i| over the samples after
/// the peak from the first one at or below 80 % of the peak magnitude to the
/// last one before falling under 20 %. None without such a segment.
pub fn decay_tau_80_20(i: &[f64], dt_s: f64) -> Option<f64> {
    let (k_peak, peak) = i
        .iter()
        .enumerate()
        .fold((0, 0.0f64), |b, (k, &v)| if v < b.1 { (k, v) } else { b });
    if peak >= 0.0 {
        return None;
    }
    let (hi, lo) = (0.8 * peak.abs(), 0.2 * peak.abs());
    let (mut sx, mut sy, mut sxx, mut sxy, mut n) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for (k, &v) in i.iter().enumerate().skip(k_peak) {
        let a = v.abs();
        if v >= 0.0 || a < lo {
            break;
        }
        if a <= hi {
            let (x, y) = (k as f64 * dt_s, a.ln());
            sx += x;
            sy += y;
            sxx += x * x;
            sxy += x * y;
            n += 1.0;
        }
    }
    if n < 3.0 {
        return None;
    }
    let slope = (n * sxy - sx * sy) / (n * sxx - sx * sx);
    (slope < 0.0).then(|| -1.0 / slope)
}

/// Submembrane Ca2+ shell: d[Ca]/dt = -I_Ca / (2 F V (1 + kappa)) -
/// ([Ca] - rest) / tau, integrated exactly over a step with constant current.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CalciumShell {
    pub volume_m3: f64,
    pub binding_ratio: f64,
    pub decay_s: f64,
    pub rest_mol_m3: f64,
    /// Fraction of the NMDA current carried by Ca2+.
    pub nmda_ca_fraction: f64,
    /// Fraction of the AMPA current carried by Ca2+.
    pub ampa_ca_fraction: f64,
}

impl CalciumShell {
    /// Hypothesis set: 0.1 um shell under a 20 um diameter soma (4 pi r^2 d),
    /// kappa 100, tau 50 ms, rest 50 nM (all hypotheses); NMDA fractional Ca2+
    /// current 6.8 % (Schneggenburger et al. 1993, Neuron 11:133), AMPA 1 %
    /// (hypothesis inside the 0.5-1.4 % range for Ca2+-permeable AMPA receptors).
    pub fn mntb_soma_hypothesis() -> Self {
        let r: f64 = 10e-6;
        Self {
            volume_m3: 4.0 * std::f64::consts::PI * r * r * 0.1e-6,
            binding_ratio: 100.0,
            decay_s: 0.05,
            rest_mol_m3: 5e-5,
            nmda_ca_fraction: 0.068,
            ampa_ca_fraction: 0.01,
        }
    }
    /// One step with constant Ca2+ current `ca_current_a` (negative = entry).
    pub fn step(&self, ca_mol_m3: f64, ca_current_a: f64, dt_s: f64) -> Result<f64, &'static str> {
        if !dt_s.is_finite() || dt_s <= 0.0 || !ca_current_a.is_finite() {
            return Err("invalid calcium shell step");
        }
        let flux =
            -ca_current_a / (2.0 * FARADAY_C_MOL * self.volume_m3 * (1.0 + self.binding_ratio));
        let e = (-dt_s / self.decay_s).exp();
        let target = self.rest_mol_m3 + flux * self.decay_s;
        Ok(target + (ca_mol_m3 - target) * e)
    }
}
