//! Optional constitutive controls with the SAME matrix affinity as v0.20.
//! Modes 2/3 are forward-only diagnostics, not reversible rotary mechanisms.
use crate::constants::GAS_CONSTANT_J_MOL_K as R;
use crate::{
    coupled::FARADAY_C_MOL,
    metabolism::MolarPools,
    synthase_thermodynamics::{ReversibleSynthase, SynthaseState},
};
pub const LEGACY_PROTON_HALF_MOL_M3: f64 = 1e-6;
#[repr(u8)]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum SynthaseKinetics {
    #[default]
    MassAction = 0,
    ProtonSaturatedBalance = 1,
    LegacyPrefactorAffinityGate = 2,
    LegacyFixedDiagnostic = 3,
}
fn softplus(x: f64) -> f64 {
    if x > 0.0 {
        x + (-x).exp().ln_1p()
    } else {
        x.exp().ln_1p()
    }
}
fn log_sat(c: f64, k: f64) -> f64 {
    let (a, b) = (c.ln(), k.ln());
    a - (a.max(b) + (-(a - b).abs()).exp().ln_1p())
}
impl SynthaseKinetics {
    /// Diagnostics require positive free H in both compartments. Amounts mol,
    /// concentrations mol/m³, capacity mol/s, affinity J/mol, psi IMS−matrix.
    #[allow(clippy::too_many_arguments)]
    pub fn rate(
        self,
        model: ReversibleSynthase,
        capacity: f64,
        n: f64,
        m: MolarPools,
        volume: f64,
        hi: f64,
        psi: f64,
        temperature: f64,
    ) -> Result<SynthaseState, &'static str> {
        // Preserve historical arithmetic and its validation literally for mode0.
        let original = model.rate(capacity, n, m, volume, hi, psi, temperature)?;
        if self == Self::MassAction {
            return Ok(original);
        }
        let (atp, adp, pi, water, hm) = (
            m.atp / volume,
            m.adp / volume,
            m.phosphate / volume,
            m.water / volume,
            m.protons / volume,
        );
        if hm <= 0.0 || hi <= 0.0 {
            return Err("kinetic controls require positive matrix and IMS H");
        }
        let rt = R * temperature;
        let a = if atp > 0.0 && adp > 0.0 && pi > 0.0 && water > 0.0 {
            Some(
                model.standard_hydrolysis_j_mol / rt - 1000f64.ln() + adp.ln() + pi.ln() - atp.ln()
                    + hm.ln()
                    - model.reference_h_mol_m3.ln()
                    - water.ln()
                    + 55000f64.ln()
                    + n * (FARADAY_C_MOL * psi / rt + hi.ln() - hm.ln()),
            )
        } else {
            None
        };
        let (f, b) = if self == Self::ProtonSaturatedBalance {
            let lh = log_sat(hm, LEGACY_PROTON_HALF_MOL_M3);
            let li = log_sat(hi, LEGACY_PROTON_HALF_MOL_M3);
            let ls = if adp == 0.0 || pi == 0.0 {
                f64::NEG_INFINITY
            } else {
                adp.ln() - model.adp_scale_mol_m3.ln() + pi.ln() - model.phosphate_scale_mol_m3.ln()
                    + lh
                    + li
            };
            let lp = if atp == 0.0 || water == 0.0 {
                f64::NEG_INFINITY
            } else {
                atp.ln() - model.atp_scale_mol_m3.ln() + water.ln() - 55000f64.ln()
            };
            let l = model.log_balance(n, psi, temperature) + hm.ln()
                - model.proton_scale_mol_m3.ln()
                + n * (hi.ln() - hm.ln())
                - lh
                - li;
            let top = 0f64.max(ls).max(lp);
            let denominator = top + ((-top).exp() + (ls - top).exp() + (lp - top).exp()).ln();
            (
                capacity * (-softplus(-l)).exp() * (ls - denominator).exp(),
                capacity * (-softplus(l)).exp() * (lp - denominator).exp(),
            )
        } else {
            let sat = |c: f64, k: f64| if c == 0.0 { 0.0 } else { 1.0 / (1.0 + k / c) };
            // Exactly the conditional scales of the historical prefactor.
            let prefactor = capacity
                * sat(adp, 0.1)
                * sat(pi, 0.1)
                * sat(hm, LEGACY_PROTON_HALF_MOL_M3)
                * sat(hi, LEGACY_PROTON_HALF_MOL_M3);
            let force = if self == Self::LegacyFixedDiagnostic {
                Some(n * (FARADAY_C_MOL * psi / rt + hi.ln() - hm.ln()) - 50000.0 / rt)
            } else if adp == 0.0 || pi == 0.0 {
                Some(f64::NEG_INFINITY)
            } else if atp == 0.0 || water == 0.0 {
                Some(f64::INFINITY)
            } else {
                a
            };
            let gate = match force {
                Some(x) if x > 0.0 => -(-x).exp_m1(),
                _ => 0.0,
            };
            (prefactor * gate, 0.0)
        };
        let net = if self == Self::ProtonSaturatedBalance {
            match a {
                Some(x) if x != 0.0 => x.signum() * f.max(b) * -(-x.abs()).exp_m1(),
                Some(_) => 0.0,
                None => f - b,
            }
        } else {
            f
        };
        let affinity = a.map(|x| x * rt);
        if ![f, b, net].iter().all(|x| x.is_finite()) || affinity.is_some_and(|x| !x.is_finite()) {
            return Err("synthase kinetic control overflow");
        }
        Ok(SynthaseState {
            forward_mol_s: f,
            reverse_mol_s: b,
            net_mol_s: net,
            affinity_j_mol: affinity,
        })
    }
}
