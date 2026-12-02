//! Reversible ATP synthase driven by the matrix phosphorylation potential.
//!
//! Synthesis: ADP3- + HPO4(2-) + H+_m + n H+_IMS -> ATP4- + H2O + n H+_m.
//! A = dG_hydrolysis + n F pmf, with dG_hydrolysis = G0 + RT ln Q_h and
//! Q_h = ([ADP]/c0)([Pi]/c0)([H+]_m/H_ref)/(([ATP]/c0) a_w); pmf = psi +
//! (RT/F) ln([H+]_IMS/[H+]_m). Same representative species and conditional G0
//! as the reversible Na/K pump, so both share one ATP chemistry.
//!
//! Bounded reversible law (same voltage-split pattern as ANT in this crate):
//!   s = (ADP/K_D)(Pi/K_P)(H_m/K_H)(H_IMS/H_m)^n,   p = (ATP/K_T) a_w,
//!   L = A/RT - ln s + ln p   (independent of all concentrations),
//!   J = V (sigma(L) s - sigma(-L) p) / (1 + s + p),  sigma = logistic.
//! J+/J- = exp(A/RT), J A >= 0, |J| <= V, and each direction is first order in
//! its own reactants with finite half-saturations, so the near-equilibrium
//! relaxation rate stays bounded (no implicit nanomolar ATP affinity).
//! A reduced law, not the rotary mechanism; see
//! docs/superpowers/specs/2026-12-02-reversible-synthase-design.md.
use crate::{coupled::FARADAY_C_MOL, metabolism::MolarPools};

use crate::constants::GAS_CONSTANT_J_MOL_K as R;
/// Standard concentration, 1 mol/L in mol/m3.
const STANDARD: f64 = 1000.0;
/// Pure-water concentration used for the water activity, mol/m3.
const WATER: f64 = 55000.0;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReversibleSynthase {
    /// Conditional transformed standard hydrolysis energy at `reference_h_mol_m3`.
    pub standard_hydrolysis_j_mol: f64,
    pub reference_h_mol_m3: f64,
    /// Half-saturation scales of the reduced law, mol/m3 (unidentified).
    pub adp_scale_mol_m3: f64,
    pub phosphate_scale_mol_m3: f64,
    pub atp_scale_mol_m3: f64,
    pub proton_scale_mol_m3: f64,
}

#[derive(Debug, Clone, Copy)]
pub struct SynthaseState {
    pub forward_mol_s: f64,
    pub reverse_mol_s: f64,
    /// Positive synthesizes ATP; negative hydrolyses it and pumps H+ to the IMS.
    pub net_mol_s: f64,
    /// Undefined when a directional substrate product is zero.
    pub affinity_j_mol: Option<f64>,
}

fn softplus(x: f64) -> f64 {
    if x > 0.0 {
        x + (-x).exp().ln_1p()
    } else {
        x.exp().ln_1p()
    }
}

impl ReversibleSynthase {
    /// Same conditional G0 and pH reference as the v0.17 pump. ADP/Pi scales of
    /// the legacy synthase, ATP scale equal to them, protons normalised at pH 7.
    /// Hypotheses, not a measured 6.3 C neuronal profile.
    pub fn conditional_reference() -> Self {
        Self {
            standard_hydrolysis_j_mol: -30500.0,
            reference_h_mol_m3: 1e-4,
            adp_scale_mol_m3: 0.1,
            phosphate_scale_mol_m3: 0.1,
            atp_scale_mol_m3: 0.1,
            proton_scale_mol_m3: 1e-4,
        }
    }

    pub fn validate(self) -> Result<(), &'static str> {
        if !self.standard_hydrolysis_j_mol.is_finite()
            || ![
                self.reference_h_mol_m3,
                self.adp_scale_mol_m3,
                self.phosphate_scale_mol_m3,
                self.atp_scale_mol_m3,
                self.proton_scale_mol_m3,
            ]
            .iter()
            .all(|x| x.is_finite() && *x > 0.0)
        {
            return Err("invalid reversible synthase parameters");
        }
        Ok(())
    }

    /// Concentration-independent part of the synthesis affinity, A/RT - ln s + ln p.
    pub fn log_balance(self, protons_per_atp: f64, psi_v: f64, temperature_k: f64) -> f64 {
        let rt = R * temperature_k;
        self.standard_hydrolysis_j_mol / rt - STANDARD.ln()
            + self.adp_scale_mol_m3.ln()
            + self.phosphate_scale_mol_m3.ln()
            - self.atp_scale_mol_m3.ln()
            + (self.proton_scale_mol_m3 / self.reference_h_mol_m3).ln()
            + protons_per_atp * FARADAY_C_MOL * psi_v / rt
    }

    /// Signed synthase turnover for matrix amounts `m` (mol) in `volume_m3`.
    #[allow(clippy::too_many_arguments)]
    pub fn rate(
        self,
        capacity_mol_s: f64,
        protons_per_atp: f64,
        m: MolarPools,
        volume_m3: f64,
        ims_h_mol_m3: f64,
        psi_v: f64,
        temperature_k: f64,
    ) -> Result<SynthaseState, &'static str> {
        self.validate()?;
        m.validate()?;
        if !capacity_mol_s.is_finite()
            || capacity_mol_s < 0.0
            || !protons_per_atp.is_finite()
            || protons_per_atp <= 0.0
            || !volume_m3.is_finite()
            || volume_m3 <= 0.0
            || !ims_h_mol_m3.is_finite()
            || ims_h_mol_m3 < 0.0
            || !psi_v.is_finite()
            || !temperature_k.is_finite()
            || temperature_k <= 0.0
        {
            return Err("invalid reversible synthase state");
        }
        let c = |amount: f64| amount / volume_m3;
        let (atp, adp, pi, water, hm) =
            (c(m.atp), c(m.adp), c(m.phosphate), c(m.water), c(m.protons));
        if ![atp, adp, pi, water, hm].iter().all(|x| x.is_finite()) {
            return Err("unresolvable synthase concentration");
        }
        let n = protons_per_atp;
        // ln s = ln(ADP/K_D) + ln(Pi/K_P) + (1-n) ln H_m + n ln H_IMS - ln K_H.
        // Zero if ADP, Pi or IMS H is absent (also resolves the 0^(1-n) * 0^n
        // limit when both H pools vanish). With H_m = 0 the power (1-n) decides:
        // n > 1 -> +inf (saturated synthesis), n = 1 -> finite, n < 1 -> 0.
        let ln_s = if adp == 0.0 || pi == 0.0 || ims_h_mol_m3 == 0.0 {
            f64::NEG_INFINITY
        } else if hm == 0.0 {
            if n > 1.0 {
                f64::INFINITY
            } else if n == 1.0 {
                (adp / self.adp_scale_mol_m3).ln()
                    + (pi / self.phosphate_scale_mol_m3).ln()
                    + (ims_h_mol_m3 / self.proton_scale_mol_m3).ln()
            } else {
                f64::NEG_INFINITY
            }
        } else {
            (adp / self.adp_scale_mol_m3).ln()
                + (pi / self.phosphate_scale_mol_m3).ln()
                + (hm / self.proton_scale_mol_m3).ln()
                + n * (ims_h_mol_m3 / hm).ln()
        };
        let ln_p = if atp == 0.0 || water == 0.0 {
            f64::NEG_INFINITY
        } else {
            (atp / self.atp_scale_mol_m3).ln() + (water / WATER).ln()
        };
        let l = self.log_balance(n, psi_v, temperature_k);
        if !l.is_finite() || ln_s.is_nan() || ln_p.is_nan() || ln_p == f64::INFINITY {
            return Err("synthase thermodynamic overflow");
        }
        // ln(1 + s + p) with log-sum-exp; an infinite s saturates the forward branch.
        let ln_den = {
            let top = 0.0_f64.max(ln_s).max(ln_p);
            if top == f64::INFINITY {
                f64::INFINITY
            } else {
                top + ((-top).exp() + (ln_s - top).exp() + (ln_p - top).exp()).ln()
            }
        };
        let ln_cap = if capacity_mol_s == 0.0 {
            f64::NEG_INFINITY
        } else {
            capacity_mol_s.ln()
        };
        let ln_fwd_weight = -softplus(-l);
        let ln_rev_weight = -softplus(l);
        let fraction = |ln_x: f64| {
            if ln_x == f64::NEG_INFINITY {
                0.0
            } else if ln_x == f64::INFINITY {
                1.0
            } else {
                (ln_x - ln_den).exp()
            }
        };
        let s_frac = fraction(ln_s);
        let p_frac = if ln_den == f64::INFINITY {
            0.0
        } else {
            fraction(ln_p)
        };
        let forward = if ln_cap == f64::NEG_INFINITY {
            0.0
        } else {
            (ln_cap + ln_fwd_weight).exp() * s_frac
        };
        let reverse = if ln_cap == f64::NEG_INFINITY {
            0.0
        } else {
            (ln_cap + ln_rev_weight).exp() * p_frac
        };
        let affinity_rt = if ln_s.is_finite() && ln_p.is_finite() {
            Some(l + ln_s - ln_p)
        } else {
            None
        };
        // Near equilibrium avoid cancellation: J = max(J+,J-) (1 - exp(-|A|/RT)).
        let net = match affinity_rt {
            Some(a) if a != 0.0 => {
                let magnitude = forward.max(reverse) * -(-a.abs()).exp_m1();
                if a > 0.0 {
                    magnitude
                } else {
                    -magnitude
                }
            }
            Some(_) => 0.0,
            None => forward - reverse,
        };
        let affinity = affinity_rt.map(|a| a * R * temperature_k);
        if ![forward, reverse, net].iter().all(|x| x.is_finite())
            || affinity.is_some_and(|a| !a.is_finite())
        {
            return Err("synthase rate overflow");
        }
        Ok(SynthaseState {
            forward_mol_s: forward,
            reverse_mol_s: reverse,
            net_mol_s: net,
            affinity_j_mol: affinity,
        })
    }
}
