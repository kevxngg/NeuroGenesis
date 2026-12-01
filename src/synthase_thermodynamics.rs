//! Reversible ATP synthase driven by the matrix phosphorylation potential.
//!
//! Synthesis: ADP3- + HPO4(2-) + H+_m + n H+_IMS -> ATP4- + H2O + n H+_m.
//! A = dG_hydrolysis + n F pmf, with dG_hydrolysis = G0 + RT ln Q_h and
//! Q_h = ([ADP]/c0)([Pi]/c0)([H+]_m/H_ref)/(([ATP]/c0) a_w); pmf = psi +
//! (RT/F) ln([H+]_IMS/[H+]_m). Same representative species and conditional G0
//! as the reversible Na/K pump, so both share one ATP chemistry. A reduced
//! saturating mass-action law, not the rotary mechanism; see
//! docs/superpowers/specs/2026-12-02-reversible-synthase-design.md.
use crate::{coupled::FARADAY_C_MOL, metabolism::MolarPools};

const R: f64 = 8.31446261815324;
/// Standard concentration, 1 mol/L in mol/m3.
const STANDARD: f64 = 1000.0;
/// Pure-water concentration used for the water activity, mol/m3.
const WATER: f64 = 55000.0;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReversibleSynthase {
    /// Conditional transformed standard hydrolysis energy at `reference_h_mol_m3`.
    pub standard_hydrolysis_j_mol: f64,
    pub reference_h_mol_m3: f64,
    /// Half-saturations inherited from the fixed-load mode, mol/m3.
    pub adp_scale_mol_m3: f64,
    pub phosphate_scale_mol_m3: f64,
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

impl ReversibleSynthase {
    /// Same conditional G0 and pH reference as the v0.17 pump; scales of the
    /// legacy synthase. Hypotheses, not a measured 6.3 C neuronal profile.
    pub fn conditional_reference() -> Self {
        Self {
            standard_hydrolysis_j_mol: -30500.0,
            reference_h_mol_m3: 1e-4,
            adp_scale_mol_m3: 0.1,
            phosphate_scale_mol_m3: 0.1,
            proton_scale_mol_m3: 1e-6,
        }
    }

    pub fn validate(self) -> Result<(), &'static str> {
        if !self.standard_hydrolysis_j_mol.is_finite()
            || ![
                self.reference_h_mol_m3,
                self.adp_scale_mol_m3,
                self.phosphate_scale_mol_m3,
                self.proton_scale_mol_m3,
            ]
            .iter()
            .all(|x| x.is_finite() && *x > 0.0)
        {
            return Err("invalid reversible synthase parameters");
        }
        Ok(())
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
        let ln = |x: f64| if x == 0.0 { f64::NEG_INFINITY } else { x.ln() };
        let c = |amount: f64| amount / volume_m3;
        let (atp, adp, pi, water, hm) =
            (c(m.atp), c(m.adp), c(m.phosphate), c(m.water), c(m.protons));
        if ![atp, adp, pi, water, hm].iter().all(|x| x.is_finite()) {
            return Err("unresolvable synthase concentration");
        }
        let n = protons_per_atp;
        let rt = R * temperature_k;
        let kh = self.proton_scale_mol_m3;
        // Synthesis substrates: ADP, Pi, chemical matrix H and n IMS H.
        let ln_u = ln(adp) - self.adp_scale_mol_m3.ln() + ln(pi) - self.phosphate_scale_mol_m3.ln()
            + ln(hm)
            - kh.ln()
            + n * (ln(ims_h_mol_m3) - kh.ln());
        // Its own expression (ADP, Pi and IMS H cancel): ln v = ln u - A/RT.
        let ln_v = ln(atp) + ln(water) - WATER.ln()
            + n * ln(hm)
            + STANDARD.ln()
            + self.reference_h_mol_m3.ln()
            - self.adp_scale_mol_m3.ln()
            - self.phosphate_scale_mol_m3.ln()
            - (1.0 + n) * kh.ln()
            - self.standard_hydrolysis_j_mol / rt
            - n * FARADAY_C_MOL * psi_v / rt;
        let ln_df = (adp / self.adp_scale_mol_m3).ln_1p()
            + (pi / self.phosphate_scale_mol_m3).ln_1p()
            + (hm / kh).ln_1p()
            + n * (ims_h_mol_m3 / kh).ln_1p();
        if ln_u.is_nan() || ln_v.is_nan() || !ln_df.is_finite() || ln_v == f64::INFINITY {
            return Err("synthase thermodynamic overflow");
        }
        let shift = ln_df.max(ln_v);
        let ln_denominator = ((ln_df - shift).exp() + (ln_v - shift).exp()).ln();
        let ln_cap = ln(capacity_mol_s);
        let directional = |ln_x: f64| (ln_cap + ln_x - shift - ln_denominator).exp();
        let forward = directional(ln_u);
        let reverse = directional(ln_v);
        let net = if ln_u == ln_v {
            0.0
        } else {
            // u - v = max(u,v) (1 - exp(-|ln u - ln v|)), without cancellation.
            let fraction = -(-(ln_u - ln_v).abs()).exp_m1();
            let magnitude = directional(ln_u.max(ln_v)) * fraction;
            if ln_u > ln_v {
                magnitude
            } else {
                -magnitude
            }
        };
        let affinity = if ln_u.is_finite() && ln_v.is_finite() {
            Some(rt * (ln_u - ln_v))
        } else {
            None
        };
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
