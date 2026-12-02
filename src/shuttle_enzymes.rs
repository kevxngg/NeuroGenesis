//! Finite shuttle intermediates and separate reversible enzyme/carrier reactions.
//! Capacities are protein amount * turnover, not atomistic protein simulations.
use crate::{
    coupled::{FARADAY_C_MOL, HH_SQUID_TEMPERATURE_K},
    metabolism::MolarPools,
    redox_shuttles::{RedoxShuttles, ShuttleSnapshot},
};
pub const OAA: usize = 0;
pub const MAL: usize = 1;
pub const ASP: usize = 2;
pub const GLU: usize = 3;
pub const AKG: usize = 4;
pub const NAMES: [&str; 8] = ["MDH1", "OGC", "MDH2", "GOT2", "AGC", "GOT1", "GPD1", "GPD2"];
// Columns: OAA/MAL/ASP/GLU/AKG cytosol, same matrix, DHAP, G3P.
pub const STOICHIOMETRY: [[i32; 12]; 8] = [
    [-1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, -1, 0, 0, 1, 0, 1, 0, 0, -1, 0, 0],
    [0, 0, 0, 0, 0, 1, -1, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, -1, 0, 1, -1, 1, 0, 0],
    [0, 0, 1, -1, 0, 0, 0, -1, 1, 0, 0, 0],
    [1, 0, -1, 1, -1, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 1],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, -1],
];
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Intermediates {
    pub cytosol: [f64; 5],
    pub matrix: [f64; 5],
    pub dhap_mol: f64,
    pub glycerol3p_mol: f64,
}
impl Intermediates {
    pub fn amounts(self) -> [f64; 12] {
        std::array::from_fn(|i| {
            if i < 5 {
                self.cytosol[i]
            } else if i < 10 {
                self.matrix[i - 5]
            } else if i == 10 {
                self.dhap_mol
            } else {
                self.glycerol3p_mol
            }
        })
    }
    pub fn validate(self) -> Result<(), &'static str> {
        if self.amounts().iter().all(|v| v.is_finite() && *v >= 0.0) {
            Ok(())
        } else {
            Err("invalid finite shuttle intermediates")
        }
    }
    pub fn after(self, e: [f64; 8]) -> Result<Self, &'static str> {
        self.validate()?;
        if e.iter().any(|v| !v.is_finite()) {
            return Err("invalid enzyme extents");
        }
        let initial = self.amounts();
        let p: [f64; 12] = std::array::from_fn(|i| {
            initial[i]
                + (0..8)
                    .map(|j| f64::from(STOICHIOMETRY[j][i]) * e[j])
                    .sum::<f64>()
        });
        let result = Self {
            cytosol: p[..5].try_into().expect("p[..5] has exactly 5 elements"),
            matrix: p[5..10]
                .try_into()
                .expect("p[5..10] has exactly 5 elements"),
            dhap_mol: p[10],
            glycerol3p_mol: p[11],
        };
        result.validate()?;
        Ok(result)
    }
}
#[derive(Debug, Clone, Copy)]
pub struct Enzyme {
    pub amount_mol: f64,
    pub turnover_per_s: f64,
    /// Dimensionless forward/reverse ratio in the normalized concentration law.
    pub equilibrium_ratio: f64,
}
impl Enzyme {
    pub fn validate(self) -> Result<(), &'static str> {
        if ![self.amount_mol, self.turnover_per_s]
            .iter()
            .all(|v| v.is_finite() && *v >= 0.0)
            || !self.equilibrium_ratio.is_finite()
            || self.equilibrium_ratio <= 0.0
            || !(self.amount_mol * self.turnover_per_s).is_finite()
        {
            Err("invalid enzyme amount turnover or equilibrium")
        } else {
            Ok(())
        }
    }
}
#[derive(Debug, Clone, Copy)]
pub struct ShuttleEnzymes {
    pub redox: RedoxShuttles,
    pub calibration: Option<crate::enzyme_calibration::EnzymeCalibration>,
    pub initial: Intermediates,
    pub proteins: [Enzyme; 8],
    pub substrate_scale_mol_m3: f64,
    pub proton_scale_mol_m3: f64,
}
impl Default for ShuttleEnzymes {
    fn default() -> Self {
        let mut proteins = [Enzyme {
            amount_mol: 3e-17,
            turnover_per_s: 100.0,
            equilibrium_ratio: 1.0,
        }; 8];
        proteins[6].amount_mol = 0.0;
        proteins[7].amount_mol = 0.0;
        proteins[7].equilibrium_ratio = 1000.0;
        Self {
            calibration: None,
            redox: RedoxShuttles {
                mas_max_mol_s: 0.0,
                glycerol_max_mol_s: 0.0,
                ..RedoxShuttles::default()
            },
            initial: Intermediates {
                cytosol: [1e-17, 0.0, 2e-16, 2e-16, 2e-16],
                matrix: [0.0, 0.0, 0.0, 4e-16, 2e-17],
                dhap_mol: 1e-16,
                glycerol3p_mol: 0.0,
            },
            proteins,
            substrate_scale_mol_m3: 0.1,
            proton_scale_mol_m3: 1e-4,
        }
    }
}
#[derive(Debug, Clone, Copy)]
pub struct EnzymeSnapshot {
    pub pools: Intermediates,
    pub extents_mol: [f64; 8],
    pub rates_mol_s: [f64; 8],
}
impl ShuttleEnzymes {
    pub fn validate(self) -> Result<(), &'static str> {
        self.redox.validate()?;
        if let Some(profile) = self.calibration {
            profile.validate()?;
        }
        self.initial.validate()?;
        for e in self.proteins {
            e.validate()?;
        }
        if self.redox.mas_max_mol_s != 0.0 || self.redox.glycerol_max_mol_s != 0.0 {
            return Err("aggregate shuttle cycles must be disabled with enzyme reactions");
        }
        if ![self.substrate_scale_mol_m3, self.proton_scale_mol_m3]
            .iter()
            .all(|v| v.is_finite() && *v > 0.0)
        {
            return Err("invalid enzyme concentration scales");
        }
        Ok(())
    }
    #[allow(clippy::too_many_arguments)]
    pub fn rates(
        self,
        p: Intermediates,
        r: ShuttleSnapshot,
        c: MolarPools,
        m: MolarPools,
        volumes: [f64; 2],
        ims_h: f64,
        psi: f64,
    ) -> Result<[f64; 8], &'static str> {
        self.validate()?;
        p.validate()?;
        c.validate()?;
        m.validate()?;
        r.cytosol.validate()?;
        r.matrix.validate()?;
        if !volumes.iter().all(|v| v.is_finite() && *v > 0.0)
            || !ims_h.is_finite()
            || ims_h < 0.0
            || !psi.is_finite()
            || ![r.quinone_mol, r.quinol_mol]
                .iter()
                .all(|v| v.is_finite() && *v >= 0.0)
        {
            return Err("invalid enzyme compartment input");
        }
        let [vc, vm] = volumes;
        let k = self.substrate_scale_mol_m3;
        let kh = self.proton_scale_mol_m3;
        let ln = |a: f64, v: f64, k: f64| -> Result<f64, &'static str> {
            let concentration = a / v;
            if !concentration.is_finite() {
                return Err("enzyme concentration overflow");
            }
            Ok(concentration.ln() - k.ln())
        };
        let mut pc = [0.0; 5];
        let mut pm = [0.0; 5];
        for i in 0..5 {
            pc[i] = ln(p.cytosol[i], vc, k)?;
            pm[i] = ln(p.matrix[i], vm, k)?;
        }
        let nc = ln(r.cytosol.nad, vc, k)?;
        let hc = ln(r.cytosol.nadh, vc, k)?;
        let nm = ln(r.matrix.nad, vm, k)?;
        let hm = ln(r.matrix.nadh, vm, k)?;
        let proton_c = ln(c.protons, vc, kh)?;
        let proton_m = ln(m.protons, vm, kh)?;
        let proton_i = ims_h.ln() - kh.ln();
        let dhap = ln(p.dhap_mol, vc, k)?;
        let g3p = ln(p.glycerol3p_mol, vc, k)?;
        let q = ln(r.quinone_mol, vm, k)?;
        let qh = ln(r.quinol_mol, vm, k)?;
        let forward = [
            pc[OAA] + hc + proton_c,
            pc[MAL] + pm[AKG],
            pm[MAL] + nm,
            pm[OAA] + pm[GLU],
            pm[ASP] + pc[GLU] + proton_i,
            pc[ASP] + pc[AKG],
            dhap + hc + proton_c,
            g3p + q,
        ];
        let reverse = [
            pc[MAL] + nc,
            pm[MAL] + pc[AKG],
            pm[OAA] + hm + proton_m,
            pm[ASP] + pm[AKG],
            pc[ASP] + pm[GLU] + proton_m,
            pc[OAA] + pc[GLU],
            g3p + nc,
            dhap + qh,
        ];
        let electrical =
            FARADAY_C_MOL * psi / (crate::constants::GAS_CONSTANT_J_MOL_K * HH_SQUID_TEMPERATURE_K);
        if !electrical.is_finite() {
            return Err("enzyme transport potential overflow");
        }
        let sigmoid = |v: f64| {
            if v >= 0.0 {
                1.0 / (1.0 + (-v).exp())
            } else {
                let a = v.exp();
                a / (1.0 + a)
            }
        };
        let mut rates = std::array::from_fn(|i| {
            let bias =
                self.proteins[i].equilibrium_ratio.ln() + if i == 4 { electrical } else { 0.0 };
            let scale = 0.0_f64.max(forward[i]).max(reverse[i]);
            let f = (forward[i] - scale).exp();
            let b = (reverse[i] - scale).exp();
            self.proteins[i].amount_mol
                * self.proteins[i].turnover_per_s
                * (sigmoid(bias) * f - sigmoid(-bias) * b)
                / ((-scale).exp() + f + b)
        });
        if let Some(profile) = self.calibration {
            let capacity = |i: usize| self.proteins[i].amount_mol * self.proteins[i].turnover_per_s;
            let cc = |v: f64| v / vc;
            let cm = |v: f64| v / vm;
            rates[0] = capacity(0)
                * profile.mdh1.fraction(
                    [
                        cc(r.cytosol.nadh),
                        cc(p.cytosol[OAA]),
                        cc(p.cytosol[MAL]),
                        cc(r.cytosol.nad),
                    ],
                    cc(c.protons),
                )?;
            // Inverse MDH1 shape is an explicit MDH2 proxy; normalize to MDH2's
            // own (unmeasured) forward capacity while preserving equilibrium.
            rates[2] = -capacity(2)
                * profile.mdh1.fraction(
                    [
                        cm(r.matrix.nadh),
                        cm(p.matrix[OAA]),
                        cm(p.matrix[MAL]),
                        cm(r.matrix.nad),
                    ],
                    cm(m.protons),
                )?
                / profile.mdh1.reverse_forward_capacity_ratio;
            if let Some(mdh2) = profile.mdh2 {
                rates[2] = capacity(2) / mdh2.reference_turnover()?
                    * mdh2.turnover(
                        [
                            cm(r.matrix.nad),
                            cm(p.matrix[MAL]),
                            cm(p.matrix[OAA]),
                            cm(r.matrix.nadh),
                        ],
                        cm(m.protons),
                    )?;
            }
            if let Some(got) = profile.got1 {
                rates[5] = capacity(5) / got.forward_per_s
                    * got.turnover([
                        cc(p.cytosol[ASP]),
                        cc(p.cytosol[AKG]),
                        cc(p.cytosol[OAA]),
                        cc(p.cytosol[GLU]),
                    ])?;
            }
            if let Some(got) = profile.got2 {
                rates[3] = -capacity(3) / got.reverse_per_s
                    * got.turnover([
                        cm(p.matrix[ASP]),
                        cm(p.matrix[AKG]),
                        cm(p.matrix[OAA]),
                        cm(p.matrix[GLU]),
                    ])?;
            }
            rates[6] = capacity(6)
                * profile.gpd1.fraction(
                    [
                        cc(r.cytosol.nadh),
                        profile.dhap_reactive_fraction * cc(p.dhap_mol),
                        cc(p.glycerol3p_mol),
                        cc(r.cytosol.nad),
                    ],
                    cc(c.protons),
                )?;
        }
        if rates.iter().any(|v| !v.is_finite()) {
            return Err("enzyme rate overflow");
        }
        Ok(rates)
    }
}
