//! Effective MAS and glycerol-phosphate cycles; NAD molecules do not cross.
//! Intermediates/enzymes are lumped; only NAD pools and the Q10 pool are finite.
use crate::{
    bioenergetics::FuelPools,
    coupled::{FARADAY_C_MOL, HH_SQUID_TEMPERATURE_K},
    metabolism::MolarPools,
};

#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct NadPool {
    pub nad: f64,
    pub nadh: f64,
}
impl NadPool {
    pub fn validate(self) -> Result<(), &'static str> {
        if [self.nad, self.nadh]
            .iter()
            .all(|v| v.is_finite() && *v >= 0.0)
        {
            Ok(())
        } else {
            Err("invalid compartment NAD inventory")
        }
    }
}
#[derive(Debug, Clone, Copy)]
pub struct RedoxShuttles {
    pub cytosol: NadPool,
    pub matrix: NadPool,
    pub quinone_mol: f64,
    pub quinol_mol: f64,
    pub mas_max_mol_s: f64,
    pub glycerol_max_mol_s: f64,
    pub quinol_oxidation_max_mol_s: f64,
    pub redox_scale_mol_m3: f64,
    pub proton_scale_mol_m3: f64,
    pub oxygen_half_mol_m3: f64,
}
impl Default for RedoxShuttles {
    fn default() -> Self {
        Self {
            cytosol: NadPool {
                nad: 1e-15,
                nadh: 0.0,
            },
            matrix: NadPool {
                nad: 2e-16,
                nadh: 0.0,
            },
            quinone_mol: 4e-17,
            quinol_mol: 0.0,
            mas_max_mol_s: 3e-15,
            glycerol_max_mol_s: 0.0,
            quinol_oxidation_max_mol_s: 3e-15,
            redox_scale_mol_m3: 0.1,
            proton_scale_mol_m3: 1e-4,
            oxygen_half_mol_m3: 0.01,
        }
    }
}
#[derive(Debug, Clone, Copy)]
pub struct ShuttleSnapshot {
    pub cytosol: NadPool,
    pub matrix: NadPool,
    pub quinone_mol: f64,
    pub quinol_mol: f64,
    pub mas_extent_mol: f64,
    pub glycerol_extent_mol: f64,
    pub quinol_oxidation_extent_mol: f64,
    pub mas_mol_s: f64,
    pub glycerol_mol_s: f64,
    pub quinol_oxidation_mol_s: f64,
}
impl RedoxShuttles {
    pub fn validate(self) -> Result<(), &'static str> {
        self.cytosol.validate()?;
        self.matrix.validate()?;
        if ![
            self.quinone_mol,
            self.quinol_mol,
            self.mas_max_mol_s,
            self.glycerol_max_mol_s,
            self.quinol_oxidation_max_mol_s,
        ]
        .iter()
        .all(|v| v.is_finite() && *v >= 0.0)
            || ![
                self.redox_scale_mol_m3,
                self.proton_scale_mol_m3,
                self.oxygen_half_mol_m3,
            ]
            .iter()
            .all(|v| v.is_finite() && *v > 0.0)
        {
            return Err("invalid shuttle parameters");
        }
        Ok(())
    }
    /// Pathway extents G,T,NAD/FAD oxidation,LDH; then signed MAS, forward GPS/Qox.
    pub fn after(
        self,
        initial: FuelPools,
        e: [f64; 5],
        shuttle: [f64; 3],
    ) -> Result<(FuelPools, ShuttleSnapshot), &'static str> {
        self.validate()?;
        initial.validate()?;
        if initial.nad != 0.0 || initial.nadh != 0.0 {
            return Err("legacy NAD pools must be zero with explicit redox compartments");
        }
        if e.iter().any(|v| !v.is_finite() || *v < 0.0)
            || shuttle.iter().any(|v| !v.is_finite())
            || shuttle[1..].iter().any(|v| *v < 0.0)
        {
            return Err("invalid redox extents");
        }
        let [a, b, q] = shuttle;
        let (fuel, mut state) = self.after_sources(initial, e, [a, b, a, b], q)?;
        state.mas_extent_mol = a;
        state.glycerol_extent_mol = b;
        Ok((fuel, state))
    }
    /// Separate MDH1/GPD1 consumption from MDH2/GPD2 production.
    pub(crate) fn after_sources(
        self,
        initial: FuelPools,
        e: [f64; 5],
        sources: [f64; 4],
        q: f64,
    ) -> Result<(FuelPools, ShuttleSnapshot), &'static str> {
        self.validate()?;
        initial.validate()?;
        if initial.nad != 0.0
            || initial.nadh != 0.0
            || e.iter().any(|v| !v.is_finite() || *v < 0.0)
            || sources.iter().any(|v| !v.is_finite())
            || !q.is_finite()
            || q < 0.0
        {
            return Err("invalid enzyme redox sources");
        }
        let [g, t, n, f, l] = e;
        let [mdh1, gpd1, mdh2, gpd2] = sources;
        let c = NadPool {
            nad: self.cytosol.nad - 2.0 * g + l + mdh1 + gpd1,
            nadh: self.cytosol.nadh + 2.0 * g - l - mdh1 - gpd1,
        };
        let m = NadPool {
            nad: self.matrix.nad - 4.0 * t + n - mdh2,
            nadh: self.matrix.nadh + 4.0 * t - n + mdh2,
        };
        c.validate()?;
        m.validate()?;
        let s = ShuttleSnapshot {
            cytosol: c,
            matrix: m,
            quinone_mol: self.quinone_mol - gpd2 + q,
            quinol_mol: self.quinol_mol + gpd2 - q,
            mas_extent_mol: 0.0,
            glycerol_extent_mol: 0.0,
            quinol_oxidation_extent_mol: q,
            mas_mol_s: 0.0,
            glycerol_mol_s: 0.0,
            quinol_oxidation_mol_s: 0.0,
        };
        if ![s.quinone_mol, s.quinol_mol]
            .iter()
            .all(|v| v.is_finite() && *v >= 0.0)
        {
            return Err("quinone reserve depleted");
        }
        let fuel = FuelPools {
            glucose: initial.glucose - g,
            pyruvate: initial.pyruvate + 2.0 * g - t - l,
            lactate: initial.lactate + l,
            oxygen: initial.oxygen - 0.5 * (n + f + q),
            carbon_dioxide: initial.carbon_dioxide + 3.0 * t,
            nad: c.nad + m.nad,
            nadh: c.nadh + m.nadh,
            fad: initial.fad - t + f,
            fadh2: initial.fadh2 + t - f,
        };
        fuel.validate()?;
        Ok((fuel, s))
    }
    #[allow(clippy::too_many_arguments)]
    pub fn rates(
        self,
        s: ShuttleSnapshot,
        c: MolarPools,
        m: MolarPools,
        volumes: [f64; 2],
        ims_h: f64,
        psi: f64,
        oxygen: f64,
        q_drive: f64,
    ) -> Result<[f64; 3], &'static str> {
        self.validate()?;
        c.validate()?;
        m.validate()?;
        s.cytosol.validate()?;
        s.matrix.validate()?;
        let [vc, vm] = volumes;
        if ![vc, vm].iter().all(|v| v.is_finite() && *v > 0.0)
            || ![ims_h, oxygen, s.quinone_mol, s.quinol_mol]
                .iter()
                .all(|v| v.is_finite() && *v >= 0.0)
            || !psi.is_finite()
            || !q_drive.is_finite()
            || !(0.0..=1.0).contains(&q_drive)
        {
            return Err("invalid shuttle rate input");
        }
        let ln = |amount: f64, volume: f64, scale: f64| -> Result<f64, &'static str> {
            let concentration = amount / volume;
            if !concentration.is_finite() {
                return Err("shuttle concentration overflow");
            }
            Ok(concentration.ln() - scale.ln())
        };
        let k = self.redox_scale_mol_m3;
        let kh = self.proton_scale_mol_m3;
        let lf = ln(s.cytosol.nadh, vc, k)?
            + ln(s.matrix.nad, vm, k)?
            + ln(c.protons, vc, kh)?
            + (ims_h.ln() - kh.ln());
        let lr =
            ln(s.cytosol.nad, vc, k)? + ln(s.matrix.nadh, vm, k)? + 2.0 * ln(m.protons, vm, kh)?;
        let electrical =
            FARADAY_C_MOL * psi / (crate::constants::GAS_CONSTANT_J_MOL_K * HH_SQUID_TEMPERATURE_K);
        if !electrical.is_finite() {
            return Err("shuttle potential overflow");
        }
        let sigmoid = |v: f64| {
            if v >= 0.0 {
                1.0 / (1.0 + (-v).exp())
            } else {
                let e = v.exp();
                e / (1.0 + e)
            }
        };
        let scale = 0.0_f64.max(lf).max(lr);
        let forward = (lf - scale).exp();
        let reverse = (lr - scale).exp();
        let mas = self.mas_max_mol_s
            * (sigmoid(electrical) * forward - sigmoid(-electrical) * reverse)
            / ((-scale).exp() + forward + reverse);
        let sat = |amount: f64, volume: f64, half: f64| -> Result<f64, &'static str> {
            let concentration = amount / volume;
            if !concentration.is_finite() {
                return Err("shuttle concentration overflow");
            }
            Ok(if concentration == 0.0 {
                0.0
            } else {
                1.0 / (1.0 + half / concentration)
            })
        };
        let gps = self.glycerol_max_mol_s
            * sat(s.cytosol.nadh, vc, k)?
            * sat(s.quinone_mol, vm, k)?
            * sat(c.protons, vc, 1e-6)?;
        let qox = self.quinol_oxidation_max_mol_s
            * sat(s.quinol_mol, vm, k)?
            * sat(oxygen, vm, self.oxygen_half_mol_m3)?
            * q_drive;
        if ![mas, gps, qox].iter().all(|v| v.is_finite()) {
            return Err("shuttle rate overflow");
        }
        Ok([mas, gps, qox])
    }
}
