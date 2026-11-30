//! Reduced fuel/redox pathways, not individual glycolytic enzymes or ETC complexes.
//! All amounts are mol; rates mol/s. Oxidative yields lump ETC and ATP synthesis.
use crate::{
    chemistry::{Reaction, Species, Term},
    metabolism::MolarPools,
};

#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct FuelPools {
    pub glucose: f64,
    pub pyruvate: f64,
    pub lactate: f64,
    pub oxygen: f64,
    pub carbon_dioxide: f64,
    pub nad: f64,
    pub nadh: f64,
    pub fad: f64,
    pub fadh2: f64,
}
impl FuelPools {
    pub fn validate(self) -> Result<(), &'static str> {
        if [
            self.glucose,
            self.pyruvate,
            self.lactate,
            self.oxygen,
            self.carbon_dioxide,
            self.nad,
            self.nadh,
            self.fad,
            self.fadh2,
        ]
        .iter()
        .all(|x| x.is_finite() && *x >= 0.0)
        {
            Ok(())
        } else {
            Err("negative or nonfinite fuel/redox pool")
        }
    }
    pub fn after(self, extents: [f64; 5]) -> Result<Self, &'static str> {
        if extents.iter().any(|v| !v.is_finite() || *v < 0.0) {
            return Err("invalid pathway extent");
        }
        let [g, t, n, f, l] = extents;
        let result = Self {
            glucose: self.glucose - g,
            pyruvate: self.pyruvate + 2.0 * g - t - l,
            lactate: self.lactate + l,
            oxygen: self.oxygen - 0.5 * (n + f),
            carbon_dioxide: self.carbon_dioxide + 3.0 * t,
            nad: self.nad - 2.0 * g - 4.0 * t + n + l,
            nadh: self.nadh + 2.0 * g + 4.0 * t - n - l,
            fad: self.fad - t + f,
            fadh2: self.fadh2 + t - f,
        };
        result.validate()?;
        Ok(result)
    }
}

/// Finite intracellular binding sites B + H+ <=> BH+, equilibrated algebraically.
/// The invariant core of B is not metabolized. Kd is mol/m3, total sites mol.
#[derive(Debug, Clone, Copy)]
pub struct ProtonBuffer {
    pub total_mol: f64,
    pub dissociation_mol_m3: f64,
}
impl Default for ProtonBuffer {
    fn default() -> Self {
        Self {
            total_mol: 0.0,
            dissociation_mol_m3: 1e-4,
        }
    }
}
impl ProtonBuffer {
    pub fn validate(self) -> Result<(), &'static str> {
        if !self.total_mol.is_finite()
            || self.total_mol < 0.0
            || !self.dissociation_mol_m3.is_finite()
            || self.dissociation_mol_m3 <= 0.0
        {
            Err("invalid finite proton buffer")
        } else {
            Ok(())
        }
    }
    pub fn initial_bound_mol(
        self,
        initial_free_mol: f64,
        volume: f64,
    ) -> Result<f64, &'static str> {
        self.validate()?;
        if !initial_free_mol.is_finite()
            || initial_free_mol < 0.0
            || !volume.is_finite()
            || volume <= 0.0
        {
            return Err("invalid proton/volume input");
        }
        if self.total_mol == 0.0 || initial_free_mol == 0.0 {
            return Ok(0.0);
        }
        let h = initial_free_mol / volume;
        let bound = self.total_mol / (1.0 + self.dissociation_mol_m3 / h);
        if h.is_finite() && bound.is_finite() {
            Ok(bound)
        } else {
            Err("buffer concentration overflow")
        }
    }
    /// raw_free_mol includes net reaction proton changes before redistribution.
    pub fn equilibrate(
        self,
        raw_free_mol: f64,
        initial_free_mol: f64,
        volume: f64,
    ) -> Result<(f64, f64), &'static str> {
        let initial_bound = self.initial_bound_mol(initial_free_mol, volume)?;
        let total = raw_free_mol + initial_bound;
        if !total.is_finite() || total < 0.0 {
            return Err("proton and buffer reserve depleted");
        }
        if self.total_mol == 0.0 {
            return Ok((total, 0.0));
        }
        let h_total = total / volume;
        let sites = self.total_mol / volume;
        let kd = self.dissociation_mol_m3;
        let b = kd + sites - h_total;
        let discriminant = (b * b + 4.0 * kd * h_total).sqrt();
        let h = if h_total == 0.0 {
            0.0
        } else if b >= 0.0 {
            2.0 * kd * h_total / (discriminant + b)
        } else {
            (discriminant - b) / 2.0
        };
        let free = h * volume;
        let bound = if h == 0.0 {
            0.0
        } else {
            self.total_mol / (1.0 + kd / h)
        };
        if ![h_total, sites, discriminant, free, bound]
            .iter()
            .all(|x| x.is_finite() && *x >= 0.0)
        {
            return Err("buffer equilibrium overflow");
        }
        Ok((free, bound))
    }
}

#[derive(Debug, Clone, Copy)]
pub struct FuelKinetics {
    pub glycolysis_max_mol_m3_s: f64,
    pub tca_max_mol_m3_s: f64,
    pub nad_respiration_max_mol_m3_s: f64,
    pub fad_respiration_max_mol_m3_s: f64,
    pub lactate_max_mol_m3_s: f64,
    pub substrate_half_mol_m3: f64,
    pub oxygen_half_mol_m3: f64,
    pub atp_priming_half_mol_m3: f64,
    pub proton_half_mol_m3: f64,
    pub nad_atp_yield: f64,
    pub fad_atp_yield: f64,
}
impl Default for FuelKinetics {
    fn default() -> Self {
        Self {
            glycolysis_max_mol_m3_s: 0.0,
            tca_max_mol_m3_s: 0.0,
            nad_respiration_max_mol_m3_s: 0.0,
            fad_respiration_max_mol_m3_s: 0.0,
            lactate_max_mol_m3_s: 0.0,
            substrate_half_mol_m3: 0.1,
            oxygen_half_mol_m3: 0.01,
            atp_priming_half_mol_m3: 0.001,
            proton_half_mol_m3: 1e-6,
            nad_atp_yield: 2.5,
            fad_atp_yield: 1.5,
        }
    }
}
impl FuelKinetics {
    pub fn validate(self) -> Result<(), &'static str> {
        if ![
            self.glycolysis_max_mol_m3_s,
            self.tca_max_mol_m3_s,
            self.nad_respiration_max_mol_m3_s,
            self.fad_respiration_max_mol_m3_s,
            self.lactate_max_mol_m3_s,
        ]
        .iter()
        .all(|x| x.is_finite() && *x >= 0.0)
            || ![
                self.substrate_half_mol_m3,
                self.oxygen_half_mol_m3,
                self.atp_priming_half_mol_m3,
                self.proton_half_mol_m3,
            ]
            .iter()
            .all(|x| x.is_finite() && *x > 0.0)
            || !self.nad_atp_yield.is_finite()
            || !(0.0..=2.5).contains(&self.nad_atp_yield)
            || !self.fad_atp_yield.is_finite()
            || !(0.0..=1.5).contains(&self.fad_atp_yield)
        {
            return Err("invalid effective fuel kinetics or oxidative yield");
        }
        Ok(())
    }
    pub fn atp_from_extents(self, e: [f64; 5]) -> f64 {
        2.0 * e[0] + e[1] + self.nad_atp_yield * e[2] + self.fad_atp_yield * e[3]
    }
    pub fn rates(self, p: MolarPools, f: FuelPools, volume: f64) -> Result<[f64; 5], &'static str> {
        self.validate()?;
        p.validate()?;
        f.validate()?;
        if !volume.is_finite() || volume <= 0.0 {
            return Err("invalid metabolic compartment volume");
        }
        let sat = |amount: f64, half: f64| -> Result<f64, &'static str> {
            let c = amount / volume;
            if !c.is_finite() {
                return Err("metabolic concentration overflow");
            }
            Ok(if c == 0.0 {
                0.0
            } else {
                1.0 / (1.0 + half / c)
            })
        };
        let k = self.substrate_half_mol_m3;
        let adp = sat(p.adp, k)?;
        let pi = sat(p.phosphate, k)?;
        let h = sat(p.protons, self.proton_half_mol_m3)?;
        let water = sat(p.water, 1.0)?;
        let oxygen = sat(f.oxygen, self.oxygen_half_mol_m3)?;
        let gly = self.glycolysis_max_mol_m3_s
            * volume
            * sat(f.glucose, k)?
            * sat(f.nad, k)?.powi(2)
            * adp.powi(2)
            * pi.powi(2)
            * sat(p.atp, self.atp_priming_half_mol_m3)?;
        let tca = self.tca_max_mol_m3_s
            * volume
            * sat(f.pyruvate, k)?
            * sat(f.nad, k)?.powi(4)
            * sat(f.fad, k)?
            * adp
            * pi
            * water.powi(2);
        let n = self.nad_respiration_max_mol_m3_s
            * volume
            * sat(f.nadh, k)?
            * oxygen
            * h
            * if self.nad_atp_yield > 0.0 {
                adp * pi
            } else {
                1.0
            };
        let ff = self.fad_respiration_max_mol_m3_s
            * volume
            * sat(f.fadh2, k)?
            * oxygen
            * if self.fad_atp_yield > 0.0 {
                adp * pi * h
            } else {
                1.0
            };
        let lactate =
            self.lactate_max_mol_m3_s * volume * sat(f.pyruvate, k)? * sat(f.nadh, k)? * h;
        let result = [gly, tca, n, ff, lactate];
        if result.iter().all(|x| x.is_finite() && *x >= 0.0) {
            Ok(result)
        } else {
            Err("pathway rate overflow")
        }
    }
}

#[derive(Debug, Clone, Copy, Default)]
pub struct Bioenergetics {
    pub initial: FuelPools,
    pub kinetics: FuelKinetics,
    pub buffer: ProtonBuffer,
}
impl Bioenergetics {
    pub fn validate(self) -> Result<(), &'static str> {
        self.initial.validate()?;
        self.kinetics.validate()?;
        self.buffer.validate()
    }
}

/// Integer-scaled, atom/isotope/charge-balanced equations at default yields.
/// Order: glycolysis, PDH+TCA, NADH-linked OXPHOS, FADH2-linked OXPHOS, LDH.
pub fn balanced_reactions() -> Result<Vec<Reaction>, &'static str> {
    let mol = |id: &str, c: u64, h: u64, n: u64, o: u64, p: u64, q: i32| {
        let atoms: Vec<_> = [(6, 6, c), (1, 0, h), (7, 7, n), (8, 8, o), (15, 16, p)]
            .into_iter()
            .filter(|x| x.2 > 0)
            .collect();
        Species::new(id, &atoms, q)
    };
    let glucose = mol("glucose", 6, 12, 0, 6, 0, 0)?;
    let pyr = mol("pyruvate", 3, 3, 0, 3, 0, -1)?;
    let lac = mol("lactate", 3, 5, 0, 3, 0, -1)?;
    let co2 = mol("CO2", 1, 0, 0, 2, 0, 0)?;
    let o2 = mol("O2", 0, 0, 0, 2, 0, 0)?;
    let water = mol("water", 0, 2, 0, 1, 0, 0)?;
    let h = mol("H+", 0, 1, 0, 0, 0, 1)?;
    let atp = mol("ATP4-", 10, 12, 5, 13, 3, -4)?;
    let adp = mol("ADP3-", 10, 12, 5, 10, 2, -3)?;
    let pi = mol("HPO4--", 0, 1, 0, 4, 1, -2)?;
    let nad = mol("NAD-", 21, 26, 7, 14, 2, -1)?;
    let nadh = mol("NADH--", 21, 27, 7, 14, 2, -2)?;
    let fad = mol("FAD--", 27, 31, 9, 15, 2, -2)?;
    let fadh = mol("FADH2--", 27, 33, 9, 15, 2, -2)?;
    let term = |s: &Species, c| Term {
        species: s.clone(),
        coefficient: c,
    };
    Ok(vec![
        Reaction::new(
            vec![
                term(&glucose, 1),
                term(&adp, 2),
                term(&pi, 2),
                term(&nad, 2),
            ],
            vec![
                term(&pyr, 2),
                term(&atp, 2),
                term(&nadh, 2),
                term(&h, 2),
                term(&water, 2),
            ],
        )?,
        Reaction::new(
            vec![
                term(&pyr, 1),
                term(&nad, 4),
                term(&fad, 1),
                term(&adp, 1),
                term(&pi, 1),
                term(&water, 2),
            ],
            vec![
                term(&co2, 3),
                term(&nadh, 4),
                term(&fadh, 1),
                term(&atp, 1),
                term(&h, 2),
            ],
        )?,
        Reaction::new(
            vec![
                term(&nadh, 2),
                term(&h, 7),
                term(&o2, 1),
                term(&adp, 5),
                term(&pi, 5),
            ],
            vec![term(&nad, 2), term(&water, 7), term(&atp, 5)],
        )?,
        Reaction::new(
            vec![
                term(&fadh, 2),
                term(&h, 3),
                term(&o2, 1),
                term(&adp, 3),
                term(&pi, 3),
            ],
            vec![term(&fad, 2), term(&water, 5), term(&atp, 3)],
        )?,
        Reaction::new(
            vec![term(&pyr, 1), term(&nadh, 1), term(&h, 1)],
            vec![term(&lac, 1), term(&nad, 1)],
        )?,
    ])
}
