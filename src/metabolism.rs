//! Prescribed Na/K pump cycles with explicit molecular inventories and ATP cost.
//! Stoichiometry only: no enzyme kinetics, Mg binding, pH buffer or free-energy law.
use crate::{
    chemistry::{Inventory, Reaction, Species, Term},
    constants::ELEMENTARY_CHARGE_C,
    electrochemistry::IonGradient,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PumpPools {
    pub sodium_inside: u64,
    pub sodium_outside: u64,
    pub potassium_inside: u64,
    pub potassium_outside: u64,
    pub atp: u64,
    pub adp: u64,
    pub phosphate: u64,
    pub water: u64,
    pub protons: u64,
}

#[derive(Debug, Clone, Copy)]
pub struct PumpTransfer {
    cycles: u32,
}

impl PumpTransfer {
    pub fn cycles(self) -> u32 {
        self.cycles
    }
    pub fn sodium_outward(self) -> u64 {
        3 * u64::from(self.cycles)
    }
    pub fn potassium_inward(self) -> u64 {
        2 * u64::from(self.cycles)
    }
    pub fn outward_charge_c(self) -> f64 {
        f64::from(self.cycles) * ELEMENTARY_CHARGE_C
    }
    pub fn mean_outward_current_a_m2(self, dt_s: f64, area_m2: f64) -> Result<f64, &'static str> {
        if !dt_s.is_finite() || dt_s <= 0.0 || !area_m2.is_finite() || area_m2 <= 0.0 {
            return Err("positive finite interval and membrane area required");
        }
        let result = self.outward_charge_c() / dt_s / area_m2;
        if result.is_finite() {
            Ok(result)
        } else {
            Err("pump current overflow")
        }
    }
}

/// Fixed species order: Na_i, Na_o, K_i, K_o, ATP, ADP, phosphate, water, H+.
fn species() -> Result<[Species; 9], &'static str> {
    Ok([
        Species::new("Na+(inside)", &[(11, 12, 1)], 1)?,
        Species::new("Na+(outside)", &[(11, 12, 1)], 1)?,
        Species::new("K+(inside)", &[(19, 20, 1)], 1)?,
        Species::new("K+(outside)", &[(19, 20, 1)], 1)?,
        // Rhea/ChEBI protonation: ATP4- C10H12N5O13P3, ADP3- C10H12N5O10P2.
        Species::new(
            "ATP4-(inside)",
            &[(6, 6, 10), (1, 0, 12), (7, 7, 5), (8, 8, 13), (15, 16, 3)],
            -4,
        )?,
        Species::new(
            "ADP3-(inside)",
            &[(6, 6, 10), (1, 0, 12), (7, 7, 5), (8, 8, 10), (15, 16, 2)],
            -3,
        )?,
        Species::new("HPO4--(inside)", &[(1, 0, 1), (15, 16, 1), (8, 8, 4)], -2)?,
        Species::new("H2O(inside)", &[(1, 0, 2), (8, 8, 1)], 0)?,
        Species::new("H+(inside)", &[(1, 0, 1)], 1)?,
    ])
}

#[derive(Debug, Clone)]
pub struct SodiumPotassiumPump {
    inventory: Inventory,
    species: [Species; 9],
    reaction: Reaction,
}

impl SodiumPotassiumPump {
    pub fn new(pools: PumpPools) -> Result<Self, &'static str> {
        let s = species()?;
        let term = |index: usize, coefficient| Term {
            species: s[index].clone(),
            coefficient,
        };
        // 3 Na_i + 2 K_o + ATP4- + H2O ->
        // 3 Na_o + 2 K_i + ADP3- + HPO4-- + H+.
        // Reaction::new independently verifies every nucleus and the total charge.
        let reaction = Reaction::new(
            vec![term(0, 3), term(3, 2), term(4, 1), term(7, 1)],
            vec![term(1, 3), term(2, 2), term(5, 1), term(6, 1), term(8, 1)],
        )?;
        let counts = [
            pools.sodium_inside,
            pools.sodium_outside,
            pools.potassium_inside,
            pools.potassium_outside,
            pools.atp,
            pools.adp,
            pools.phosphate,
            pools.water,
            pools.protons,
        ];
        let inventory = s.iter().cloned().zip(counts).collect();
        Ok(Self {
            inventory,
            species: s,
            reaction,
        })
    }
    pub fn pools(&self) -> PumpPools {
        let count = |index| self.inventory[&self.species[index]];
        PumpPools {
            sodium_inside: count(0),
            sodium_outside: count(1),
            potassium_inside: count(2),
            potassium_outside: count(3),
            atp: count(4),
            adp: count(5),
            phosphate: count(6),
            water: count(7),
            protons: count(8),
        }
    }
    /// Convert molecule counts to ideal concentrations for specified fixed volumes.
    /// Omitted counterions, buffering and water-volume dynamics must be supplied
    /// by a future cell model; this does not certify compartment electroneutrality.
    pub fn ion_gradients(
        &self,
        inside_volume_m3: f64,
        outside_volume_m3: f64,
    ) -> Result<[IonGradient; 2], &'static str> {
        if ![inside_volume_m3, outside_volume_m3]
            .iter()
            .all(|v| v.is_finite() && *v > 0.0)
        {
            return Err("positive finite compartment volumes required");
        }
        const AVOGADRO_PER_MOL: f64 = 6.022_140_76e23;
        let p = self.pools();
        let concentration = |count: u64, volume: f64| count as f64 / AVOGADRO_PER_MOL / volume;
        Ok([
            IonGradient::new(
                1,
                concentration(p.sodium_inside, inside_volume_m3),
                concentration(p.sodium_outside, outside_volume_m3),
            )?,
            IonGradient::new(
                1,
                concentration(p.potassium_inside, inside_volume_m3),
                concentration(p.potassium_outside, outside_volume_m3),
            )?,
        ])
    }
    /// Amount is prescribed, not inferred from gradients or ATP chemical affinity.
    /// Failure leaves all compartments and metabolites unchanged.
    pub fn cycle(&mut self, cycles: u32) -> Result<PumpTransfer, &'static str> {
        self.reaction.fire(&mut self.inventory, cycles)?;
        Ok(PumpTransfer { cycles })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn pools() -> PumpPools {
        PumpPools {
            sodium_inside: 300,
            sodium_outside: 700,
            potassium_inside: 800,
            potassium_outside: 200,
            atp: 100,
            adp: 0,
            phosphate: 0,
            water: 1000,
            protons: 0,
        }
    }
    #[test]
    fn pump_conserves_each_element_charge_and_adenine_budget() {
        let initial = pools();
        let mut pump = SodiumPotassiumPump::new(initial).unwrap();
        let transfer = pump.cycle(10).unwrap();
        let final_state = pump.pools();
        assert_eq!(final_state.sodium_inside, 270);
        assert_eq!(final_state.sodium_outside, 730);
        assert_eq!(final_state.potassium_inside, 820);
        assert_eq!(final_state.potassium_outside, 180);
        assert_eq!(final_state.atp, 90);
        assert_eq!(final_state.adp, 10);
        assert_eq!(final_state.phosphate, 10);
        assert_eq!(final_state.water, 990);
        assert_eq!(final_state.protons, 10);
        assert_eq!(initial.atp + initial.adp, final_state.atp + final_state.adp);
        assert_eq!(transfer.sodium_outward(), 30);
        assert_eq!(transfer.potassium_inward(), 20);
        // All hydrolysis species remain inside; only 3 Na out - 2 K in crosses.
        assert!((transfer.outward_charge_c() / ELEMENTARY_CHARGE_C - 10.0).abs() < 1e-12);
    }
    #[test]
    fn depleted_resources_prevent_cycles_without_partial_transport() {
        for initial in [
            PumpPools { atp: 0, ..pools() },
            PumpPools {
                water: 0,
                ..pools()
            },
            PumpPools {
                sodium_inside: 2,
                ..pools()
            },
            PumpPools {
                potassium_outside: 1,
                ..pools()
            },
        ] {
            let mut pump = SodiumPotassiumPump::new(initial).unwrap();
            assert!(pump.cycle(1).is_err());
            assert_eq!(pump.pools(), initial);
        }
    }
    #[test]
    fn product_overflow_rolls_back_and_charge_becomes_a_current_density() {
        let initial = PumpPools {
            adp: u64::MAX,
            ..pools()
        };
        let mut pump = SodiumPotassiumPump::new(initial).unwrap();
        assert!(pump.cycle(1).is_err());
        assert_eq!(pump.pools(), initial);
        let transfer = SodiumPotassiumPump::new(pools()).unwrap().cycle(1).unwrap();
        assert!(
            (transfer.mean_outward_current_a_m2(0.001, 1e-10).unwrap() - 1.602176634e-6).abs()
                < 1e-18
        );
        assert!(transfer.mean_outward_current_a_m2(0.0, 1e-10).is_err());
    }
    #[test]
    fn grouping_cycles_does_not_change_the_inventory() {
        let mut grouped = SodiumPotassiumPump::new(pools()).unwrap();
        let mut split = grouped.clone();
        grouped.cycle(10).unwrap();
        for _ in 0..10 {
            split.cycle(1).unwrap();
        }
        assert_eq!(split.pools(), grouped.pools());
    }
    #[test]
    fn pump_updates_concentrations_and_the_nernst_driving_potentials() {
        let mut pump = SodiumPotassiumPump::new(pools()).unwrap();
        let before = pump.ion_gradients(1e-18, 1e-18).unwrap();
        pump.cycle(10).unwrap();
        let after = pump.ion_gradients(1e-18, 1e-18).unwrap();
        assert!(after[0].nernst_v(310.15).unwrap() > before[0].nernst_v(310.15).unwrap());
        assert!(after[1].nernst_v(310.15).unwrap() < before[1].nernst_v(310.15).unwrap());
        assert!(pump.ion_gradients(0.0, 1e-18).is_err());
        assert!(pump.ion_gradients(f64::NAN, 1e-18).is_err());
    }
}
