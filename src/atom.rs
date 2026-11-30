use crate::constants::ELEMENTARY_CHARGE_C;
use crate::particle::Particle;

/// Composition only. Does not establish nuclear/electronic stability.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Nucleus {
    protons: u16,
    neutrons: u16,
}

impl Nucleus {
    pub fn new(protons: u16, neutrons: u16) -> Result<Self, &'static str> {
        if !(1..=118).contains(&protons) {
            return Err("unsupported atomic number");
        }
        Ok(Self { protons, neutrons })
    }
    pub fn atomic_number(self) -> u16 {
        self.protons
    }
    pub fn neutrons(self) -> u16 {
        self.neutrons
    }
    pub fn mass_number(self) -> u32 {
        u32::from(self.protons) + u32::from(self.neutrons)
    }
}

/// Counts only; electron binding, orbital filling and reaction dynamics are not inferred.
/// Zero electrons represents a bare nucleus (fully stripped ion).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AtomicState {
    nucleus: Nucleus,
    electrons: u16,
}

impl AtomicState {
    pub fn new(protons: u16, neutrons: u16, electrons: u16) -> Result<Self, &'static str> {
        Ok(Self {
            nucleus: Nucleus::new(protons, neutrons)?,
            electrons,
        })
    }
    pub fn nucleus(self) -> Nucleus {
        self.nucleus
    }
    pub fn electrons(self) -> u16 {
        self.electrons
    }
    pub fn charge_e(self) -> i32 {
        i32::from(self.nucleus.protons) - i32::from(self.electrons)
    }
    pub fn charge_c(self) -> f64 {
        f64::from(self.charge_e()) * ELEMENTARY_CHARGE_C
    }
    pub fn is_neutral(self) -> bool {
        self.charge_e() == 0
    }
    /// Sum of free particle masses; NOT measured atomic mass (binding energy omitted).
    pub fn free_particle_mass_kg(self) -> f64 {
        f64::from(self.nucleus.protons) * Particle::Proton.mass_kg()
            + f64::from(self.nucleus.neutrons) * Particle::Neutron.mass_kg()
            + f64::from(self.electrons) * Particle::Electron.mass_kg()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn hydrogen_neutral() {
        let h = AtomicState::new(1, 0, 1).unwrap();
        assert!(h.is_neutral());
        assert_eq!(h.nucleus().mass_number(), 1);
    }
    #[test]
    fn deuterium() {
        assert_eq!(
            AtomicState::new(1, 1, 1).unwrap().nucleus().mass_number(),
            2
        );
    }
    #[test]
    fn sodium_ion() {
        assert_eq!(AtomicState::new(11, 12, 10).unwrap().charge_e(), 1);
    }
    #[test]
    fn chloride_ion() {
        assert_eq!(AtomicState::new(17, 18, 18).unwrap().charge_e(), -1);
    }
    #[test]
    fn calcium_ion() {
        assert_eq!(AtomicState::new(20, 20, 18).unwrap().charge_e(), 2);
    }
    #[test]
    fn reject_unknown_element() {
        assert!(AtomicState::new(0, 0, 1).is_err());
        assert!(AtomicState::new(119, 0, 1).is_err());
    }
    #[test]
    fn charges_cancel() {
        assert_eq!(
            Particle::Proton.charge_c() + Particle::Electron.charge_c(),
            0.0
        );
    }
}
