use crate::constants::*;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Particle {
    Proton,
    Neutron,
    Electron,
}

impl Particle {
    pub fn charge_e(self) -> i32 {
        match self {
            Self::Proton => 1,
            Self::Neutron => 0,
            Self::Electron => -1,
        }
    }
    pub fn charge_c(self) -> f64 {
        f64::from(self.charge_e()) * ELEMENTARY_CHARGE_C
    }
    pub fn mass_kg(self) -> f64 {
        match self {
            Self::Proton => PROTON_MASS_KG,
            Self::Neutron => NEUTRON_MASS_KG,
            Self::Electron => ELECTRON_MASS_KG,
        }
    }
    pub fn spin_quantum_number(self) -> f64 {
        0.5
    }
}
