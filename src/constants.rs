//! SI constants, rounded where appropriate (CODATA 2022).
pub const ELEMENTARY_CHARGE_C: f64 = 1.602_176_634e-19;
pub const ELECTRON_MASS_KG: f64 = 9.109_383_713_9e-31;
pub const PROTON_MASS_KG: f64 = 1.672_621_925_95e-27;
pub const NEUTRON_MASS_KG: f64 = 1.674_927_5e-27;
pub const BOHR_RADIUS_M: f64 = 5.291_772_105_44e-11;
pub const HYDROGEN_IONIZATION_EV: f64 = 13.598_434_599_702;
pub const EPSILON_0: f64 = 8.854_187_818_8e-12;
pub const COULOMB_K: f64 = 1.0 / (4.0 * std::f64::consts::PI * EPSILON_0);
pub const PLANCK_J_S: f64 = 6.626_070_15e-34;
pub const HBAR: f64 = PLANCK_J_S / (2.0 * std::f64::consts::PI);
pub const LIGHT_SPEED: f64 = 299_792_458.0;
