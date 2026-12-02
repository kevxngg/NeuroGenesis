//! SI constants, rounded where appropriate (CODATA 2022).
pub const ELEMENTARY_CHARGE_C: f64 = 1.602_176_634e-19;
/// Avogadro constant (mol^-1), exact since the 2019 SI (CODATA 2018 and 2022).
pub const AVOGADRO_PER_MOL: f64 = 6.022_140_76e23;
/// Boltzmann constant (J/K), exact since the 2019 SI.
pub const BOLTZMANN_J_K: f64 = 1.380_649e-23;
/// Molar gas constant N_A k (J mol^-1 K^-1), exact; written to the 15
/// significant digits every module used before centralization, so results are
/// bit-identical (not recomputed as a product, which could change the last bit).
pub const GAS_CONSTANT_J_MOL_K: f64 = 8.314_462_618_153_24;
/// Faraday constant N_A e (C/mol), exact; same expression as before.
pub const FARADAY_C_MOL: f64 = AVOGADRO_PER_MOL * ELEMENTARY_CHARGE_C;

/// Thermal voltage k T / e (V) at `temperature_k`. Same operation order as the
/// expression it replaces (k * T / e), so results are bit-identical.
pub fn thermal_voltage_v(temperature_k: f64) -> f64 {
    BOLTZMANN_J_K * temperature_k / ELEMENTARY_CHARGE_C
}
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

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn thermal_voltage_is_bit_identical_to_the_replaced_expression() {
        for t in [279.45, 297.15, 310.15] {
            assert_eq!(
                thermal_voltage_v(t).to_bits(),
                (1.380649e-23 * t / ELEMENTARY_CHARGE_C).to_bits()
            );
        }
    }
}
