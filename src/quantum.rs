//! Isolated, nonrelativistic hydrogen (protium); reduced mass; 1s/2s subspace.
//! Coherent evolution only, not a photon absorption/emission or chemistry solver.
use crate::constants::*;
pub fn reduced_mass_kg() -> f64 {
    ELECTRON_MASS_KG * PROTON_MASS_KG / (ELECTRON_MASS_KG + PROTON_MASS_KG)
}
pub fn radius_m() -> f64 {
    HBAR * HBAR / (reduced_mass_kg() * COULOMB_K * ELEMENTARY_CHARGE_C.powi(2))
}
pub fn energy_j(n: u32) -> Result<f64, &'static str> {
    if n == 0 {
        return Err("n must be positive");
    }
    let a = radius_m();
    Ok(-COULOMB_K * ELEMENTARY_CHARGE_C.powi(2) / (2.0 * a * f64::from(n).powi(2)))
}
pub fn energy_ev(n: u32) -> Result<f64, &'static str> {
    Ok(energy_j(n)? / ELEMENTARY_CHARGE_C)
}
pub fn transition_energy_ev(from: u32, to: u32) -> Result<f64, &'static str> {
    Ok(energy_ev(to)? - energy_ev(from)?)
}
fn orbitals(r: f64) -> Result<(f64, f64), &'static str> {
    if !r.is_finite() || r < 0.0 {
        return Err("invalid radius");
    }
    let a = radius_m();
    let x = r / a;
    if x > 700.0 {
        return Ok((0.0, 0.0));
    }
    let c = 1.0 / (std::f64::consts::PI * a.powi(3)).sqrt();
    Ok((
        c * (-x).exp(),
        c * (2.0 - x) * (-x / 2.0).exp() / (4.0 * 2.0_f64.sqrt()),
    ))
}
/// Initial coefficients real, c1^2+c2^2=1. Time evolution introduces relative phase.
#[derive(Debug, Clone, Copy)]
pub struct HydrogenState {
    c1: f64,
    c2: f64,
}
impl HydrogenState {
    pub fn new(c1: f64, c2: f64) -> Result<Self, &'static str> {
        if !c1.is_finite() || !c2.is_finite() || (c1 * c1 + c2 * c2 - 1.0).abs() > 1e-12 {
            return Err("coefficients must be normalized");
        }
        Ok(Self { c1, c2 })
    }
    pub fn density_per_m3(self, r: f64, t: f64) -> Result<f64, &'static str> {
        if !t.is_finite() || t < 0.0 {
            return Err("invalid time");
        }
        let (a, b) = orbitals(r)?;
        let phase = (energy_j(2)? - energy_j(1)?) * t / HBAR;
        if !phase.is_finite() {
            return Err("phase overflow");
        }
        let x = self.c1 * a;
        let y = self.c2 * b;
        Ok((x + y * phase.cos()).powi(2) + (y * phase.sin()).powi(2))
    }
    pub fn radial_density_per_m(self, r: f64, t: f64) -> Result<f64, &'static str> {
        let d = self.density_per_m3(r, t)?;
        if d == 0.0 {
            return Ok(0.0);
        }
        Ok(4.0 * std::f64::consts::PI * r * r * d)
    }
    pub fn expected_energy_ev(self) -> f64 {
        self.c1.powi(2) * energy_ev(1).expect("n = 1 is a valid level")
            + self.c2.powi(2) * energy_ev(2).expect("n = 2 is a valid level")
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn energies() {
        assert!((energy_ev(1).unwrap() + 13.5983).abs() < 0.001);
        assert!((transition_energy_ev(1, 2).unwrap() - 10.1987).abs() < 0.001);
        assert!(energy_ev(0).is_err());
    }
    #[test]
    fn stationary() {
        let s = HydrogenState::new(1., 0.).unwrap();
        let r = radius_m();
        assert_eq!(
            s.density_per_m3(r, 0.).unwrap(),
            s.density_per_m3(r, 1e-15).unwrap()
        );
    }
    #[test]
    fn superposition_normalized() {
        let s = HydrogenState::new(0.6, 0.8).unwrap();
        let dr = radius_m() / 500.;
        for t in [0., 1e-16, 2e-16] {
            let sum: f64 = (0..20000)
                .map(|i| {
                    s.radial_density_per_m((f64::from(i) + 0.5) * dr, t)
                        .unwrap()
                        * dr
                })
                .sum();
            assert!((sum - 1.).abs() < 1e-6);
        }
    }
    #[test]
    fn coherent_density_changes() {
        let s = HydrogenState::new(0.6, 0.8).unwrap();
        assert_ne!(
            s.density_per_m3(radius_m(), 0.).unwrap(),
            s.density_per_m3(radius_m(), 1e-16).unwrap()
        );
    }
    #[test]
    fn reject_invalid() {
        assert!(HydrogenState::new(1., 1.).is_err());
        assert!(HydrogenState::new(1., 0.)
            .unwrap()
            .density_per_m3(-1., 0.)
            .is_err());
    }
}
