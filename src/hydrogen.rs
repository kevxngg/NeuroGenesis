//! Analytical nonrelativistic hydrogen 1s model, fixed nucleus approximation.
use crate::constants::{BOHR_RADIUS_M, HYDROGEN_IONIZATION_EV};

/// Radial probability density per metre, not the 3D density per cubic metre.
pub fn radial_density_per_m(r_m: f64) -> Result<f64, &'static str> {
    if !r_m.is_finite() || r_m < 0.0 {
        return Err("radius must be finite and nonnegative");
    }
    let x = r_m / BOHR_RADIUS_M;
    // Exponential tail is numerically negligible; avoid inf * 0.
    if x > 400.0 {
        return Ok(0.0);
    }
    Ok(4.0 * x * x * (-2.0 * x).exp() / BOHR_RADIUS_M)
}

/// Experimental reference, not a quantum dynamics simulation.
pub fn ionization_energy_ev() -> f64 {
    HYDROGEN_IONIZATION_EV
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn radial_peak() {
        let p = radial_density_per_m(BOHR_RADIUS_M).unwrap();
        assert!(p > radial_density_per_m(0.9 * BOHR_RADIUS_M).unwrap());
        assert!(p > radial_density_per_m(1.1 * BOHR_RADIUS_M).unwrap());
    }
    #[test]
    fn normalized_radial_density() {
        let dr = BOHR_RADIUS_M / 1000.0;
        let integral: f64 = (0..20000)
            .map(|i| radial_density_per_m((f64::from(i) + 0.5) * dr).unwrap() * dr)
            .sum();
        assert!((integral - 1.0).abs() < 1e-7);
    }
    #[test]
    fn invalid_radius() {
        assert!(radial_density_per_m(-1.0).is_err());
        assert!(radial_density_per_m(f64::NAN).is_err());
    }
}
