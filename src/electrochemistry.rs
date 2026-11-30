//! Ideal dilute-solution electrochemistry, SI units; V = inside minus outside.
use crate::{atom::AtomicState, constants::ELEMENTARY_CHARGE_C};
const BOLTZMANN_J_K: f64 = 1.380_649e-23;

#[derive(Debug, Clone, Copy)]
pub struct IonGradient {
    valence: i8,
    inside_mol_m3: f64,
    outside_mol_m3: f64,
}

impl IonGradient {
    pub fn new(valence: i8, inside_mol_m3: f64, outside_mol_m3: f64) -> Result<Self, &'static str> {
        if valence == 0
            || ![inside_mol_m3, outside_mol_m3]
                .iter()
                .all(|c| c.is_finite() && *c > 0.0)
        {
            return Err("nonzero charge and finite positive concentrations required");
        }
        Ok(Self {
            valence,
            inside_mol_m3,
            outside_mol_m3,
        })
    }
    /// Inherit integer charge from atomic composition; does not establish binding.
    pub fn from_atom(
        atom: AtomicState,
        inside_mol_m3: f64,
        outside_mol_m3: f64,
    ) -> Result<Self, &'static str> {
        Self::new(
            i8::try_from(atom.charge_e()).map_err(|_| "charge outside ion model")?,
            inside_mol_m3,
            outside_mol_m3,
        )
    }
    pub fn valence(self) -> i8 {
        self.valence
    }
    pub fn inside_mol_m3(self) -> f64 {
        self.inside_mol_m3
    }
    pub fn outside_mol_m3(self) -> f64 {
        self.outside_mol_m3
    }
    pub fn nernst_v(self, temperature_k: f64) -> Result<f64, &'static str> {
        let thermal = thermal_voltage(temperature_k)?;
        let voltage = thermal / f64::from(self.valence)
            * (self.outside_mol_m3.ln() - self.inside_mol_m3.ln());
        if voltage.is_finite() {
            Ok(voltage)
        } else {
            Err("Nernst overflow")
        }
    }
}

fn thermal_voltage(temperature_k: f64) -> Result<f64, &'static str> {
    if !temperature_k.is_finite() || temperature_k <= 0.0 {
        return Err("invalid absolute temperature");
    }
    let thermal = (BOLTZMANN_J_K / ELEMENTARY_CHARGE_C) * temperature_k;
    if thermal.is_finite() {
        Ok(thermal)
    } else {
        Err("thermal voltage overflow")
    }
}

/// Constant-field zero-current voltage, monovalent ions only. Permeabilities
/// share units (m/s); common scaling cancels. No calcium insertion in this formula.
pub fn ghk_voltage_v(ions: &[(IonGradient, f64)], temperature_k: f64) -> Result<f64, &'static str> {
    let thermal = thermal_voltage(temperature_k)?;
    if ions.is_empty()
        || ions
            .iter()
            .any(|(ion, p)| ion.valence.abs_diff(0) != 1 || !p.is_finite() || *p < 0.0)
    {
        return Err("GHK voltage requires monovalent ions and nonnegative finite permeabilities");
    }
    let p_scale = ions.iter().map(|(_, p)| *p).fold(0.0, f64::max);
    let c_scale = ions
        .iter()
        .map(|(ion, _)| ion.inside_mol_m3.max(ion.outside_mol_m3))
        .fold(0.0, f64::max);
    if p_scale == 0.0 {
        return Err("at least one permeant ion required");
    }
    let (mut numerator, mut denominator) = (0.0, 0.0);
    for (ion, p) in ions {
        let (top, bottom) = if ion.valence > 0 {
            (ion.outside_mol_m3, ion.inside_mol_m3)
        } else {
            (ion.inside_mol_m3, ion.outside_mol_m3)
        };
        numerator += (p / p_scale) * (top / c_scale);
        denominator += (p / p_scale) * (bottom / c_scale);
    }
    let voltage = thermal * (numerator.ln() - denominator.ln());
    if voltage.is_finite() {
        Ok(voltage)
    } else {
        Err("GHK numerical range exceeded")
    }
}

/// Exact passive exchange between fixed-volume well-mixed compartments for an
/// uncharged tracer. It is not ion flux through an electrically charged membrane.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TracerExchange {
    inside_mol: f64,
    outside_mol: f64,
    inside_volume_m3: f64,
    outside_volume_m3: f64,
}

impl TracerExchange {
    pub fn new(
        inside_mol: f64,
        outside_mol: f64,
        inside_volume_m3: f64,
        outside_volume_m3: f64,
    ) -> Result<Self, &'static str> {
        if ![inside_mol, outside_mol]
            .iter()
            .all(|n| n.is_finite() && *n >= 0.0)
            || ![inside_volume_m3, outside_volume_m3]
                .iter()
                .all(|v| v.is_finite() && *v > 0.0)
            || !(inside_mol + outside_mol).is_finite()
            || !(inside_volume_m3 + outside_volume_m3).is_finite()
        {
            return Err("invalid compartment state");
        }
        Ok(Self {
            inside_mol,
            outside_mol,
            inside_volume_m3,
            outside_volume_m3,
        })
    }
    pub fn inside_mol(self) -> f64 {
        self.inside_mol
    }
    pub fn outside_mol(self) -> f64 {
        self.outside_mol
    }
    pub fn step(&mut self, conductance_m3_s: f64, dt_s: f64) -> Result<(), &'static str> {
        if !conductance_m3_s.is_finite()
            || conductance_m3_s < 0.0
            || !dt_s.is_finite()
            || dt_s <= 0.0
        {
            return Err("invalid exchange rate or timestep");
        }
        if conductance_m3_s == 0.0 {
            return Ok(());
        }
        let rate =
            conductance_m3_s / self.inside_volume_m3 + conductance_m3_s / self.outside_volume_m3;
        let decay = rate * dt_s;
        if !decay.is_finite() {
            return Err("exchange timescale overflow");
        }
        let total = self.inside_mol + self.outside_mol;
        let fraction = self.inside_volume_m3 / (self.inside_volume_m3 + self.outside_volume_m3);
        let equilibrium = total * fraction;
        let inside = self.inside_mol + (equilibrium - self.inside_mol) * (-(-decay).exp_m1());
        let next = Self::new(
            inside,
            total - inside,
            self.inside_volume_m3,
            self.outside_volume_m3,
        )?;
        *self = next;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn nernst_sign_valence_and_temperature() {
        let tenfold = IonGradient::new(1, 1.0, 10.0)
            .unwrap()
            .nernst_v(310.15)
            .unwrap();
        assert!((tenfold - 0.06154).abs() < 1e-5);
        assert!(
            (IonGradient::new(-1, 1.0, 10.0)
                .unwrap()
                .nernst_v(310.15)
                .unwrap()
                + tenfold)
                .abs()
                < 1e-12
        );
        assert!(
            (IonGradient::new(2, 1.0, 10.0)
                .unwrap()
                .nernst_v(310.15)
                .unwrap()
                - tenfold / 2.0)
                .abs()
                < 1e-12
        );
        assert_eq!(
            IonGradient::new(1, 10.0, 10.0)
                .unwrap()
                .nernst_v(300.0)
                .unwrap(),
            0.0
        );
        assert!(
            (IonGradient::new(1, 1.0, 10.0)
                .unwrap()
                .nernst_v(155.075)
                .unwrap()
                - tenfold / 2.0)
                .abs()
                < 1e-12
        );
    }
    #[test]
    fn single_ion_ghk_reduces_to_nernst_including_anions() {
        for valence in [-1, 1] {
            let ion = IonGradient::new(valence, 140.0, 5.0).unwrap();
            assert!(
                (ghk_voltage_v(&[(ion, 2e-8)], 300.0).unwrap() - ion.nernst_v(300.0).unwrap())
                    .abs()
                    < 1e-12
            );
        }
    }
    #[test]
    fn mixed_ghk_obeys_common_scaling_and_reversal() {
        let k = IonGradient::new(1, 140.0, 5.0).unwrap();
        let na = IonGradient::new(1, 15.0, 145.0).unwrap();
        let cl = IonGradient::new(-1, 10.0, 120.0).unwrap();
        let values = [(k, 1.0), (na, 0.04), (cl, 0.45)];
        let voltage = ghk_voltage_v(&values, 310.15).unwrap();
        assert!(voltage > -0.080 && voltage < -0.060);
        let scaled: Vec<_> = values.iter().map(|(i, p)| (*i, p * 1e200)).collect();
        assert!((ghk_voltage_v(&scaled, 310.15).unwrap() - voltage).abs() < 1e-12);
        let reversed: Vec<_> = values
            .iter()
            .map(|(i, p)| {
                (
                    IonGradient::new(i.valence, i.outside_mol_m3, i.inside_mol_m3).unwrap(),
                    *p,
                )
            })
            .collect();
        assert!((ghk_voltage_v(&reversed, 310.15).unwrap() + voltage).abs() < 1e-12);
    }
    #[test]
    fn invalid_domains_are_rejected() {
        assert!(IonGradient::new(0, 1.0, 1.0).is_err());
        assert!(IonGradient::new(1, 0.0, 1.0).is_err());
        assert!(IonGradient::new(1, f64::NAN, 1.0).is_err());
        let ca = IonGradient::new(2, 1.0, 1.0).unwrap();
        assert!(ghk_voltage_v(&[(ca, 1.0)], 300.0).is_err());
        assert!(ca.nernst_v(-1.0).is_err());
        let k = IonGradient::new(1, 140.0, 5.0).unwrap();
        assert!(ghk_voltage_v(&[(k, 0.0)], 300.0).is_err());
        assert!(ghk_voltage_v(&[], 300.0).is_err());
        assert!(ghk_voltage_v(&[(k, f64::INFINITY)], 300.0).is_err());
    }
    #[test]
    fn atomic_charge_connects_to_ion_gradient() {
        let chloride = AtomicState::new(17, 18, 18).unwrap();
        assert_eq!(
            IonGradient::from_atom(chloride, 10.0, 120.0)
                .unwrap()
                .valence(),
            -1
        );
        assert!(
            IonGradient::from_atom(AtomicState::new(17, 18, 17).unwrap(), 10.0, 120.0).is_err()
        );
    }
    #[test]
    fn passive_tracer_exchange_conserves_amount_and_equalizes_concentrations() {
        let mut state = TracerExchange::new(9.0, 0.0, 1.0, 2.0).unwrap();
        let mut split = state;
        state.step(0.5, 100.0).unwrap();
        assert!((state.inside_mol() - 3.0).abs() < 1e-12);
        assert!((state.outside_mol() - 6.0).abs() < 1e-12);
        for _ in 0..100 {
            split.step(0.5, 1.0).unwrap();
        }
        assert!((split.inside_mol() - state.inside_mol()).abs() < 1e-12);
        assert_eq!(split.inside_mol() + split.outside_mol(), 9.0);
        let before = split;
        assert!(split.step(-1.0, 1.0).is_err());
        assert_eq!(before, split);
    }
}
