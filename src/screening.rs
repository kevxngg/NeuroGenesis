//! Slater screening for the occupied s/p orbitals in the restricted H-Ca model.
//! Empirical effective charges, not ionization energies or many-body solutions.
use crate::{atom::AtomicState, electronic::Configuration};

#[derive(Debug, Clone, Copy)]
pub struct Screening {
    pub shielding: f64,
    pub effective_nuclear_charge: f64,
}

pub fn slater(atom: AtomicState, electron_index: usize) -> Result<Screening, &'static str> {
    let configuration = Configuration::for_atom(atom)?;
    let states = configuration.occupations();
    let target = states
        .get(electron_index)
        .ok_or("electron index outside configuration")?;
    let n = target.orbital.n();
    if states.iter().any(|state| state.orbital.l() > 1) {
        return Err("only s/p configurations are supported by this screening model");
    }
    let shielding = states
        .iter()
        .enumerate()
        .filter(|(i, _)| *i != electron_index)
        .map(|(_, state)| {
            let other_n = state.orbital.n();
            if other_n == n {
                if n == 1 {
                    0.30
                } else {
                    0.35
                }
            } else if other_n + 1 == n {
                0.85
            } else if other_n < n {
                1.0
            } else {
                0.0
            }
        })
        .sum::<f64>();
    let effective_nuclear_charge = f64::from(atom.nucleus().atomic_number()) - shielding;
    if effective_nuclear_charge <= 0.0 {
        return Err("nonpositive effective nuclear charge outside model domain");
    }
    Ok(Screening {
        shielding,
        effective_nuclear_charge,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    fn atom(z: u16, e: u16) -> AtomicState {
        AtomicState::new(z, 0, e).unwrap()
    }
    #[test]
    fn carbon_matches_slaters_published_example() {
        assert!((slater(atom(6, 6), 0).unwrap().effective_nuclear_charge - 5.70).abs() < 1e-12);
        assert!((slater(atom(6, 6), 5).unwrap().effective_nuclear_charge - 3.25).abs() < 1e-12);
    }
    #[test]
    fn inner_electron_is_not_screened_by_outer_shells() {
        assert_eq!(slater(atom(1, 1), 0).unwrap().shielding, 0.0);
        assert!((slater(atom(2, 2), 0).unwrap().shielding - 0.30).abs() < 1e-12);
        assert!((slater(atom(11, 11), 10).unwrap().effective_nuclear_charge - 2.20).abs() < 1e-12);
    }
    #[test]
    fn ions_use_their_actual_occupations() {
        assert!((slater(atom(20, 20), 19).unwrap().effective_nuclear_charge - 2.85).abs() < 1e-12);
        assert!((slater(atom(17, 18), 17).unwrap().effective_nuclear_charge - 5.75).abs() < 1e-12);
        assert!(slater(atom(1, 0), 0).is_err());
        assert!(slater(atom(1, 1), usize::MAX).is_err());
        assert!(slater(atom(24, 24), 0).is_err());
    }
}
