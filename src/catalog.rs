//! Rounded gas-phase first-ionization data; measured inputs, not predictions.
use crate::constants::ELEMENTARY_CHARGE_C;

pub const SOURCE: &str =
    "https://www.nist.gov/system/files/documents/2024/06/25/NIST_periodictable_June24_iupac.pdf";

#[derive(Debug, Clone, Copy)]
pub struct Element {
    pub symbol: &'static str,
    pub atomic_number: u16,
    /// Ground-state isolated neutral atom -> singly charged ion + free electron.
    /// Rounded to 4 decimals as printed in the NIST June 2024 table (eV/atom).
    pub first_ionization_ev: f64,
}

pub const BIOLOGICAL_ELEMENTS: [Element; 11] = [
    Element {
        symbol: "H",
        atomic_number: 1,
        first_ionization_ev: 13.5984,
    },
    Element {
        symbol: "C",
        atomic_number: 6,
        first_ionization_ev: 11.2603,
    },
    Element {
        symbol: "N",
        atomic_number: 7,
        first_ionization_ev: 14.5341,
    },
    Element {
        symbol: "O",
        atomic_number: 8,
        first_ionization_ev: 13.6181,
    },
    Element {
        symbol: "Na",
        atomic_number: 11,
        first_ionization_ev: 5.1391,
    },
    Element {
        symbol: "Mg",
        atomic_number: 12,
        first_ionization_ev: 7.6462,
    },
    Element {
        symbol: "P",
        atomic_number: 15,
        first_ionization_ev: 10.4867,
    },
    Element {
        symbol: "S",
        atomic_number: 16,
        first_ionization_ev: 10.3600,
    },
    Element {
        symbol: "Cl",
        atomic_number: 17,
        first_ionization_ev: 12.9676,
    },
    Element {
        symbol: "K",
        atomic_number: 19,
        first_ionization_ev: 4.3407,
    },
    Element {
        symbol: "Ca",
        atomic_number: 20,
        first_ionization_ev: 6.1132,
    },
];

pub fn element(z: u16) -> Result<&'static Element, &'static str> {
    BIOLOGICAL_ELEMENTS
        .iter()
        .find(|e| e.atomic_number == z)
        .ok_or("element not in reference catalog")
}

impl Element {
    pub fn first_ionization_j(self) -> f64 {
        self.first_ionization_ev * ELEMENTARY_CHARGE_C
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn catalog_is_unique_positive_and_matches_reference_checks() {
        let z: std::collections::HashSet<_> = BIOLOGICAL_ELEMENTS
            .iter()
            .map(|e| e.atomic_number)
            .collect();
        assert_eq!(z.len(), 11);
        assert_eq!(element(11).unwrap().symbol, "Na");
        assert_eq!(element(11).unwrap().first_ionization_ev, 5.1391);
        assert_eq!(element(19).unwrap().first_ionization_ev, 4.3407);
        assert!(element(0).is_err());
        assert!(element(26).is_err());
        for entry in BIOLOGICAL_ELEMENTS {
            assert!(entry.first_ionization_j().is_finite() && entry.first_ionization_j() > 0.0);
            assert!(
                (entry.first_ionization_j() / ELEMENTARY_CHARGE_C - entry.first_ionization_ev)
                    .abs()
                    < 1e-12
            );
        }
    }
}
