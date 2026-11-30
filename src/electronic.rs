//! Discrete orbital occupations, not a many-electron wavefunction or energy solver.
use crate::atom::AtomicState;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Spin {
    Up,
    Down,
}

impl Spin {
    /// Spin projection in units of hbar (not a classical rotation).
    pub fn projection(self) -> f64 {
        match self {
            Self::Up => 0.5,
            Self::Down => -0.5,
        }
    }
}

/// Validated spatial orbital label: n >= 1, l < n, -l <= m_l <= l.
/// Labels s/p/d/f are supported; this does not compute their spatial shapes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Orbital {
    n: u8,
    l: u8,
    m_l: i8,
}

impl Orbital {
    pub fn new(n: u8, l: u8, m_l: i8) -> Result<Self, &'static str> {
        if n == 0 || l >= n || l > 3 || m_l.abs_diff(0) > l {
            return Err("invalid or unsupported orbital quantum numbers");
        }
        Ok(Self { n, l, m_l })
    }
    pub fn n(self) -> u8 {
        self.n
    }
    pub fn l(self) -> u8 {
        self.l
    }
    pub fn m_l(self) -> i8 {
        self.m_l
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct SpinOrbital {
    pub orbital: Orbital,
    pub spin: Spin,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Configuration {
    electrons: Vec<SpinOrbital>,
}

impl Configuration {
    /// Explicit occupations. Rejects duplicate (n,l,m_l,spin) states (Pauli).
    /// Excited occupations are allowed; Hund filling is not required here.
    pub fn from_occupations(electrons: Vec<SpinOrbital>) -> Result<Self, &'static str> {
        let mut occupied = std::collections::HashSet::new();
        for electron in &electrons {
            if !occupied.insert(*electron) {
                return Err("Pauli exclusion: duplicate spin orbital");
            }
        }
        Ok(Self { electrons })
    }

    /// Restricted ground-configuration model: neutral Z=1..20, H+ and the
    /// biologically relevant Na+, K+, Mg2+, Ca2+, Cl- ions only.
    /// Unsupported species return an error, even if their electron count fits.
    /// No assertion of nuclear stability, binding energy or solvent behavior.
    pub fn for_atom(atom: AtomicState) -> Result<Self, &'static str> {
        let z = atom.nucleus().atomic_number();
        let charge = atom.charge_e();
        let neutral = (1..=20).contains(&z) && charge == 0;
        let known_ion = matches!(
            (z, charge),
            (1, 1) | (11, 1) | (19, 1) | (12, 2) | (20, 2) | (17, -1)
        );
        if !neutral && !known_ion {
            return Err("species outside validated configuration model");
        }
        let mut remaining = atom.electrons();
        let mut electrons = Vec::new();
        // Observed filling order for this restricted domain, not universal energies.
        for (n, l) in [(1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (4, 0)] {
            // One parallel-spin electron per spatial orbital before pairing (Hund).
            // m_l order and spin-up first are deterministic basis conventions.
            for spin in [Spin::Up, Spin::Down] {
                for m_l in -(l as i8)..=l as i8 {
                    if remaining == 0 {
                        break;
                    }
                    electrons.push(SpinOrbital {
                        orbital: Orbital::new(n, l, m_l)?,
                        spin,
                    });
                    remaining -= 1;
                }
            }
        }
        if remaining != 0 {
            return Err("configuration capacity exceeded");
        }
        Self::from_occupations(electrons)
    }

    pub fn occupations(&self) -> &[SpinOrbital] {
        &self.electrons
    }
    pub fn electron_count(&self) -> usize {
        self.electrons.len()
    }

    /// Occupied electrons in the largest-n shell. Not a bond-count prediction.
    pub fn outer_shell_electrons(&self) -> usize {
        let outer = self.electrons.iter().map(|e| e.orbital.n).max();
        self.electrons
            .iter()
            .filter(|e| Some(e.orbital.n) == outer)
            .count()
    }

    pub fn unpaired_electrons(&self) -> usize {
        self.electrons
            .iter()
            .filter(|e| {
                !self
                    .electrons
                    .iter()
                    .any(|other| other.orbital == e.orbital && other.spin != e.spin)
            })
            .count()
    }

    /// Full ASCII notation, ordered by (n,l), e.g. "1s2 2s2 2p4".
    pub fn notation(&self) -> String {
        let mut subshells = std::collections::BTreeMap::new();
        for electron in &self.electrons {
            *subshells
                .entry((electron.orbital.n, electron.orbital.l))
                .or_insert(0usize) += 1;
        }
        subshells
            .iter()
            .map(|(&(n, l), count)| {
                format!("{}{}{}", n, ['s', 'p', 'd', 'f'][usize::from(l)], count)
            })
            .collect::<Vec<_>>()
            .join(" ")
    }
}
