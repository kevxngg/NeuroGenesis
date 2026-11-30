use neurogenesis_atomic_core::{
    atom::AtomicState,
    electronic::{Configuration, Orbital, Spin, SpinOrbital},
};

fn configuration(z: u16, electrons: u16) -> Configuration {
    Configuration::for_atom(AtomicState::new(z, 0, electrons).unwrap()).unwrap()
}

#[test]
fn biological_neutrals_match_reference_configurations() {
    // Ground configurations: NIST June 2024 table; see docs/ELECTRONIC_STRUCTURE.md.
    // Outer-shell and unpaired counts are derived expectations, not NIST energies.
    for row in include_str!("fixtures/neutral_configurations.csv")
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = row.split(',').collect();
        let z = fields[1].parse::<u16>().unwrap();
        let config = configuration(z, z);
        assert_eq!(config.notation(), fields[2], "{}", fields[0]);
        assert_eq!(
            config.outer_shell_electrons(),
            fields[3].parse::<usize>().unwrap()
        );
        assert_eq!(
            config.unpaired_electrons(),
            fields[4].parse::<usize>().unwrap()
        );
    }
}

#[test]
fn common_ions_have_closed_shells_and_preserve_composition() {
    for (z, neutrons, electrons, charge, expected) in [
        (11, 12, 10, 1, "1s2 2s2 2p6"),
        (12, 12, 10, 2, "1s2 2s2 2p6"),
        (19, 20, 18, 1, "1s2 2s2 2p6 3s2 3p6"),
        (20, 20, 18, 2, "1s2 2s2 2p6 3s2 3p6"),
        (17, 18, 18, -1, "1s2 2s2 2p6 3s2 3p6"),
    ] {
        let atom = AtomicState::new(z, neutrons, electrons).unwrap();
        let before = atom;
        let config = Configuration::for_atom(atom).unwrap();
        assert_eq!(config.notation(), expected);
        assert_eq!(config.electron_count(), usize::from(electrons));
        assert_eq!(config.unpaired_electrons(), 0);
        assert_eq!(atom.charge_e(), charge);
        assert_eq!(atom, before);
    }
}

#[test]
fn all_supported_neutrals_obey_pauli_and_conserve_electron_count() {
    for z in 1..=20 {
        let config = configuration(z, z);
        assert_eq!(config.electron_count(), usize::from(z));
        let states: std::collections::HashSet<_> = config.occupations().iter().collect();
        assert_eq!(states.len(), usize::from(z));
        for e in config.occupations() {
            assert!(e.orbital.n() > e.orbital.l());
            assert!(e.orbital.m_l().abs() <= e.orbital.l() as i8);
        }
    }
}

#[test]
fn nitrogen_fills_degenerate_p_orbitals_before_pairing() {
    let config = configuration(7, 7);
    let p: Vec<_> = config
        .occupations()
        .iter()
        .filter(|e| e.orbital.l() == 1)
        .collect();
    assert_eq!(p.len(), 3);
    assert!(p.iter().all(|e| e.spin == Spin::Up));
    let labels: std::collections::HashSet<_> = p.iter().map(|e| e.orbital.m_l()).collect();
    assert_eq!(labels.len(), 3);
}

#[test]
fn pauli_rejects_duplicates_but_allows_opposite_spins() {
    let up = SpinOrbital {
        orbital: Orbital::new(1, 0, 0).unwrap(),
        spin: Spin::Up,
    };
    let down = SpinOrbital {
        spin: Spin::Down,
        ..up
    };
    assert!(Configuration::from_occupations(vec![up, up]).is_err());
    let paired = Configuration::from_occupations(vec![up, down]).unwrap();
    assert_eq!(paired.notation(), "1s2");
    assert_eq!(paired.unpaired_electrons(), 0);
    assert_eq!(Spin::Up.projection(), 0.5);
    assert_eq!(Spin::Down.projection(), -0.5);
}

#[test]
fn invalid_quantum_numbers_are_rejected_without_overflow() {
    for (n, l, m) in [
        (0, 0, 0),
        (1, 1, 0),
        (2, 1, 2),
        (2, 1, -2),
        (4, 3, i8::MIN),
        (5, 4, 0),
    ] {
        assert!(Orbital::new(n, l, m).is_err());
    }
    for (n, l, capacity) in [(1, 0, 2), (2, 1, 6), (3, 2, 10), (4, 3, 14)] {
        let mut states = Vec::new();
        for m in -(l as i8)..=l as i8 {
            for spin in [Spin::Up, Spin::Down] {
                states.push(SpinOrbital {
                    orbital: Orbital::new(n, l, m).unwrap(),
                    spin,
                });
            }
        }
        assert_eq!(
            Configuration::from_occupations(states)
                .unwrap()
                .electron_count(),
            capacity
        );
    }
}

#[test]
fn unsupported_species_are_not_silently_assigned_a_ground_configuration() {
    // Sc and Cr need an expanded model; arbitrary anions are not assumed bound.
    for (z, e) in [(21, 21), (24, 24), (1, 2), (8, 10), (20, 19), (118, 18)] {
        assert!(Configuration::for_atom(AtomicState::new(z, 0, e).unwrap()).is_err());
    }
}

#[test]
fn bare_proton_and_isotopes_are_handled_explicitly() {
    let bare = configuration(1, 0);
    assert_eq!(bare.electron_count(), 0);
    assert_eq!(bare.notation(), "");
    assert_eq!(bare.outer_shell_electrons(), 0);
    assert_eq!(bare.unpaired_electrons(), 0);
    let deuterium = Configuration::for_atom(AtomicState::new(1, 1, 1).unwrap()).unwrap();
    assert_eq!(deuterium, configuration(1, 1));
}
