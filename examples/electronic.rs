use neurogenesis_atomic_core::{atom::AtomicState, electronic::Configuration};

fn main() -> Result<(), &'static str> {
    println!("Orbital occupations (no energies or chemical bonding calculated):");
    for (symbol, z, neutrons, electrons) in [
        ("H", 1, 0, 1),
        ("C", 6, 6, 6),
        ("N", 7, 7, 7),
        ("O", 8, 8, 8),
        ("P", 15, 16, 15),
        ("S", 16, 16, 16),
        ("Na+", 11, 12, 10),
        ("K+", 19, 20, 18),
        ("Mg2+", 12, 12, 10),
        ("Ca2+", 20, 20, 18),
        ("Cl-", 17, 18, 18),
    ] {
        let atom = AtomicState::new(z, neutrons, electrons)?;
        let config = Configuration::for_atom(atom)?;
        println!(
            "{symbol:4} charge={:+}e  {:24} outer-shell={} unpaired={}",
            atom.charge_e(),
            config.notation(),
            config.outer_shell_electrons(),
            config.unpaired_electrons()
        );
    }
    Ok(())
}
