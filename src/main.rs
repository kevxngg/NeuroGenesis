use neurogenesis_atomic_core::{atom::AtomicState, constants::BOHR_RADIUS_M, hydrogen};
fn main() -> Result<(), &'static str> {
    for (label, z, n, electrons) in [
        ("H", 1, 0, 1),
        ("H+", 1, 0, 0),
        ("Na+", 11, 12, 10),
        ("K+", 19, 20, 18),
        ("Ca2+", 20, 20, 18),
        ("Cl-", 17, 18, 18),
    ] {
        let atom = AtomicState::new(z, n, electrons)?;
        println!(
            "{label}: Z={}, A={}, electrons={}, charge={:+}e",
            atom.nucleus().atomic_number(),
            atom.nucleus().mass_number(),
            atom.electrons(),
            atom.charge_e()
        );
    }
    println!(
        "Hydrogen ionization reference: {:.6} eV",
        hydrogen::ionization_energy_ev()
    );
    println!(
        "1s radial density at a0: {:.6e} m^-1",
        hydrogen::radial_density_per_m(BOHR_RADIUS_M)?
    );
    use neurogenesis_atomic_core::{
        classical::{Body, World},
        particle::Particle,
        quantum,
    };
    let mut world = World::new(
        vec![
            Body::new(Particle::Proton, [0.; 3], [0.; 3])?,
            Body::new(Particle::Proton, [1e-9, 0., 0.], [0.; 3])?,
        ],
        1e-12,
    )?;
    let e0 = world.energy_j()?;
    for _ in 0..1000 {
        world.step(1e-17)?;
    }
    println!(
        "Repulsion relative energy error: {:.3e}",
        world.energy_j()? / e0 - 1.0
    );
    println!(
        "H ground energy: {:.8} eV; 1s-2s gap: {:.8} eV",
        quantum::energy_ev(1)?,
        quantum::transition_energy_ev(1, 2)?
    );
    Ok(())
}
