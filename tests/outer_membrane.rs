use neurogenesis_atomic_core::outer_membrane::OuterMembrane;
#[path = "../examples/support/activity_model.rs"]
mod activity_model;

fn advance(cell: &mut neurogenesis_atomic_core::coupled::CoupledNeuron, n: usize, dt: f64) {
    for _ in 0..n {
        cell.step(dt, 0.0).unwrap();
    }
}

#[test]
fn coupled_exchange_conserves_three_proton_pools_and_finite_potassium() {
    let setup = activity_model::setup("reference").unwrap();
    let mut cell = setup
        .build()
        .unwrap()
        .with_outer_membrane(channel(1e-11, 1e-11))
        .unwrap();
    let first = cell.snapshot();
    advance(&mut cell, 4000, 2.5e-6);
    let s = cell.snapshot();
    let ext = s.outer_membrane.unwrap();
    assert!(ext.proton_extent_mol != 0.0);
    let delta = ext.proton_extent_mol;
    let (m, t) = (s.mitochondria.unwrap(), s.transport.unwrap());
    let (mi, ti) = (first.mitochondria.unwrap(), first.transport.unwrap());
    let enz = s.enzymes.unwrap().extents_mol;
    let [g, tc, n, _, l] = s.metabolic_extents_mol;
    let raw_internal = m.transferred_protons_mol - delta;
    let dhc = s.pools.protons + s.buffer_bound_protons_mol
        - first.pools.protons
        - first.buffer_bound_protons_mol;
    let dhi = m.protons_mol + m.bound_protons_mol - mi.protons_mol - mi.bound_protons_mol;
    let dhm = t.matrix.protons + t.matrix_bound_protons_mol
        - ti.matrix.protons
        - ti.matrix_bound_protons_mol;
    assert!((dhc - (s.cycles_mol + 2.0 * g - l - enz[0] - enz[6] - delta)).abs() < 1e-28);
    assert!((dhi - m.transferred_protons_mol).abs() < 1e-28);
    assert!((dhm - (2.0 * tc - n - m.atp_mol + enz[2] - raw_internal)).abs() < 1e-28);
    let total_k = |s: neurogenesis_atomic_core::coupled::Snapshot| {
        s.pools.potassium_inside
            + s.pools.potassium_outside
            + s.outer_membrane.unwrap().potassium_mol
    };
    assert!((total_k(s) - total_k(first)).abs() < 1e-27);
    assert!(
        (ext.potassium_mol - first.outer_membrane.unwrap().potassium_mol + delta).abs() < 1e-28
    );
    // Outer exchange cannot charge the inner capacitor or the plasma capacitor.
    assert!(
        (setup.carrier.mitochondria.capacitance_f * (m.psi_v - mi.psi_v)
            - neurogenesis_atomic_core::coupled::FARADAY_C_MOL * m.transferred_charge_mol)
            .abs()
            < 1e-25
    );
    assert!(cell.charge_balance_residual_c().abs() < 1e-21);
}

#[test]
fn blocked_exchange_preserves_previous_dynamics_and_cannot_be_added_late() {
    let setup = activity_model::setup("reference").unwrap();
    let mut old = setup.build().unwrap();
    let mut blocked = setup
        .build()
        .unwrap()
        .with_outer_membrane(channel(0.0, 0.0))
        .unwrap();
    advance(&mut old, 2000, 2.5e-6);
    advance(&mut blocked, 2000, 2.5e-6);
    let (a, b) = (old.snapshot(), blocked.snapshot());
    assert_eq!(a.membrane.voltage_v, b.membrane.voltage_v);
    assert_eq!(a.pools, b.pools);
    assert_eq!(a.transport.unwrap().matrix, b.transport.unwrap().matrix);
    assert_eq!(b.outer_membrane.unwrap().proton_extent_mol, 0.0);
    assert!(old.with_outer_membrane(channel(1e-12, 1e-12)).is_err());
}

#[test]
fn exchange_step_rejection_is_atomic_and_half_step_converges() {
    let setup = activity_model::setup("reference").unwrap();
    let mut a = setup
        .build()
        .unwrap()
        .with_outer_membrane(channel(1e-11, 1e-11))
        .unwrap();
    let mut b = a.clone();
    advance(&mut a, 2000, 2.5e-6);
    advance(&mut b, 4000, 1.25e-6);
    assert!((a.snapshot().pools.atp - b.snapshot().pools.atp).abs() < 1e-22);
    assert!(
        (a.snapshot().outer_membrane.unwrap().proton_extent_mol
            - b.snapshot().outer_membrane.unwrap().proton_extent_mol)
            .abs()
            < 1e-24
    );
    // Force unresolved fast transport through a finite K donor; no clamping.
    let mut donor_setup = setup;
    donor_setup.initial.pools.protons = 0.1 * donor_setup.geometry.inside_volume_m3;
    let mut tiny = channel(1e-8, 1e-8);
    tiny.initial_potassium_mol = 4e-16;
    let mut cell = donor_setup
        .build()
        .unwrap()
        .with_outer_membrane(tiny)
        .unwrap();
    let first = cell.snapshot();
    let flux = first.outer_membrane.unwrap().proton_mol_s;
    assert!(flux > 0.0 && 0.5e-5 * flux > tiny.initial_potassium_mol);
    assert_eq!(
        cell.step(1e-5, 0.0).unwrap_err(),
        "outer-membrane concentrations must be finite and positive"
    );
    assert_eq!(first.pools, cell.snapshot().pools);
    assert_eq!(first.time_s, cell.snapshot().time_s);
    assert_eq!(
        first.outer_membrane.unwrap().potassium_mol,
        cell.snapshot().outer_membrane.unwrap().potassium_mol
    );
}

fn channel(h: f64, k: f64) -> OuterMembrane {
    OuterMembrane {
        proton_conductance_m3_s: h,
        potassium_conductance_m3_s: k,
        initial_potassium_mol: 4e-14,
    }
}

#[test]
fn zero_affinity_including_unequal_ph_has_zero_transport() {
    // Hc/Hi = Kc/Ki = 2: a diffusion potential balances each ion.
    assert_eq!(
        channel(1e-12, 2e-12)
            .rate_mol_s(2e-4, 1e-4, 400.0, 200.0)
            .unwrap()
            .0,
        0.0
    );
    assert_eq!(
        channel(1e-12, 2e-12)
            .rate_mol_s(1e-4, 1e-4, 400.0, 400.0)
            .unwrap(),
        (0.0, 0.0)
    );
}

#[test]
fn counterion_is_required_and_flux_reverses_and_dissipates() {
    for c in [channel(0.0, 1e-12), channel(1e-12, 0.0), channel(0.0, 0.0)] {
        assert_eq!(c.rate_mol_s(2e-4, 1e-4, 400.0, 400.0).unwrap().0, 0.0);
    }
    let c = channel(1e-12, 2e-12);
    let (j, phi) = c.rate_mol_s(2e-4, 1e-4, 400.0, 400.0).unwrap();
    assert!(j > 0.0 && phi < 0.0);
    let back = c.rate_mol_s(1e-4, 2e-4, 400.0, 400.0).unwrap().0;
    assert!((j + back).abs() < 1e-29);
    // Equal K means its flux is Lk*phi; it must cancel H flux.
    assert!((j + 2e-12 * 400.0 * phi).abs() < 1e-29);
    assert!(j * 2.0_f64.ln() >= 0.0);
}

#[test]
fn finite_flux_near_equilibrium_and_invalid_domains() {
    let c = channel(1e-12, 2e-12);
    let j = c
        .rate_mol_s(1e-4 * (1.0 + 1e-12), 1e-4, 400.0, 400.0)
        .unwrap()
        .0;
    assert!(j.is_finite() && j > 0.0 && j < 1e-25);
    for v in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(c.rate_mol_s(v, 1e-4, 400.0, 400.0).is_err());
        assert!(c.rate_mol_s(1e-4, 1e-4, v, 400.0).is_err());
    }
    assert!(channel(-1.0, 1.0).validate().is_err());
    assert!(channel(1.0, f64::INFINITY).validate().is_err());
    let mut bad = c;
    bad.initial_potassium_mol = 0.0;
    assert!(bad.validate().is_err());
}

#[test]
fn eliminated_potential_retains_the_smaller_mobility_contribution() {
    let (j, phi) = channel(1.0, 1e-20).rate_mol_s(1.0, 1.0, 2.0, 1.0).unwrap();
    assert!(j < 0.0 && phi < 0.0);
    assert!((j / phi - 1.0).abs() < 1e-12);
}

#[test]
fn blocked_outer_transport_preserves_valid_zero_cytosolic_proton_state() {
    let mut setup = activity_model::setup("reference").unwrap();
    setup.initial.pools.protons = 0.0;
    let mut old = setup.build().unwrap();
    let mut blocked = old.clone().with_outer_membrane(channel(0.0, 0.0)).unwrap();
    old.step(2.5e-6, 0.0).unwrap();
    blocked.step(2.5e-6, 0.0).unwrap();
    assert_eq!(old.snapshot().pools, blocked.snapshot().pools);
}
