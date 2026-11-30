use neurogenesis_atomic_core::activity::{pump_transport_work_j_mol, PulseTrain, Recovery};
#[path = "../examples/support/activity_model.rs"]
mod activity_model;
#[path = "../examples/support/shuttle_csv.rs"]
mod shuttle_csv;

#[test]
fn finite_pulses_have_exact_half_open_boundaries_and_charge() {
    let train = PulseTrain::new(10, 2, 5, 3, 0.2).unwrap();
    let active: Vec<_> = (0..30).filter(|i| train.current_at(*i) != 0.0).collect();
    assert_eq!(active, [10, 11, 15, 16, 20, 21]);
    let charge: f64 = (0..30).map(|i| train.current_at(i) * 1e-5 * 1e-9).sum();
    assert!((charge - 1.2e-14).abs() < 1e-28);
    assert_eq!(train.end_step(), 22);
}

#[test]
fn invalid_and_overflowing_protocols_are_rejected() {
    for (start, width, period, count, amplitude) in [
        (0, 0, 5, 1, 0.2),
        (0, 6, 5, 1, 0.2),
        (0, 1, 0, 1, 0.2),
        (0, 1, 5, 0, 0.2),
        (usize::MAX, 1, 5, 1, 0.2),
        (0, 1, usize::MAX, 3, 0.2),
        (0, 1, 5, 1, f64::NAN),
    ] {
        assert!(PulseTrain::new(start, width, period, count, amplitude).is_err());
    }
}

#[test]
fn signed_recovery_retains_worsening_and_crossing_without_clipping() {
    let r = Recovery::new(4.0, -1.0, 0.01).unwrap();
    assert_eq!(r.fraction, Some(0.75));
    assert!(r.crossed_baseline);
    assert_eq!(
        Recovery::new(-4.0, -6.0, 0.01).unwrap().fraction,
        Some(-0.5)
    );
    assert_eq!(Recovery::new(4.0, 0.0, 0.01).unwrap().fraction, Some(1.0));
    assert_eq!(Recovery::new(0.0, 1.0, 0.01).unwrap().fraction, None);
    assert!(Recovery::new(1.0, f64::INFINITY, 0.01).is_err());
    assert!(Recovery::new(1.0, 0.0, -1.0).is_err());
}

#[test]
fn transport_work_includes_three_sodium_two_potassium_and_net_charge() {
    // Exporting net positive charge from negative interior costs -F*Vm.
    // F * [3*(+0.050) - 2*(-0.077) - (-0.065)] = F * 0.369 V.
    let work = pump_transport_work_j_mol(0.050, -0.077, -0.065).unwrap();
    assert!((work - 35603.0875535014).abs() < 1e-6);
    assert_eq!(pump_transport_work_j_mol(0.0, 0.0, 0.0).unwrap(), 0.0);
    assert!(pump_transport_work_j_mol(f64::NAN, 0.0, 0.0).is_err());
}

#[test]
fn hyperpolarization_increases_work_to_export_net_positive_charge() {
    let without_voltage = pump_transport_work_j_mol(0.05, -0.077, 0.0).unwrap();
    let negative_inside = pump_transport_work_j_mol(0.05, -0.077, -0.1).unwrap();
    assert!((negative_inside - without_voltage - 9648.533212331002).abs() < 1e-8);
}

#[test]
fn repeated_activity_preserves_atp_and_pump_ion_ledgers() {
    let setup = activity_model::setup("reference").unwrap();
    let mut cell = setup.build().unwrap();
    let first = cell.snapshot();
    let train = PulseTrain::new(4000, 400, 20000, 3, 0.2).unwrap();
    let mut previous_v = first.membrane.voltage_v;
    let mut spikes = 0;
    for step in 0..50000 {
        cell.step(2.5e-6, train.current_at(step)).unwrap();
        let s = cell.snapshot();
        if previous_v < 0.0 && s.membrane.voltage_v >= 0.0 {
            spikes += 1;
        }
        previous_v = s.membrane.voltage_v;
    }
    let s = cell.snapshot();
    assert_eq!(spikes, 3);
    assert!((cell.injected_charge_c() - 6e-13).abs() < 1e-25);
    assert!(s.fuel_atp_produced_mol > 0.0 && s.cycles_mol > 0.0);
    let ant = s.transport.unwrap().ant_extent_mol;
    let residuals = [
        s.pools.atp - first.pools.atp - 2.0 * s.metabolic_extents_mol[0] - ant + s.cycles_mol,
        s.pools.sodium_inside - first.pools.sodium_inside
            + s.sodium_channel_outward_mol
            + 3.0 * s.cycles_mol,
        s.pools.potassium_outside - first.pools.potassium_outside - s.potassium_channel_outward_mol
            + 2.0 * s.cycles_mol,
    ];
    assert!(residuals.iter().all(|r| r.abs() < 1e-27));
    assert!(cell.charge_balance_residual_c().abs() < 1e-21);
}

#[test]
fn initial_resource_controls_do_not_bypass_pump_or_respiration() {
    let mut empty = activity_model::setup("no_atp").unwrap().build().unwrap();
    assert_eq!(empty.snapshot().pump_a_m2, 0.0);
    let mut anoxic = activity_model::setup("no_oxygen").unwrap().build().unwrap();
    let mut blocked = activity_model::setup("no_pump").unwrap().build().unwrap();
    for _ in 0..400 {
        for cell in [&mut empty, &mut anoxic, &mut blocked] {
            cell.step(2.5e-6, 0.0).unwrap();
        }
    }
    assert_eq!(anoxic.snapshot().mitochondria.unwrap().atp_mol, 0.0);
    assert_eq!(anoxic.snapshot().metabolic_extents_mol[2], 0.0);
    assert_eq!(blocked.snapshot().cycles_mol, 0.0);
    assert_eq!(
        blocked.snapshot().pools.atp,
        activity_model::setup("no_pump").unwrap().initial.pools.atp
            + 2.0 * blocked.snapshot().metabolic_extents_mol[0]
            + blocked.snapshot().transport.unwrap().ant_extent_mol
    );
}

#[test]
fn exported_metadata_preserves_distinct_compartment_volumes() {
    let setup = activity_model::setup("reference").unwrap();
    let geometry = neurogenesis_atomic_core::coupled::Geometry {
        outside_volume_m3: 2e-15,
        ..setup.geometry
    };
    let mut bytes = Vec::new();
    shuttle_csv::write_metadata(
        &mut bytes,
        0,
        "check",
        geometry,
        setup.parameters,
        setup.enzymes,
        setup.bio,
        setup.carrier,
        800000,
        200,
        2.5e-6,
    )
    .unwrap();
    let text = String::from_utf8(bytes).unwrap();
    let mut lines = text.lines();
    let keys: Vec<_> = lines.next().unwrap().split(',').collect();
    let values: Vec<_> = lines.next().unwrap().split(',').collect();
    let idx = keys.iter().position(|k| *k == "outside_volume_m3").unwrap();
    assert_eq!(values[idx].parse::<f64>().unwrap(), 2e-15);
    // Exercise the same shared snapshot schema that the existing GOT2 uses.
    let mut csv = Vec::new();
    shuttle_csv::write_header(&mut csv).unwrap();
    shuttle_csv::write_snapshot(&mut csv, &setup.build().unwrap()).unwrap();
    let text = String::from_utf8(csv).unwrap();
    let mut lines = text.lines();
    assert_eq!(
        lines.next().unwrap().split(',').count(),
        lines.next().unwrap().split(',').count()
    );
}
