use neurogenesis_atomic_core::constants::thermal_voltage_v;
use neurogenesis_atomic_core::{
    coupled::{
        CoupledNeuron, CoupledParameters, Geometry, InitialConditions, HH_SQUID_TEMPERATURE_K,
    },
    metabolism::{MolarPools, PumpKinetics},
    regeneration::{balanced_reaction, energy_charge, AdenylateKinase},
};

const VOLUME: f64 = 1e-15;
fn geometry() -> Geometry {
    Geometry {
        area_m2: 1e-9,
        inside_volume_m3: VOLUME,
        outside_volume_m3: VOLUME,
    }
}
fn initial(atp: f64, adp: f64) -> InitialConditions {
    let thermal = thermal_voltage_v(HH_SQUID_TEMPERATURE_K);
    InitialConditions {
        pools: MolarPools {
            sodium_inside: 50.0 * VOLUME,
            sodium_outside: 50.0 * (0.050 / thermal).exp() * VOLUME,
            potassium_inside: 400.0 * VOLUME,
            potassium_outside: 400.0 * (-0.077 / thermal).exp() * VOLUME,
            atp: atp * VOLUME,
            adp: adp * VOLUME,
            phosphate: VOLUME,
            water: 55000.0 * VOLUME,
            protons: 1e-4 * VOLUME,
        },
        chloride_inside_mol: 40.0 * VOLUME,
        chloride_outside_mol: 40.0 * (0.0543 / thermal).exp() * VOLUME,
        voltage_v: -0.065,
    }
}
fn kinase() -> AdenylateKinase {
    AdenylateKinase {
        forward_m3_mol_s: 100.0,
        equilibrium_ratio: 1.0,
    }
}
fn isolated() -> CoupledParameters {
    CoupledParameters {
        sodium_s_m2: 0.0,
        potassium_s_m2: 0.0,
        chloride_s_m2: 0.0,
        pump: PumpKinetics {
            maximum_mol_m2_s: 0.0,
            ..PumpKinetics::default()
        },
        ..CoupledParameters::default()
    }
}

#[test]
fn chemical_equation_balances_isotopes_and_charge() {
    balanced_reaction().unwrap();
}

#[test]
fn reversible_flux_follows_substrates_products_and_equilibrium() {
    let k = kinase();
    assert!(
        k.net_rate_mol_s(initial(1.0, 2.0).pools, VOLUME, VOLUME)
            .unwrap()
            > 0.0
    );
    assert!(
        k.net_rate_mol_s(initial(2.0, 1.0).pools, 2.0 * VOLUME, VOLUME)
            .unwrap()
            < 0.0
    );
    assert_eq!(
        k.net_rate_mol_s(initial(1.0, 1.0).pools, VOLUME, VOLUME)
            .unwrap(),
        0.0
    );
    assert_eq!(
        k.net_rate_mol_s(initial(0.0, 0.0).pools, 0.0, VOLUME)
            .unwrap(),
        0.0
    );
}

#[test]
fn isolated_kinase_regenerates_atp_but_cannot_create_adenylate_energy_charge() {
    let init = initial(0.0, 2.0);
    let mut cell =
        CoupledNeuron::new_with_regeneration(isolated(), geometry(), init, kinase(), 0.0).unwrap();
    let original_charge = energy_charge(init.pools, 0.0).unwrap();
    for _ in 0..5000 {
        cell.step(1e-5, 0.0).unwrap();
    }
    let s = cell.snapshot();
    assert!(s.pools.atp > 0.6 * VOLUME && s.pools.atp < init.pools.adp / 2.0);
    assert!((s.pools.atp / VOLUME - 2.0 / 3.0).abs() < 1e-6);
    assert!((s.amp_mol / VOLUME - 2.0 / 3.0).abs() < 1e-6);
    assert!((s.pools.adp / VOLUME - 2.0 / 3.0).abs() < 1e-6);
    assert!((energy_charge(s.pools, s.amp_mol).unwrap() - original_charge).abs() < 1e-14);
    assert_eq!(s.membrane.voltage_v, init.voltage_v);
    assert_eq!(s.pools.phosphate, init.pools.phosphate);
    assert_eq!(s.pools.water, init.pools.water);
    assert_eq!(s.cycles_mol, 0.0);
}

#[test]
fn reverse_reaction_consumes_atp_and_amp_to_replenish_adp() {
    let init = initial(1.0, 0.0);
    let mut cell =
        CoupledNeuron::new_with_regeneration(isolated(), geometry(), init, kinase(), VOLUME)
            .unwrap();
    for _ in 0..5000 {
        cell.step(1e-5, 0.0).unwrap();
    }
    let s = cell.snapshot();
    assert!(s.adenylate_extent_mol < 0.0);
    assert!((s.pools.atp / VOLUME - 2.0 / 3.0).abs() < 1e-6);
    assert!((s.pools.adp / VOLUME - 2.0 / 3.0).abs() < 1e-6);
    assert!((s.amp_mol / VOLUME - 2.0 / 3.0).abs() < 1e-6);
}

#[test]
fn regenerated_atp_restarts_the_pump_and_changes_membrane_and_gradients() {
    let init = initial(0.0, 2.0);
    let mut active = CoupledNeuron::new_with_regeneration(
        CoupledParameters::default(),
        geometry(),
        init,
        kinase(),
        0.0,
    )
    .unwrap();
    let mut disabled = CoupledNeuron::new(CoupledParameters::default(), geometry(), init).unwrap();
    let mut voltage_difference = 0.0f64;
    let n0 = init.pools.atp + init.pools.adp;
    let p0 = 3.0 * init.pools.atp + 2.0 * init.pools.adp + init.pools.phosphate;
    for i in 0..5000 {
        let current = if (500..600).contains(&i) { 0.1 } else { 0.0 };
        active.step(1e-5, current).unwrap();
        disabled.step(1e-5, current).unwrap();
        let a = active.snapshot();
        let b = disabled.snapshot();
        let p = a.pools;
        voltage_difference =
            voltage_difference.max((a.membrane.voltage_v - b.membrane.voltage_v).abs());
        assert!(((p.atp + p.adp + a.amp_mol) / n0 - 1.0).abs() < 1e-14);
        assert!(((3.0 * p.atp + 2.0 * p.adp + a.amp_mol + p.phosphate) / p0 - 1.0).abs() < 1e-14);
        assert!((p.atp - init.pools.atp - a.adenylate_extent_mol + a.cycles_mol).abs() < 1e-29);
        assert!(
            (energy_charge(p, a.amp_mol).unwrap() - (0.5 - 0.5 * a.cycles_mol / n0)).abs() < 1e-14
        );
        assert!(active.charge_balance_residual_c().abs() < 1e-23);
        p.validate().unwrap();
        assert!(a.amp_mol >= 0.0);
    }
    let a = active.snapshot();
    let b = disabled.snapshot();
    assert!(a.pools.atp > 0.0 && a.cycles_mol > 0.0 && a.pump_a_m2 > 0.0);
    assert_eq!(b.pools.atp, 0.0);
    assert_eq!(b.cycles_mol, 0.0);
    assert!(voltage_difference > 1e-5);
    assert!((a.sodium_reversal_v - b.sodium_reversal_v).abs() > 1e-8);
}

#[test]
fn absent_nucleotides_cannot_generate_atp_or_pump_current() {
    let mut cell = CoupledNeuron::new_with_regeneration(
        CoupledParameters::default(),
        geometry(),
        initial(0.0, 0.0),
        kinase(),
        0.0,
    )
    .unwrap();
    for _ in 0..100 {
        cell.step(1e-5, 0.0).unwrap();
    }
    let s = cell.snapshot();
    assert_eq!(s.pools.atp, 0.0);
    assert_eq!(s.pools.adp, 0.0);
    assert_eq!(s.amp_mol, 0.0);
    assert_eq!(s.pump_a_m2, 0.0);
    assert!(energy_charge(s.pools, s.amp_mol).is_err());
}

#[test]
fn disabling_regeneration_preserves_the_previous_model_trajectory() {
    let init = initial(2.0, 0.5);
    let mut old = CoupledNeuron::new(CoupledParameters::default(), geometry(), init).unwrap();
    let mut off = CoupledNeuron::new_with_regeneration(
        CoupledParameters::default(),
        geometry(),
        init,
        AdenylateKinase::default(),
        0.0,
    )
    .unwrap();
    for _ in 0..100 {
        old.step(1e-5, 0.1).unwrap();
        off.step(1e-5, 0.1).unwrap();
        assert_eq!(old.snapshot().pools, off.snapshot().pools);
        assert_eq!(old.snapshot().membrane, off.snapshot().membrane);
    }
}

#[test]
fn joint_regeneration_and_membrane_integration_converges() {
    let mut coarse = CoupledNeuron::new_with_regeneration(
        CoupledParameters::default(),
        geometry(),
        initial(0.0, 2.0),
        kinase(),
        0.0,
    )
    .unwrap();
    let mut fine = coarse.clone();
    let mut error = 0.0f64;
    for i in 0..3000 {
        let current = if (500..600).contains(&i) { 0.1 } else { 0.0 };
        coarse.step(1e-5, current).unwrap();
        fine.step(5e-6, current).unwrap();
        fine.step(5e-6, current).unwrap();
        error = error
            .max((coarse.snapshot().membrane.voltage_v - fine.snapshot().membrane.voltage_v).abs());
    }
    assert!(error < 1e-5, "voltage convergence error: {error}");
    assert!((coarse.snapshot().pools.atp - fine.snapshot().pools.atp).abs() < 1e-22);
}

#[test]
fn invalid_kinetics_and_unresolvable_steps_leave_every_resource_unchanged() {
    let init = initial(0.0, 2.0);
    assert!(
        CoupledNeuron::new_with_regeneration(isolated(), geometry(), init, kinase(), -1.0).is_err()
    );
    assert!(AdenylateKinase {
        forward_m3_mol_s: -1.0,
        ..kinase()
    }
    .validate()
    .is_err());
    assert!(AdenylateKinase {
        equilibrium_ratio: 0.0,
        ..kinase()
    }
    .validate()
    .is_err());
    assert!(kinase()
        .net_rate_mol_s(init.pools, f64::NAN, VOLUME)
        .is_err());
    let explosive = AdenylateKinase {
        forward_m3_mol_s: 1e100,
        ..kinase()
    };
    let mut cell =
        CoupledNeuron::new_with_regeneration(isolated(), geometry(), init, explosive, 0.0).unwrap();
    let before = cell.snapshot();
    assert!(cell.step(1e-5, 0.0).is_err());
    let after = cell.snapshot();
    assert_eq!(after.pools, before.pools);
    assert_eq!(after.amp_mol, before.amp_mol);
    assert_eq!(after.adenylate_extent_mol, 0.0);
    assert_eq!(after.membrane, before.membrane);
    assert_eq!(after.time_s, 0.0);
    assert_eq!(cell.injected_charge_c(), 0.0);
}
