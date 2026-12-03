use neurogenesis_atomic_core::constants::thermal_voltage_v;
use neurogenesis_atomic_core::{
    coupled::{
        CoupledNeuron, CoupledParameters, Geometry, InitialConditions, FARADAY_C_MOL,
        HH_SQUID_TEMPERATURE_K,
    },
    membrane::{HodgkinHuxley, Parameters},
    metabolism::{MolarPools, PumpKinetics, PumpPools, AVOGADRO_PER_MOL},
};

fn geometry(volume: f64) -> Geometry {
    Geometry {
        area_m2: 1e-9,
        inside_volume_m3: volume,
        outside_volume_m3: volume,
    }
}

// Synthetic concentration ratios chosen to reproduce the fixed-HH reversal
// potentials at 6.3 C; these are not measured human-cell concentrations.
fn initial(volume: f64, atp_concentration: f64) -> InitialConditions {
    let thermal = thermal_voltage_v(HH_SQUID_TEMPERATURE_K);
    InitialConditions {
        pools: MolarPools {
            sodium_inside: 50.0 * volume,
            sodium_outside: 50.0 * (0.050 / thermal).exp() * volume,
            potassium_inside: 400.0 * volume,
            potassium_outside: 400.0 * (-0.077 / thermal).exp() * volume,
            atp: atp_concentration * volume,
            adp: 0.5 * volume,
            phosphate: volume,
            water: 55000.0 * volume,
            protons: 1e-4 * volume,
        },
        chloride_inside_mol: 40.0 * volume,
        chloride_outside_mol: 40.0 * (0.0543 / thermal).exp() * volume,
        voltage_v: -0.065,
    }
}

fn blocked() -> CoupledParameters {
    CoupledParameters {
        pump: PumpKinetics {
            maximum_mol_m2_s: 0.0,
            ..PumpKinetics::default()
        },
        ..CoupledParameters::default()
    }
}

#[test]
fn joint_fluxes_preserve_ion_and_metabolite_budgets_and_capacitor_charge() {
    let init = initial(1e-15, 2.0);
    let mut cell = CoupledNeuron::new(CoupledParameters::default(), geometry(1e-15), init).unwrap();
    let mut peak = -1.0f64;
    for i in 0..3000 {
        cell.step(1e-5, if (500..600).contains(&i) { 0.1 } else { 0.0 })
            .unwrap();
        let s = cell.snapshot();
        let p = s.pools;
        let p0 = init.pools;
        assert!(
            ((p.sodium_inside + p.sodium_outside) / (p0.sodium_inside + p0.sodium_outside) - 1.0)
                .abs()
                < 1e-14
        );
        assert!(
            ((p.potassium_inside + p.potassium_outside)
                / (p0.potassium_inside + p0.potassium_outside)
                - 1.0)
                .abs()
                < 1e-14
        );
        assert!(
            ((s.chloride_inside_mol + s.chloride_outside_mol)
                / (init.chloride_inside_mol + init.chloride_outside_mol)
                - 1.0)
                .abs()
                < 1e-14
        );
        assert!(((p.atp + p.adp) / (p0.atp + p0.adp) - 1.0).abs() < 1e-14);
        assert!(
            ((3.0 * p.atp + 2.0 * p.adp + p.phosphate)
                / (3.0 * p0.atp + 2.0 * p0.adp + p0.phosphate)
                - 1.0)
                .abs()
                < 1e-14
        );
        assert!((cell.charge_balance_residual_c()).abs() < 1e-23);
        p.validate().unwrap();
        peak = peak.max(s.membrane.voltage_v);
    }
    let s = cell.snapshot();
    assert!(peak > 0.02);
    assert!(s.cycles_mol > 0.0 && s.pools.atp < init.pools.atp);
    assert!((s.sodium_reversal_v - 0.050).abs() > 1e-7);
    assert!((s.potassium_reversal_v + 0.077).abs() > 1e-7);
    assert!(s.chloride_channel_outward_mol != 0.0);
}

#[test]
fn isolated_pump_hyperpolarizes_by_one_elementary_charge_per_cycle() {
    let params = CoupledParameters {
        sodium_s_m2: 0.0,
        potassium_s_m2: 0.0,
        chloride_s_m2: 0.0,
        ..CoupledParameters::default()
    };
    let g = geometry(1e-15);
    let init = initial(1e-15, 2.0);
    let mut cell = CoupledNeuron::new(params, g, init).unwrap();
    for _ in 0..1000 {
        cell.step(1e-5, 0.0).unwrap();
    }
    let s = cell.snapshot();
    let expected = -FARADAY_C_MOL * s.cycles_mol / (params.capacitance_f_m2 * g.area_m2);
    assert!((s.membrane.voltage_v - init.voltage_v - expected).abs() < 1e-14);
    assert!(s.membrane.voltage_v < init.voltage_v);
    assert_eq!(s.sodium_channel_outward_mol, 0.0);
    assert!((init.pools.sodium_inside - s.pools.sodium_inside - 3.0 * s.cycles_mol).abs() < 1e-28);
    assert!(
        (s.pools.potassium_inside - init.pools.potassium_inside - 2.0 * s.cycles_mol).abs() < 1e-28
    );
}

#[test]
fn absent_atp_or_water_stops_pumping_without_stopping_channel_fluxes() {
    for resource in ["atp", "water"] {
        let mut init = initial(1e-15, 2.0);
        if resource == "atp" {
            init.pools.atp = 0.0;
        } else {
            init.pools.water = 0.0;
        }
        let mut starved =
            CoupledNeuron::new(CoupledParameters::default(), geometry(1e-15), init).unwrap();
        let mut off = CoupledNeuron::new(blocked(), geometry(1e-15), init).unwrap();
        for _ in 0..100 {
            starved.step(1e-5, 0.1).unwrap();
            off.step(1e-5, 0.1).unwrap();
        }
        assert_eq!(starved.snapshot().membrane, off.snapshot().membrane);
        assert_eq!(starved.snapshot().cycles_mol, 0.0);
        assert_eq!(starved.snapshot().pump_a_m2, 0.0);
        assert_ne!(starved.snapshot().sodium_channel_outward_mol, 0.0);
    }
}

#[test]
fn limited_atp_slows_the_pump_without_negative_amounts() {
    let params = CoupledParameters {
        sodium_s_m2: 0.0,
        potassium_s_m2: 0.0,
        chloride_s_m2: 0.0,
        pump: PumpKinetics {
            maximum_mol_m2_s: 1e-6,
            atp_half_mol_m3: 1e-5,
            ..PumpKinetics::default()
        },
        ..CoupledParameters::default()
    };
    let init = initial(1e-15, 1e-4);
    let mut cell = CoupledNeuron::new(params, geometry(1e-15), init).unwrap();
    let start_current = cell.snapshot().pump_a_m2;
    for _ in 0..1000 {
        cell.step(1e-5, 0.0).unwrap();
    }
    let end = cell.snapshot();
    assert!(end.pools.atp >= 0.0 && end.pools.atp < init.pools.atp * 1e-4);
    assert!(end.pump_a_m2 < start_current * 1e-4);
    assert!(end.cycles_mol <= init.pools.atp);
    assert!(cell.charge_balance_residual_c().abs() < 1e-23);
}

#[test]
fn large_reservoir_limit_matches_original_fixed_gradient_hh() {
    let mut coupled = CoupledNeuron::new(blocked(), geometry(1e-9), initial(1e-9, 2.0)).unwrap();
    let mut fixed = HodgkinHuxley::new(Parameters::default(), -0.065).unwrap();
    let mut difference = 0.0f64;
    for i in 0..3000 {
        let injected = if (500..600).contains(&i) { 0.1 } else { 0.0 };
        coupled.step(1e-5, injected).unwrap();
        fixed.step(1e-5, injected).unwrap();
        difference =
            difference.max((coupled.snapshot().membrane.voltage_v - fixed.state().voltage_v).abs());
    }
    assert!(
        difference < 1e-8,
        "fixed-gradient limit error: {difference}"
    );
}

#[test]
fn joint_integration_converges_when_the_timestep_is_halved() {
    let mut coarse = CoupledNeuron::new(
        CoupledParameters::default(),
        geometry(1e-15),
        initial(1e-15, 2.0),
    )
    .unwrap();
    let mut fine = coarse.clone();
    let mut difference = 0.0f64;
    for i in 0..3000 {
        let injected = if (500..600).contains(&i) { 0.1 } else { 0.0 };
        coarse.step(1e-5, injected).unwrap();
        fine.step(5e-6, injected).unwrap();
        fine.step(5e-6, injected).unwrap();
        difference = difference
            .max((coarse.snapshot().membrane.voltage_v - fine.snapshot().membrane.voltage_v).abs());
    }
    assert!(difference < 1e-5, "joint convergence error: {difference}");
    assert!((coarse.snapshot().cycles_mol / fine.snapshot().cycles_mol - 1.0).abs() < 1e-6);
}

#[test]
fn invalid_steps_and_unresolvable_resource_changes_roll_back_everything() {
    let mut cell = CoupledNeuron::new(
        CoupledParameters::default(),
        geometry(1e-15),
        initial(1e-15, 2.0),
    )
    .unwrap();
    let before = cell.snapshot();
    for (dt, injected) in [(0.0, 0.0), (1e-3, 0.0), (1e-5, f64::NAN), (1e-5, 1e300)] {
        assert!(cell.step(dt, injected).is_err());
        let after = cell.snapshot();
        assert_eq!(after.membrane, before.membrane);
        assert_eq!(after.pools, before.pools);
        assert_eq!(after.cycles_mol, 0.0);
        assert_eq!(after.time_s, 0.0);
        assert_eq!(cell.injected_charge_c(), 0.0);
    }
    let explosive = CoupledParameters {
        pump: PumpKinetics {
            maximum_mol_m2_s: 1e100,
            ..PumpKinetics::default()
        },
        ..CoupledParameters::default()
    };
    let mut fast = CoupledNeuron::new(explosive, geometry(1e-15), initial(1e-15, 2.0)).unwrap();
    assert!(fast.step(1e-5, 0.0).is_err());
    assert_eq!(fast.snapshot().pools, before.pools);
    assert_eq!(fast.snapshot().time_s, 0.0);
}

#[test]
fn discrete_inventory_converts_to_mean_field_and_bad_parameters_are_rejected() {
    let p = PumpPools {
        sodium_inside: 300,
        sodium_outside: 700,
        potassium_inside: 800,
        potassium_outside: 200,
        atp: 20,
        adp: 0,
        phosphate: 0,
        water: 1000,
        protons: 0,
    };
    let converted = MolarPools::from_counts(p);
    assert!((converted.atp * AVOGADRO_PER_MOL - 20.0).abs() < 1e-12);
    converted.validate().unwrap();
    let g = geometry(1e-15);
    let init = initial(1e-15, 2.0);
    assert!(CoupledNeuron::new(
        CoupledParameters::default(),
        Geometry { area_m2: 0.0, ..g },
        init
    )
    .is_err());
    assert!(CoupledNeuron::new(
        CoupledParameters {
            chloride_s_m2: -1.0,
            ..CoupledParameters::default()
        },
        g,
        init
    )
    .is_err());
    assert!(PumpKinetics {
        atp_half_mol_m3: 0.0,
        ..PumpKinetics::default()
    }
    .validate()
    .is_err());
    assert!(CoupledNeuron::new(
        CoupledParameters::default(),
        g,
        InitialConditions {
            chloride_inside_mol: 0.0,
            ..init
        }
    )
    .is_err());
}
