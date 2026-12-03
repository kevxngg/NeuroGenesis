use neurogenesis_atomic_core::constants::thermal_voltage_v;
use neurogenesis_atomic_core::{
    bioenergetics::{balanced_reactions, Bioenergetics, FuelKinetics, FuelPools, ProtonBuffer},
    coupled::{
        CoupledNeuron, CoupledParameters, Geometry, InitialConditions, HH_SQUID_TEMPERATURE_K,
    },
    metabolism::{MolarPools, PumpKinetics},
    regeneration::AdenylateKinase,
};
const V: f64 = 1e-15;
fn geometry() -> Geometry {
    Geometry {
        area_m2: 1e-9,
        inside_volume_m3: V,
        outside_volume_m3: V,
    }
}
fn initial() -> InitialConditions {
    let thermal = thermal_voltage_v(HH_SQUID_TEMPERATURE_K);
    InitialConditions {
        pools: MolarPools {
            sodium_inside: 50.0 * V,
            sodium_outside: 50.0 * (0.05 / thermal).exp() * V,
            potassium_inside: 400.0 * V,
            potassium_outside: 400.0 * (-0.077 / thermal).exp() * V,
            atp: 0.02 * V,
            adp: 2.0 * V,
            phosphate: 5.0 * V,
            water: 55000.0 * V,
            protons: 1e-4 * V,
        },
        chloride_inside_mol: 40.0 * V,
        chloride_outside_mol: 40.0 * (0.0543 / thermal).exp() * V,
        voltage_v: -0.065,
    }
}
fn metabolism() -> Bioenergetics {
    Bioenergetics {
        initial: FuelPools {
            glucose: V,
            oxygen: 0.2 * V,
            nad: V,
            fad: 0.2 * V,
            ..FuelPools::default()
        },
        kinetics: FuelKinetics {
            glycolysis_max_mol_m3_s: 2.0,
            tca_max_mol_m3_s: 2.0,
            nad_respiration_max_mol_m3_s: 10.0,
            fad_respiration_max_mol_m3_s: 5.0,
            ..FuelKinetics::default()
        },
        buffer: ProtonBuffer {
            total_mol: 20.0 * V,
            ..ProtonBuffer::default()
        },
    }
}
fn demand() -> CoupledParameters {
    CoupledParameters {
        pump: PumpKinetics {
            maximum_mol_m2_s: 1e-6,
            atp_half_mol_m3: 0.001,
            ..PumpKinetics::default()
        },
        ..CoupledParameters::default()
    }
}
fn cell(bio: Bioenergetics) -> CoupledNeuron {
    CoupledNeuron::new_with_bioenergetics(
        demand(),
        geometry(),
        initial(),
        AdenylateKinase::default(),
        0.0,
        bio,
    )
    .unwrap()
}

#[test]
fn five_default_pathways_balance_every_atom_isotope_and_charge() {
    assert_eq!(balanced_reactions().unwrap().len(), 5);
}

#[test]
fn complete_aerobic_and_anaerobic_stoichiometry_has_bounded_atp_yield() {
    let fuel = FuelPools {
        glucose: 1.0,
        oxygen: 6.0,
        nad: 1.0,
        fad: 1.0,
        ..FuelPools::default()
    };
    let e = [1.0, 2.0, 10.0, 2.0, 0.0];
    let end = fuel.after(e).unwrap();
    assert_eq!(end.glucose, 0.0);
    assert_eq!(end.oxygen, 0.0);
    assert_eq!(end.carbon_dioxide, 6.0);
    assert_eq!(end.nad, 1.0);
    assert_eq!(end.fad, 1.0);
    assert_eq!(end.nadh + end.fadh2, 0.0);
    assert_eq!(FuelKinetics::default().atp_from_extents(e), 32.0);
    let anaerobic = FuelPools {
        oxygen: 0.0,
        ..fuel
    }
    .after([1.0, 0.0, 0.0, 0.0, 2.0])
    .unwrap();
    assert_eq!(anaerobic.lactate, 2.0);
    assert_eq!(anaerobic.nad, 1.0);
    assert_eq!(anaerobic.nadh, 0.0);
    assert_eq!(
        FuelKinetics::default().atp_from_extents([1.0, 0.0, 0.0, 0.0, 2.0]),
        2.0
    );
}

#[test]
fn finite_buffer_conserves_exchangeable_protons_and_can_be_exhausted() {
    let buffer = metabolism().buffer;
    let initial_h = initial().pools.protons;
    let bound0 = buffer.initial_bound_mol(initial_h, V).unwrap();
    let (free, bound) = buffer
        .equilibrate(initial_h - 5.0 * V, initial_h, V)
        .unwrap();
    assert!(free > 0.0 && bound > 0.0 && bound < bound0);
    assert!((free + bound - (initial_h + bound0 - 5.0 * V)).abs() < 1e-28);
    assert!(buffer.equilibrate(-11.0 * V, initial_h, V).is_err());
    let off = ProtonBuffer::default();
    assert_eq!(
        off.equilibrate(initial_h, initial_h, V).unwrap(),
        (initial_h, 0.0)
    );
}

#[test]
fn oxygen_and_phosphate_controls_stop_coupled_respiration_but_not_all_glycolysis() {
    let bio = metabolism();
    let mut f = bio.initial;
    f.pyruvate = V;
    f.nadh = V;
    f.fadh2 = V;
    f.oxygen = 0.0;
    let rates = bio.kinetics.rates(initial().pools, f, V).unwrap();
    assert!(rates[0] > 0.0);
    assert_eq!(rates[2], 0.0);
    assert_eq!(rates[3], 0.0);
    let mut p = initial().pools;
    p.phosphate = 0.0;
    f.oxygen = V;
    assert_eq!(
        bio.kinetics
            .atp_from_extents(bio.kinetics.rates(p, f, V).unwrap()),
        0.0
    );
    let mut p = initial().pools;
    p.atp = 0.0;
    assert_eq!(bio.kinetics.rates(p, bio.initial, V).unwrap(), [0.0; 5]);
}

#[test]
fn joint_fuel_production_supports_pumping_and_conserves_chemical_electrical_budgets() {
    let bio = metabolism();
    let init = initial();
    let mut active = cell(bio);
    let mut starved = cell(Bioenergetics {
        initial: FuelPools {
            glucose: 0.0,
            ..bio.initial
        },
        ..bio
    });
    let initial_h =
        init.pools.protons + bio.buffer.initial_bound_mol(init.pools.protons, V).unwrap();
    let mut voltage_difference = 0.0f64;
    for i in 0..20000 {
        let input = if (500..600).contains(&i) { 0.2 } else { 0.0 };
        active.step(1e-5, input).unwrap();
        starved.step(1e-5, input).unwrap();
        let s = active.snapshot();
        let p = s.pools;
        let f = s.fuels;
        let [g, t, n, ff, l] = s.metabolic_extents_mol;
        let a = s.fuel_atp_produced_mol;
        let pump = s.cycles_mol;
        assert!(
            ((6.0 * f.glucose + 3.0 * f.pyruvate + 3.0 * f.lactate + f.carbon_dioxide)
                / (6.0 * bio.initial.glucose)
                - 1.0)
                .abs()
                < 1e-13
        );
        assert!(((f.nad + f.nadh) / bio.initial.nad - 1.0).abs() < 1e-13);
        assert!(((f.fad + f.fadh2) / bio.initial.fad - 1.0).abs() < 1e-13);
        assert!(
            ((p.atp + p.adp + s.amp_mol) / (init.pools.atp + init.pools.adp) - 1.0).abs() < 1e-13
        );
        assert!((p.atp - init.pools.atp - a + pump).abs() < 1e-28);
        assert!((p.phosphate - init.pools.phosphate + a - pump).abs() < 1e-28);
        let proton_delta = 2.0 * g + 2.0 * t
            - (1.0 + bio.kinetics.nad_atp_yield) * n
            - bio.kinetics.fad_atp_yield * ff
            - l
            + pump;
        assert!((p.protons + s.buffer_bound_protons_mol - initial_h - proton_delta).abs() < 1e-27);
        assert!(a <= 32.0 * g + 1e-28);
        assert!(active.charge_balance_residual_c().abs() < 1e-22);
        p.validate().unwrap();
        f.validate().unwrap();
        voltage_difference = voltage_difference
            .max((s.membrane.voltage_v - starved.snapshot().membrane.voltage_v).abs());
    }
    let a = active.snapshot();
    let b = starved.snapshot();
    assert!(
        a.fuel_atp_produced_mol > 0.0
            && a.metabolic_extents_mol[2] > 0.0
            && a.metabolic_extents_mol[3] > 0.0
    );
    assert!(a.fuels.carbon_dioxide > 0.0 && a.fuels.oxygen < bio.initial.oxygen);
    assert!(a.pools.atp > b.pools.atp && a.cycles_mol > b.cycles_mol && a.pump_a_m2 > b.pump_a_m2);
    assert!(voltage_difference > 1e-5);
}

#[test]
fn anoxic_lactate_branch_recycles_nad_and_produces_only_substrate_level_atp() {
    let mut bio = metabolism();
    bio.initial.oxygen = 0.0;
    bio.kinetics.tca_max_mol_m3_s = 0.0;
    bio.kinetics.lactate_max_mol_m3_s = 5.0;
    let mut c = cell(bio);
    for _ in 0..10000 {
        c.step(1e-5, 0.0).unwrap();
    }
    let s = c.snapshot();
    assert_eq!(s.metabolic_extents_mol[2], 0.0);
    assert_eq!(s.metabolic_extents_mol[3], 0.0);
    assert!(s.fuels.lactate > 0.0 && s.fuel_atp_produced_mol > 0.0);
    assert_eq!(s.fuel_atp_produced_mol, 2.0 * s.metabolic_extents_mol[0]);
}

#[test]
fn disabled_fuel_paths_preserve_previous_coupled_dynamics() {
    let mut a = CoupledNeuron::new(demand(), geometry(), initial()).unwrap();
    let mut b = cell(Bioenergetics::default());
    for _ in 0..100 {
        a.step(1e-5, 0.1).unwrap();
        b.step(1e-5, 0.1).unwrap();
        assert_eq!(a.snapshot().membrane, b.snapshot().membrane);
        assert_eq!(a.snapshot().pools, b.snapshot().pools);
    }
}

#[test]
fn halving_the_step_converges_for_fuel_atp_and_voltage() {
    let mut coarse = cell(metabolism());
    let mut fine = coarse.clone();
    let mut error = 0.0f64;
    for i in 0..3000 {
        let input = if (500..600).contains(&i) { 0.2 } else { 0.0 };
        coarse.step(1e-5, input).unwrap();
        fine.step(5e-6, input).unwrap();
        fine.step(5e-6, input).unwrap();
        error = error
            .max((coarse.snapshot().membrane.voltage_v - fine.snapshot().membrane.voltage_v).abs());
    }
    assert!(error < 1e-5, "voltage convergence {error}");
    assert!((coarse.snapshot().pools.atp - fine.snapshot().pools.atp).abs() < 1e-22);
}

#[test]
fn invalid_or_unresolvable_metabolic_steps_roll_back_all_pathways_and_membrane() {
    let mut bio = metabolism();
    bio.kinetics.glycolysis_max_mol_m3_s = 1e100;
    let mut c = cell(bio);
    let before = c.snapshot();
    assert!(c.step(1e-5, 0.0).is_err());
    let after = c.snapshot();
    assert_eq!(after.pools, before.pools);
    assert_eq!(after.fuels, before.fuels);
    assert_eq!(after.membrane, before.membrane);
    assert_eq!(after.metabolic_extents_mol, [0.0; 5]);
    assert_eq!(after.time_s, 0.0);
    assert!(FuelKinetics {
        nad_atp_yield: 3.0,
        ..FuelKinetics::default()
    }
    .validate()
    .is_err());
    assert!(ProtonBuffer {
        total_mol: -1.0,
        ..ProtonBuffer::default()
    }
    .validate()
    .is_err());
    assert!(FuelPools {
        glucose: f64::NAN,
        ..FuelPools::default()
    }
    .validate()
    .is_err());
}

#[test]
fn adenylate_recycling_can_prime_glycolysis_and_share_the_atp_demand_ledger() {
    let mut init = initial();
    init.pools.atp = 0.0;
    let kinase = AdenylateKinase {
        forward_m3_mol_s: 100.0,
        equilibrium_ratio: 1.0,
    };
    let mut c = CoupledNeuron::new_with_bioenergetics(
        demand(),
        geometry(),
        init,
        kinase,
        0.0,
        metabolism(),
    )
    .unwrap();
    for _ in 0..5000 {
        c.step(1e-5, 0.0).unwrap();
    }
    let s = c.snapshot();
    assert!(s.adenylate_extent_mol > 0.0 && s.fuel_atp_produced_mol > 0.0 && s.cycles_mol > 0.0);
    assert!(
        (s.pools.atp - s.adenylate_extent_mol - s.fuel_atp_produced_mol + s.cycles_mol).abs()
            < 1e-28
    );
    assert!(((s.pools.atp + s.pools.adp + s.amp_mol) / init.pools.adp - 1.0).abs() < 1e-13);
    assert!(c.charge_balance_residual_c().abs() < 1e-22);
}
