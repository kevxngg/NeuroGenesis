use neurogenesis_atomic_core::constants::thermal_voltage_v;
use neurogenesis_atomic_core::{
    bioenergetics::{Bioenergetics, FuelKinetics, FuelPools, ProtonBuffer},
    coupled::FARADAY_C_MOL,
    coupled::{
        CoupledNeuron, CoupledParameters, Geometry, InitialConditions, HH_SQUID_TEMPERATURE_K,
    },
    metabolism::{MolarPools, PumpKinetics},
    mitochondria::Mitochondria,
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
fn cell(bio: Bioenergetics, mito: Mitochondria) -> CoupledNeuron {
    CoupledNeuron::new_with_mitochondria(
        demand(),
        geometry(),
        initial(),
        AdenylateKinase::default(),
        0.0,
        bio,
        Some(mito),
    )
    .unwrap()
}
fn fuel() -> Bioenergetics {
    let mut b = metabolism();
    b.kinetics.nad_atp_yield = 0.0;
    b.kinetics.fad_atp_yield = 0.0;
    b
}
fn redox() -> Bioenergetics {
    let mut b = fuel();
    b.initial.glucose = 0.0;
    b.initial.nadh = V;
    b.initial.fadh2 = 0.2 * V;
    b
}
fn run(c: &mut CoupledNeuron, steps: usize) {
    for _ in 0..steps {
        c.step(1e-5, 0.0).unwrap();
    }
}
fn near(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() < tol, "{a:e} != {b:e}");
}

#[test]
fn pmf_contains_both_voltage_and_concentration_and_gates_energy() {
    let m = Mitochondria::default();
    let p = initial().pools;
    let s = m.measure(p, V, [0.0; 4]).unwrap();
    near(s.proton_motive_force_v, 0.0, 1e-15);
    assert_eq!(s.synthase_mol_s, 0.0);
    let energized = Mitochondria {
        initial_psi_v: 0.18,
        ..m
    };
    assert!(energized.measure(p, V, [0.0; 4]).unwrap().synthase_mol_s > 0.0);
    for empty in [
        MolarPools { adp: 0.0, ..p },
        MolarPools {
            phosphate: 0.0,
            ..p
        },
    ] {
        assert_eq!(
            energized
                .measure(empty, V, [0.0; 4])
                .unwrap()
                .synthase_mol_s,
            0.0
        );
    }
    let stalled = Mitochondria {
        initial_psi_v: 0.3,
        ..m
    }
    .measure(p, V, [0.0; 4])
    .unwrap();
    assert_eq!(stalled.nad_drive, 0.0);
    assert_eq!(stalled.fad_drive, 0.0);
    let acidic = Mitochondria {
        initial_protons_mol: 1e-19,
        ..m
    };
    near(
        acidic
            .measure(p, V, [0.0; 4])
            .unwrap()
            .proton_motive_force_v,
        8.31446261815324 * HH_SQUID_TEMPERATURE_K / FARADAY_C_MOL * 10.0_f64.ln(),
        1e-15,
    );
}
#[test]
fn finite_proton_transport_has_exact_stoichiometry_and_capacitor_charge() {
    let m = Mitochondria::default();
    let e = [1e-19, 2e-19, 1e-19, -1e-19];
    let s = m.measure(initial().pools, V, e).unwrap();
    near(s.transferred_protons_mol, 1.9e-18, 1e-32);
    near(
        m.capacitance_f * (s.psi_v - m.initial_psi_v),
        FARADAY_C_MOL * s.transferred_protons_mol,
        1e-28,
    );
    let bound0 = m
        .buffer
        .initial_bound_mol(m.initial_protons_mol, m.intermembrane_volume_m3)
        .unwrap();
    near(
        s.protons_mol + s.bound_protons_mol - m.initial_protons_mol - bound0,
        s.transferred_protons_mol,
        1e-30,
    );
    assert!(m
        .measure(initial().pools, V, [0.0, 0.0, 1e-12, 0.0])
        .is_err());
}
#[test]
fn passive_leak_returns_protons_in_either_direction_and_dissipates() {
    for psi in [-0.1, 0.1] {
        let m = Mitochondria {
            initial_psi_v: psi,
            ..Mitochondria::default()
        };
        let s = m.measure(initial().pools, V, [0.0; 4]).unwrap();
        assert!(s.leak_mol_s * s.proton_motive_force_v > 0.0);
        assert!(s.leak_mol_s * psi > 0.0);
    }
}
#[test]
fn rejects_double_counting_oxidative_yields_and_invalid_parameters() {
    assert!(CoupledNeuron::new_with_mitochondria(
        demand(),
        geometry(),
        initial(),
        AdenylateKinase::default(),
        0.0,
        metabolism(),
        Some(Mitochondria::default())
    )
    .is_err());
    for m in [
        Mitochondria {
            capacitance_f: 0.0,
            ..Mitochondria::default()
        },
        Mitochondria {
            protons_per_atp: f64::NAN,
            ..Mitochondria::default()
        },
        Mitochondria {
            leak_mol_s_v: -1.0,
            ..Mitochondria::default()
        },
    ] {
        assert!(m.validate().is_err());
    }
}
#[test]
fn respiration_charges_gradient_and_synthase_supports_pump_and_membrane() {
    let mut on = cell(redox(), Mitochondria::default());
    let mut off = cell(
        redox(),
        Mitochondria {
            synthase_max_mol_s: 0.0,
            ..Mitochondria::default()
        },
    );
    let mut voltage_difference = 0.0_f64;
    for _ in 0..15000 {
        on.step(1e-5, 0.0).unwrap();
        off.step(1e-5, 0.0).unwrap();
        voltage_difference = voltage_difference
            .max((on.snapshot().membrane.voltage_v - off.snapshot().membrane.voltage_v).abs());
        assert!(on.charge_balance_residual_c().abs() < 1e-21);
    }
    let a = on.snapshot();
    let b = off.snapshot();
    let m = a.mitochondria.unwrap();
    assert!(m.psi_v > 0.0 && m.atp_mol > 0.0 && a.metabolic_extents_mol[2] > 0.0);
    assert_eq!(b.mitochondria.unwrap().atp_mol, 0.0);
    assert!(a.cycles_mol > b.cycles_mol && a.pump_a_m2 > b.pump_a_m2);
    assert!(voltage_difference > 1e-4);
    near(
        a.pools.atp - initial().pools.atp,
        m.atp_mol - a.cycles_mol,
        1e-29,
    );
}
#[test]
fn oxygen_required_to_build_gradient_and_high_leak_uncouples_respiration() {
    let mut b = redox();
    b.initial.oxygen = 0.0;
    let mut anoxic = cell(b, Mitochondria::default());
    run(&mut anoxic, 10000);
    assert_eq!(anoxic.snapshot().mitochondria.unwrap().atp_mol, 0.0);
    assert_eq!(anoxic.snapshot().metabolic_extents_mol[2], 0.0);
    let mut on = cell(redox(), Mitochondria::default());
    let mut leaky = cell(
        redox(),
        Mitochondria {
            leak_mol_s_v: 1e-12,
            ..Mitochondria::default()
        },
    );
    run(&mut on, 10000);
    run(&mut leaky, 10000);
    assert!(leaky.snapshot().fuels.oxygen < redox().initial.oxygen);
    assert!(
        leaky.snapshot().mitochondria.unwrap().atp_mol
            < on.snapshot().mitochondria.unwrap().atp_mol * 0.1
    );
}
#[test]
fn glycolysis_tca_and_oxidative_atp_share_finite_proton_and_adenylate_ledgers() {
    let b = fuel();
    let m = Mitochondria::default();
    let mut c = cell(b, m);
    run(&mut c, 10000);
    let s = c.snapshot();
    let ms = s.mitochondria.unwrap();
    let [g, t, n, _, l] = s.metabolic_extents_mol;
    assert!(g > 0.0 && t > 0.0 && ms.atp_mol > 0.0);
    near(s.fuel_atp_produced_mol, 2.0 * g + t + ms.atp_mol, 1e-29);
    near(
        s.pools.atp + s.pools.adp + s.amp_mol,
        initial().pools.atp + initial().pools.adp,
        1e-29,
    );
    let h0 = initial().pools.protons;
    let hb0 = b.buffer.initial_bound_mol(h0, V).unwrap();
    let hi0 = m.initial_protons_mol
        + m.buffer
            .initial_bound_mol(m.initial_protons_mol, m.intermembrane_volume_m3)
            .unwrap();
    near(
        s.pools.protons + s.buffer_bound_protons_mol + ms.protons_mol + ms.bound_protons_mol
            - h0
            - hb0
            - hi0,
        s.cycles_mol + 2.0 * g + 2.0 * t - n - l - ms.atp_mol,
        1e-28,
    );
}
#[test]
fn precharged_gradient_is_finite_energy_and_discharges_without_oxygen() {
    let mut b = redox();
    b.initial.oxygen = 0.0;
    let m = Mitochondria {
        initial_psi_v: 0.18,
        ..Mitochondria::default()
    };
    let mut c = cell(b, m);
    run(&mut c, 5000);
    let s = c.snapshot().mitochondria.unwrap();
    assert!(s.atp_mol > 0.0 && s.psi_v < 0.18);
    assert!(s.atp_mol < m.capacitance_f * 0.18 / (FARADAY_C_MOL * m.protons_per_atp));
}
#[test]
fn half_step_converges_for_gradient_atp_and_spiking_voltage() {
    let mut c = cell(fuel(), Mitochondria::default());
    let mut f = c.clone();
    let mut error = 0.0_f64;
    for i in 0..5000 {
        let input = if (500..600).contains(&i) { 0.2 } else { 0.0 };
        c.step(1e-5, input).unwrap();
        f.step(5e-6, input).unwrap();
        f.step(5e-6, input).unwrap();
        error =
            error.max((c.snapshot().membrane.voltage_v - f.snapshot().membrane.voltage_v).abs());
    }
    assert!(error < 1e-5, "V error {error}");
    near(
        c.snapshot().mitochondria.unwrap().psi_v,
        f.snapshot().mitochondria.unwrap().psi_v,
        1e-6,
    );
    near(c.snapshot().pools.atp, f.snapshot().pools.atp, 1e-22);
}
#[test]
fn unresolvable_proton_transfer_rolls_back_all_compartments() {
    let mut c = cell(
        redox(),
        Mitochondria {
            leak_mol_s_v: 1e100,
            initial_psi_v: 0.1,
            ..Mitochondria::default()
        },
    );
    let before = c.snapshot();
    assert!(c.step(1e-5, 0.0).is_err());
    let after = c.snapshot();
    assert_eq!(after.pools, before.pools);
    assert_eq!(after.fuels, before.fuels);
    assert_eq!(after.membrane, before.membrane);
    assert_eq!(after.time_s, 0.0);
    assert_eq!(
        after.mitochondria.unwrap().psi_v,
        before.mitochondria.unwrap().psi_v
    );
}

#[test]
fn reversed_gradient_integrates_signed_leak_without_creating_atp() {
    let mut b = redox();
    b.initial.oxygen = 0.0;
    let m = Mitochondria {
        initial_psi_v: -0.05,
        ..Mitochondria::default()
    };
    let mut c = cell(b, m);
    run(&mut c, 5000);
    let s = c.snapshot().mitochondria.unwrap();
    assert!(s.leak_extent_mol < 0.0 && s.psi_v > m.initial_psi_v);
    assert_eq!(s.atp_mol, 0.0);
    assert!(c.charge_balance_residual_c().abs() < 1e-21);
}
