use neurogenesis_atomic_core::constants::thermal_voltage_v;
use neurogenesis_atomic_core::{
    bioenergetics::{Bioenergetics, FuelKinetics, FuelPools, ProtonBuffer},
    coupled::FARADAY_C_MOL,
    coupled::{
        CoupledNeuron, CoupledParameters, Geometry, InitialConditions, HH_SQUID_TEMPERATURE_K,
    },
    metabolism::{MolarPools, PumpKinetics},
    mitochondria::Mitochondria,
    mitochondrial_transport::{MatrixPools, MitochondrialTransport},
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
fn cell(bio: Bioenergetics, tr: MitochondrialTransport) -> CoupledNeuron {
    CoupledNeuron::new_with_transport(
        demand(),
        geometry(),
        initial(),
        AdenylateKinase::default(),
        0.0,
        bio,
        tr,
    )
    .unwrap()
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
fn ant_is_reversible_voltage_driven_and_requires_counter_substrates() {
    let t = MitochondrialTransport::default();
    let vm = t.matrix_volume_m3;
    let c = MolarPools {
        atp: V,
        adp: V,
        ..initial().pools
    };
    let m = MatrixPools {
        atp: vm,
        adp: vm,
        ..t.initial
    };
    let rate = |psi| t.rates(c, m, V, 1e-4, psi).unwrap()[0];
    near(rate(0.0), 0.0, 1e-29);
    assert!(rate(0.1) > 0.0 && rate(-0.1) < 0.0);
    let empty_c = MolarPools {
        atp: 0.0,
        adp: 0.0,
        ..c
    };
    assert_eq!(t.rates(empty_c, m, V, 1e-4, 0.1).unwrap()[0], 0.0);
    let empty_m = MatrixPools {
        atp: 0.0,
        adp: 0.0,
        ..m
    };
    assert_eq!(t.rates(c, empty_m, V, 1e-4, 0.1).unwrap()[0], 0.0);
    // Equilibrium ATPc*ADPm/(ATPm*ADPc)=exp(F*psi/RT).
    let psi = 8.31446261815324 * HH_SQUID_TEMPERATURE_K / FARADAY_C_MOL * 2.0_f64.ln();
    let c2 = MolarPools { atp: 2.0 * V, ..c };
    near(t.rates(c2, m, V, 1e-4, psi).unwrap()[0], 0.0, 1e-28);
}
#[test]
fn pic_follows_phosphate_and_two_proton_equivalents_without_voltage_dependence() {
    let t = MitochondrialTransport::default();
    let vm = t.matrix_volume_m3;
    let c = MolarPools {
        phosphate: V,
        ..initial().pools
    };
    let m = MatrixPools {
        phosphate: vm,
        protons: 1e-4 * vm,
        ..t.initial
    };
    near(t.rates(c, m, V, 1e-4, 0.0).unwrap()[1], 0.0, 1e-29);
    let a = t.rates(c, m, V, 2e-4, 0.1).unwrap()[1];
    let b = t.rates(c, m, V, 2e-4, -0.1).unwrap()[1];
    assert!(a > 0.0);
    assert_eq!(a, b);
    assert!(t.rates(c, m, V, 5e-5, 0.0).unwrap()[1] < 0.0);
    let c_eq = MolarPools {
        phosphate: 0.25 * V,
        ..c
    };
    near(t.rates(c_eq, m, V, 2e-4, 0.0).unwrap()[1], 0.0, 1e-28);
}
#[test]
fn carrier_rates_are_finite_bounded_at_zero_and_extreme_potential() {
    let t = MitochondrialTransport::default();
    let m = t.initial;
    let c = MolarPools {
        atp: 0.0,
        adp: 0.0,
        phosphate: 0.0,
        ..initial().pools
    };
    let empty = MatrixPools {
        atp: 0.0,
        adp: 0.0,
        phosphate: 0.0,
        ..m
    };
    assert_eq!(t.rates(c, empty, V, 0.0, 1000.0).unwrap(), [0.0, 0.0]);
    for psi in [-1000.0, 1000.0] {
        let a = t
            .rates(initial().pools, MatrixPools { atp: V, ..m }, V, 1e-4, psi)
            .unwrap();
        assert!(a[0].is_finite() && a[0].abs() <= t.ant_max_mol_s);
    }
}
#[test]
fn matrix_reactions_conserve_adenylates_and_reject_exhausted_reserves() {
    let t = MitochondrialTransport::default();
    let (m, _) = t
        .matrix_at([0.0, 1e-20, 1e-20, 1e-19, 0.0, 5e-20, 1e-19])
        .unwrap();
    near(m.atp + m.adp, t.initial.atp + t.initial.adp, 1e-30);
    near(m.phosphate, t.initial.phosphate, 1e-30);
    assert!(t.matrix_at([0.0, 0.0, 0.0, 1e-10, 0.0, 0.0, 0.0]).is_err());
    assert!(MitochondrialTransport {
        matrix_volume_m3: 0.0,
        ..t
    }
    .validate()
    .is_err());
    assert!(MitochondrialTransport {
        ant_max_mol_s: -1.0,
        ..t
    }
    .validate()
    .is_err());
}
#[test]
fn ant_delivers_matrix_atp_to_pump_and_changes_neuronal_voltage() {
    let t = MitochondrialTransport::default();
    let mut a = cell(redox(), t);
    let mut b = cell(
        redox(),
        MitochondrialTransport {
            ant_max_mol_s: 0.0,
            ..t
        },
    );
    let mut dv = 0.0_f64;
    for _ in 0..20000 {
        a.step(1e-5, 0.0).unwrap();
        b.step(1e-5, 0.0).unwrap();
        dv = dv.max((a.snapshot().membrane.voltage_v - b.snapshot().membrane.voltage_v).abs());
    }
    let on = a.snapshot();
    let off = b.snapshot();
    let tr = on.transport.unwrap();
    assert!(on.mitochondria.unwrap().atp_mol > 0.0 && tr.ant_extent_mol > 0.0);
    assert!(on.cycles_mol > off.cycles_mol && on.pump_a_m2 > off.pump_a_m2);
    assert!(off.transport.unwrap().matrix.atp > 0.0);
    assert_eq!(off.transport.unwrap().ant_extent_mol, 0.0);
    near(off.pools.atp, initial().pools.atp - off.cycles_mol, 1e-29);
    assert!(dv > 1e-4);
}
#[test]
fn pic_block_limits_synthesis_to_finite_matrix_phosphate() {
    let t = MitochondrialTransport::default();
    let mut on = cell(redox(), t);
    let mut off = cell(
        redox(),
        MitochondrialTransport {
            phosphate_max_mol_s: 0.0,
            ..t
        },
    );
    run(&mut on, 20000);
    run(&mut off, 20000);
    assert!(on.snapshot().transport.unwrap().phosphate_extent_mol > 0.0);
    let s = off.snapshot();
    assert_eq!(s.transport.unwrap().phosphate_extent_mol, 0.0);
    assert!(s.mitochondria.unwrap().atp_mol <= t.initial.phosphate + 1e-29);
    assert!(on.snapshot().mitochondria.unwrap().atp_mol > s.mitochondria.unwrap().atp_mol);
}
#[test]
fn global_atp_phosphorus_and_three_proton_pools_balance_with_fuel() {
    let t = MitochondrialTransport::default();
    let bio = fuel();
    let mut c = cell(bio, t);
    run(&mut c, 10000);
    let s = c.snapshot();
    let m = s.transport.unwrap();
    let ims = s.mitochondria.unwrap();
    let [g, tc, n, _, l] = s.metabolic_extents_mol;
    assert!(g > 0.0 && tc > 0.0 && ims.atp_mol > 0.0);
    near(
        s.pools.atp + m.matrix.atp - initial().pools.atp - t.initial.atp,
        s.fuel_atp_produced_mol - s.cycles_mol + s.adenylate_extent_mol,
        1e-28,
    );
    near(
        s.pools.atp + s.pools.adp + s.amp_mol + m.matrix.atp + m.matrix.adp,
        initial().pools.atp + initial().pools.adp + t.initial.atp + t.initial.adp,
        1e-28,
    );
    let phosphate = |p: MolarPools| 3.0 * p.atp + 2.0 * p.adp + p.phosphate;
    near(
        phosphate(s.pools) + s.amp_mol + phosphate(m.matrix.as_molar()),
        phosphate(initial().pools) + phosphate(t.initial.as_molar()),
        1e-28,
    );
    let h0 = initial().pools.protons
        + bio
            .buffer
            .initial_bound_mol(initial().pools.protons, V)
            .unwrap()
        + t.initial.protons
        + t.matrix_buffer
            .initial_bound_mol(t.initial.protons, t.matrix_volume_m3)
            .unwrap()
        + t.mitochondria.initial_protons_mol
        + t.mitochondria
            .buffer
            .initial_bound_mol(
                t.mitochondria.initial_protons_mol,
                t.mitochondria.intermembrane_volume_m3,
            )
            .unwrap();
    let h = s.pools.protons
        + s.buffer_bound_protons_mol
        + m.matrix.protons
        + m.matrix_bound_protons_mol
        + ims.protons_mol
        + ims.bound_protons_mol;
    near(
        h - h0,
        s.cycles_mol + 2.0 * g + 2.0 * tc - n - l - ims.atp_mol,
        1e-28,
    );
    let raw = t.mitochondria.transfer(
        s.metabolic_extents_mol[2],
        s.metabolic_extents_mol[3],
        ims.atp_mol,
        ims.leak_extent_mol,
    );
    near(
        ims.transferred_protons_mol,
        raw - 2.0 * m.phosphate_extent_mol,
        1e-29,
    );
    near(ims.transferred_charge_mol, raw - m.ant_extent_mol, 1e-29);
    near(
        t.mitochondria.capacitance_f * (ims.psi_v - t.mitochondria.initial_psi_v),
        FARADAY_C_MOL * ims.transferred_charge_mol,
        1e-26,
    );
    assert!(c.charge_balance_residual_c().abs() < 1e-21);
}
#[test]
fn no_oxygen_or_synthase_leaves_no_oxidative_atp_to_export() {
    let t = MitochondrialTransport::default();
    let mut no_o2 = redox();
    no_o2.initial.oxygen = 0.0;
    let mut a = cell(no_o2, t);
    let mut b = cell(
        redox(),
        MitochondrialTransport {
            mitochondria: Mitochondria {
                synthase_max_mol_s: 0.0,
                ..t.mitochondria
            },
            ..t
        },
    );
    run(&mut a, 10000);
    run(&mut b, 10000);
    assert_eq!(a.snapshot().mitochondria.unwrap().atp_mol, 0.0);
    assert_eq!(b.snapshot().mitochondria.unwrap().atp_mol, 0.0);
    // ANT can run backwards and import some of the initial cytosolic ATP.
    assert!(a.snapshot().transport.unwrap().ant_extent_mol <= 0.0);
}
#[test]
fn halving_step_converges_for_carrier_fluxes_psi_atp_and_spiking_membrane() {
    let mut a = cell(fuel(), MitochondrialTransport::default());
    let mut b = a.clone();
    let mut dv = 0.0_f64;
    for i in 0..5000 {
        let input = if (500..600).contains(&i) { 0.2 } else { 0.0 };
        a.step(1e-5, input).unwrap();
        b.step(5e-6, input).unwrap();
        b.step(5e-6, input).unwrap();
        dv = dv.max((a.snapshot().membrane.voltage_v - b.snapshot().membrane.voltage_v).abs());
    }
    assert!(dv < 1e-5, "voltage convergence {dv}");
    near(a.snapshot().pools.atp, b.snapshot().pools.atp, 1e-22);
    near(
        a.snapshot().mitochondria.unwrap().psi_v,
        b.snapshot().mitochondria.unwrap().psi_v,
        1e-6,
    );
    near(
        a.snapshot().transport.unwrap().ant_extent_mol,
        b.snapshot().transport.unwrap().ant_extent_mol,
        1e-22,
    );
}
#[test]
fn unresolvable_transport_step_rolls_back_every_compartment() {
    let t = MitochondrialTransport {
        phosphate_max_mol_s: 1e100,
        ..MitochondrialTransport::default()
    };
    let mut c = cell(redox(), t);
    let before = c.snapshot();
    assert!(c.step(1e-5, 0.0).is_err());
    let after = c.snapshot();
    assert_eq!(after.pools, before.pools);
    assert_eq!(
        after.transport.unwrap().matrix,
        before.transport.unwrap().matrix
    );
    assert_eq!(after.membrane, before.membrane);
    assert_eq!(after.fuels, before.fuels);
    assert_eq!(after.time_s, 0.0);
    assert_eq!(
        after.mitochondria.unwrap().protons_mol,
        before.mitochondria.unwrap().protons_mol
    );
}
#[test]
fn cytosolic_recycling_and_matrix_synthesis_share_only_explicit_ant_flux() {
    let t = MitochondrialTransport::default();
    let mut init = initial();
    init.pools.atp = 0.0;
    let mut c = CoupledNeuron::new_with_transport(
        demand(),
        geometry(),
        init,
        AdenylateKinase {
            forward_m3_mol_s: 100.0,
            equilibrium_ratio: 1.0,
        },
        0.0,
        fuel(),
        t,
    )
    .unwrap();
    run(&mut c, 5000);
    let s = c.snapshot();
    let a = s.transport.unwrap().ant_extent_mol;
    assert!(
        s.adenylate_extent_mol > 0.0
            && s.metabolic_extents_mol[0] > 0.0
            && s.mitochondria.unwrap().atp_mol > 0.0
    );
    near(
        s.pools.atp,
        s.adenylate_extent_mol + 2.0 * s.metabolic_extents_mol[0] + a - s.cycles_mol,
        1e-28,
    );
}
