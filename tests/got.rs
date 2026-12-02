use neurogenesis_atomic_core::constants::thermal_voltage_v;
use neurogenesis_atomic_core::{
    bioenergetics::{Bioenergetics, FuelKinetics, FuelPools, ProtonBuffer},
    coupled::{
        CoupledNeuron, CoupledParameters, Geometry, InitialConditions, HH_SQUID_TEMPERATURE_K,
    },
    enzyme_calibration::EnzymeCalibration,
    got::Got,
    metabolism::{MolarPools, PumpKinetics},
    mitochondrial_transport::MitochondrialTransport,
    redox_shuttles::NadPool,
    regeneration::AdenylateKinase,
    shuttle_enzymes::ShuttleEnzymes,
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
    b.initial.nad = 0.0;
    b.kinetics.nad_atp_yield = 0.0;
    b.kinetics.fad_atp_yield = 0.0;
    b
}
fn isolated() -> Bioenergetics {
    let mut b = fuel();
    b.initial.glucose = 0.0;
    b
}
fn model() -> ShuttleEnzymes {
    let mut m = ShuttleEnzymes::default();
    m.redox.cytosol = NadPool {
        nad: 0.5 * V,
        nadh: 0.5 * V,
    };
    m
}
fn cell(b: Bioenergetics, m: ShuttleEnzymes) -> CoupledNeuron {
    CoupledNeuron::new_with_enzymes(
        demand(),
        geometry(),
        initial(),
        AdenylateKinase::default(),
        0.0,
        b,
        MitochondrialTransport::default(),
        m,
    )
    .unwrap()
}
fn near(a: f64, b: f64, t: f64) {
    assert!((a - b).abs() < t, "{a:e} != {b:e}");
}
fn calibrated() -> ShuttleEnzymes {
    EnzymeCalibration::human_liver()
        .with_mitochondrial_mdh2()
        .with_human_got()
        .apply(model())
        .unwrap()
}
fn fast() -> ShuttleEnzymes {
    let mut m = calibrated();
    for protein in m.proteins.iter_mut().take(6) {
        protein.amount_mol *= 10.0;
    }
    m
}
fn run_fine(c: &mut CoupledNeuron) {
    for _ in 0..80000 {
        c.step(2.5e-6, 0.0).unwrap();
    }
}
#[test]
fn three_human_apparent_assays_recover_capacity_and_half_saturation() {
    let g1 = Got::human_got1();
    let g2 = Got::human_got2();
    near(g1.turnover([2.1, 0.25, 0.0, 0.0]).unwrap(), 66.15, 1e-10);
    near(g1.turnover([0.0, 0.0, 0.2, 8.5]).unwrap(), -114.75, 1e-10);
    near(g2.turnover([0.41, 20.0, 0.0, 0.0]).unwrap(), 23.23, 1e-10);
    near(g1.forward_per_s, 185.22, 1e-10);
    near(g1.kp, 0.0063, 1e-14);
}
#[test]
fn both_isoenzymes_share_equilibrium_and_reverse_at_the_correct_product_ratio() {
    for g in [Got::human_got1(), Got::human_got2()] {
        near(g.equilibrium().unwrap(), 0.147, 1e-14);
        near(g.turnover([1.0, 1.0, 0.147, 1.0]).unwrap(), 0.0, 1e-10);
        assert!(g.turnover([1.0, 1.0, 0.0735, 1.0]).unwrap() > 0.0);
        assert!(g.turnover([1.0, 1.0, 0.294, 1.0]).unwrap() < 0.0);
    }
}
#[test]
fn ping_pong_rates_handle_zero_extreme_and_invalid_concentrations() {
    for g in [Got::human_got1(), Got::human_got2()] {
        assert_eq!(g.turnover([0.0; 4]).unwrap(), 0.0);
        assert_eq!(g.turnover([1.0, 0.0, 0.0, 0.0]).unwrap(), 0.0);
        assert!(g.turnover([1e308; 4]).unwrap().is_finite());
        assert!(g.turnover([-1.0, 0.0, 0.0, 0.0]).is_err());
        for x in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            let mut m = g;
            m.kb = x;
            assert!(m.validate().is_err());
        }
    }
}
#[test]
fn finite_cosubstrate_dependence_is_distinct_from_intrinsic_turnover() {
    let g = Got::human_got1();
    for b in [0.05, 0.25, 1.0, 20.0] {
        let apparent = g.forward_per_s * b / (g.kb + b);
        let km = g.ka * b / (g.kb + b);
        near(
            g.turnover([km, b, 0.0, 0.0]).unwrap(),
            apparent / 2.0,
            1e-10,
        );
    }
}
#[test]
fn got2_forward_assays_cannot_identify_the_reverse_shape() {
    let g = Got::human_got2();
    let low = g.with_reverse_affinities(0.001, 10.0).unwrap();
    let high = g.with_reverse_affinities(0.1, 10.0).unwrap();
    for a in [0.05, 0.41, 1.0, 3.0] {
        near(
            low.turnover([a, 20.0, 0.0, 0.0]).unwrap(),
            high.turnover([a, 20.0, 0.0, 0.0]).unwrap(),
            1e-10,
        );
    }
    near(
        low.equilibrium().unwrap(),
        high.equilibrium().unwrap(),
        1e-14,
    );
    assert!(
        (low.turnover([0.0, 0.0, 0.001, 2.0]).unwrap()
            - high.turnover([0.0, 0.0, 0.001, 2.0]).unwrap())
        .abs()
            > 1e-3
    );
}
#[test]
fn optional_got_profile_preserves_abundance_and_the_previous_mode() {
    let old = EnzymeCalibration::human_liver().with_mitochondrial_mdh2();
    assert!(old.got1.is_none() && old.got2.is_none());
    let p = old.with_human_got();
    let m = p.apply(model()).unwrap();
    near(
        m.proteins[5].amount_mol,
        model().proteins[5].amount_mol,
        1e-30,
    );
    near(
        m.proteins[3].turnover_per_s,
        p.got2.unwrap().reverse_per_s,
        1e-10,
    );
    near(
        m.proteins[5].turnover_per_s,
        p.got1.unwrap().forward_per_s,
        1e-10,
    );
}
#[test]
fn got2_is_inserted_in_the_reverse_assay_direction_in_matrix() {
    let mut m = model();
    m.initial.matrix[0] = 0.001 * V;
    let profile = EnzymeCalibration::human_liver()
        .with_mitochondrial_mdh2()
        .with_human_got();
    let c = cell(isolated(), profile.apply(m).unwrap());
    let s = c.snapshot();
    let g = profile.got2.unwrap();
    let pools = s.enzymes.unwrap().pools;
    let expected = -model().proteins[3].amount_mol
        * g.turnover([
            pools.matrix[2] / 2e-16,
            pools.matrix[4] / 2e-16,
            pools.matrix[0] / 2e-16,
            pools.matrix[3] / 2e-16,
        ])
        .unwrap();
    near(s.enzymes.unwrap().rates_mol_s[3], expected, 1e-27);
    assert!(expected > 0.0);
}
#[test]
fn calibrating_both_isoenzymes_changes_the_interpretation_of_got2_alone() {
    let p = EnzymeCalibration::human_liver()
        .with_mitochondrial_mdh2()
        .with_human_got();
    let mut only2 = p;
    only2.got1 = None;
    let mut a = cell(isolated(), p.apply(model()).unwrap());
    let mut b = cell(isolated(), only2.apply(model()).unwrap());
    run_fine(&mut a);
    run_fine(&mut b);
    assert!(a.snapshot().metabolic_extents_mol[2] > 0.0);
    assert_eq!(a.snapshot().mitochondria.unwrap().atp_mol, 0.0);
    assert!(b.snapshot().mitochondria.unwrap().atp_mol > 0.0);
}
#[test]
fn got_inhibition_preserves_finite_substrate_limits_and_changes_pump_voltage() {
    let mut active = cell(isolated(), fast());
    run_fine(&mut active);
    let s = active.snapshot();
    assert!(s.mitochondria.unwrap().atp_mol > 0.0 && s.transport.unwrap().ant_extent_mol > 0.0);
    for i in [3, 5] {
        let mut m = fast();
        m.proteins[i].amount_mol = 0.0;
        let mut c = cell(isolated(), m);
        run_fine(&mut c);
        let b = c.snapshot();
        let en = b.enzymes.unwrap();
        assert_eq!(en.extents_mol[i], 0.0);
        assert_eq!(b.mitochondria.unwrap().atp_mol, 0.0);
        if i == 5 {
            assert!(en.extents_mol[0] <= m.initial.cytosol[0] + 1e-28);
        } else {
            assert!(en.extents_mol[1] <= m.initial.matrix[4] + 1e-28);
        }
        assert!(s.cycles_mol > b.cycles_mol);
        assert!((s.membrane.voltage_v - b.membrane.voltage_v).abs() > 1e-4);
        assert!(c.charge_balance_residual_c().abs() < 1e-21);
    }
}
#[test]
fn oxygen_is_required_for_respiratory_atp_in_the_joint_got_profile() {
    let mut b = isolated();
    b.initial.oxygen = 0.0;
    let mut c = cell(b, fast());
    run_fine(&mut c);
    assert_eq!(c.snapshot().metabolic_extents_mol[2], 0.0);
    assert_eq!(c.snapshot().mitochondria.unwrap().atp_mol, 0.0);
}
fn no_ant() -> CoupledNeuron {
    let tr = MitochondrialTransport {
        ant_max_mol_s: 0.0,
        ..Default::default()
    };
    CoupledNeuron::new_with_enzymes(
        demand(),
        geometry(),
        initial(),
        AdenylateKinase::default(),
        0.0,
        isolated(),
        tr,
        fast(),
    )
    .unwrap()
}
#[test]
fn ant_blocked_retains_matrix_atp_and_cannot_sustain_the_pump() {
    let mut c = no_ant();
    run_fine(&mut c);
    let s = c.snapshot();
    assert!(s.mitochondria.unwrap().atp_mol > 0.0 && s.transport.unwrap().matrix.atp > 0.0);
    assert_eq!(s.transport.unwrap().ant_extent_mol, 0.0);
    assert!(s.pools.atp < 1e-25);
}
#[test]
fn half_step_converges_through_late_ant_block_stiffness_without_clamping() {
    let mut a = no_ant();
    let mut b = a.clone();
    let mut dv = 0.0_f64;
    for i in 0..80000 {
        let input = if (2000..2400).contains(&i) { 0.2 } else { 0.0 };
        a.step(2.5e-6, input).unwrap();
        b.step(1.25e-6, input).unwrap();
        b.step(1.25e-6, input).unwrap();
        dv = dv.max((a.snapshot().membrane.voltage_v - b.snapshot().membrane.voltage_v).abs());
    }
    assert!(dv < 1e-6);
    near(
        a.snapshot().mitochondria.unwrap().psi_v,
        b.snapshot().mitochondria.unwrap().psi_v,
        1e-7,
    );
    near(
        a.snapshot().transport.unwrap().matrix.atp,
        b.snapshot().transport.unwrap().matrix.atp,
        1e-22,
    );
    for (x, y) in a
        .snapshot()
        .enzymes
        .unwrap()
        .extents_mol
        .into_iter()
        .zip(b.snapshot().enzymes.unwrap().extents_mol)
    {
        near(x, y, 1e-22);
    }
}
#[test]
fn unresolvable_got_capacity_is_rejected_transactionally() {
    let mut m = calibrated();
    m.initial.matrix[0] = 0.001 * V;
    m.proteins[3].turnover_per_s = 1e100;
    let mut c = cell(isolated(), m);
    let before = c.snapshot();
    assert!(c.step(2.5e-6, 0.0).is_err());
    let after = c.snapshot();
    assert_eq!(after.time_s, 0.0);
    assert_eq!(after.pools, before.pools);
    assert_eq!(after.enzymes.unwrap().pools, before.enzymes.unwrap().pools);
    assert_eq!(after.membrane, before.membrane);
}
