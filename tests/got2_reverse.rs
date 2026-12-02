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
        .with_got2_reverse_assay()
        .unwrap()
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
fn fine(c: &mut CoupledNeuron, steps: usize) {
    for _ in 0..steps {
        c.step(2.5e-6, 0.0).unwrap();
    }
}
fn reverse(kp: f64) -> Got {
    Got::human_got2()
        .with_reverse_glutamate_assay(8.91, 0.2, kp)
        .unwrap()
}
#[test]
fn finite_oaa_apparent_km_is_not_assigned_as_intrinsic_glutamate_km() {
    let g = reverse(0.01);
    near(g.kq, 9.3555, 1e-12);
    assert_ne!(g.kq, 8.91);
    near(g.kq * 0.2 / (g.kp + 0.2), 8.91, 1e-12);
    near(g.equilibrium().unwrap(), 0.147, 1e-14);
}
#[test]
fn published_reverse_km_normalizes_dose_curves_without_fabricating_capacity() {
    for kp in [0.001, 0.01, 0.1] {
        let g = reverse(kp);
        let capacity = g.reverse_per_s * 0.2 / (kp + 0.2);
        for q in [0.781, 1.5625, 8.91, 25.0, 50.0] {
            near(
                -g.turnover([0.0, 0.0, 0.2, q]).unwrap() / capacity,
                q / (8.91 + q),
                1e-12,
            );
        }
    }
}
#[test]
fn reverse_constraint_leaves_a_family_of_capacities_with_identical_forward_assays() {
    let low = reverse(0.001);
    let high = reverse(0.1);
    for a in [0.05, 0.41, 1.0, 3.0] {
        near(
            low.turnover([a, 20.0, 0.0, 0.0]).unwrap(),
            high.turnover([a, 20.0, 0.0, 0.0]).unwrap(),
            1e-10,
        );
    }
    let app = |g: Got| g.reverse_per_s * 0.2 / (g.kp + 0.2);
    near(app(high) / app(low), 100.0, 1e-10);
}
#[test]
fn invalid_reverse_assay_conditions_are_rejected() {
    let g = Got::human_got2();
    for x in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(g.with_reverse_glutamate_assay(x, 0.2, 0.01).is_err());
        assert!(g.with_reverse_glutamate_assay(8.91, x, 0.01).is_err());
        assert!(g.with_reverse_glutamate_assay(8.91, 0.2, x).is_err());
    }
}
#[test]
fn reverse_profile_is_optional_and_preserves_other_enzymes_and_site_amount() {
    let old = EnzymeCalibration::human_liver()
        .with_mitochondrial_mdh2()
        .with_human_got();
    let new = old.with_got2_reverse_assay().unwrap();
    near(
        new.got1.unwrap().forward_per_s,
        old.got1.unwrap().forward_per_s,
        1e-12,
    );
    near(
        new.got2.unwrap().forward_per_s,
        old.got2.unwrap().forward_per_s,
        1e-12,
    );
    let m = new.apply(model()).unwrap();
    near(
        m.proteins[3].amount_mol,
        model().proteins[3].amount_mol,
        1e-30,
    );
    near(
        m.proteins[3].turnover_per_s,
        new.got2.unwrap().reverse_per_s,
        1e-10,
    );
}
#[test]
fn reverse_assay_builder_does_not_enable_unrequested_got1_calibration() {
    let p = EnzymeCalibration::human_liver()
        .with_got2_reverse_assay()
        .unwrap();
    assert!(p.got1.is_none() && p.mdh2.is_none());
    assert!(p.got2.is_some());
}
#[test]
fn both_previous_and_updated_profiles_produce_atp_after_the_200ms_startup_window() {
    let previous = EnzymeCalibration::human_liver()
        .with_mitochondrial_mdh2()
        .with_human_got()
        .apply(model())
        .unwrap();
    for m in [previous, calibrated()] {
        let mut c = cell(isolated(), m);
        fine(&mut c, 80000);
        assert_eq!(c.snapshot().mitochondria.unwrap().atp_mol, 0.0);
        fine(&mut c, 320000);
        let s = c.snapshot();
        assert!(s.mitochondria.unwrap().atp_mol > 0.0 && s.transport.unwrap().ant_extent_mol > 0.0);
        assert!(s.metabolic_extents_mol[2] > 0.0 && s.pools.atp > 0.0);
        assert!(c.charge_balance_residual_c().abs() < 1e-21);
    }
}
#[test]
fn time_matched_one_second_oxygen_and_mdh2_blocks_prevent_respiratory_atp() {
    let mut b = isolated();
    b.initial.oxygen = 0.0;
    let mut m = calibrated();
    m.proteins[2].amount_mol = 0.0;
    for mut c in [cell(b, calibrated()), cell(isolated(), m)] {
        fine(&mut c, 400000);
        let s = c.snapshot();
        assert_eq!(s.metabolic_extents_mol[2], 0.0);
        assert_eq!(s.mitochondria.unwrap().atp_mol, 0.0);
    }
}
#[test]
fn reverse_profile_capacity_sensitivity_connects_atp_export_pump_and_voltage() {
    let mut a = cell(isolated(), fast());
    let mut b = cell(isolated(), calibrated());
    fine(&mut a, 80000);
    fine(&mut b, 80000);
    let x = a.snapshot();
    let y = b.snapshot();
    assert!(x.mitochondria.unwrap().atp_mol > 0.0 && x.transport.unwrap().ant_extent_mol > 0.0);
    assert!(x.cycles_mol > y.cycles_mol && x.pools.atp > y.pools.atp);
    assert!((x.membrane.voltage_v - y.membrane.voltage_v).abs() > 1e-4);
}
#[test]
fn atp_from_precharged_gradient_is_not_evidence_of_oxygen_driven_mas() {
    let mut tr = MitochondrialTransport::default();
    tr.mitochondria.initial_psi_v = 0.22;
    let mut b = isolated();
    b.initial.oxygen = 0.0;
    let mut c = CoupledNeuron::new_with_enzymes(
        demand(),
        geometry(),
        initial(),
        AdenylateKinase::default(),
        0.0,
        b,
        tr,
        calibrated(),
    )
    .unwrap();
    fine(&mut c, 80000);
    let s = c.snapshot();
    assert_eq!(s.metabolic_extents_mol[2], 0.0);
    assert!(s.mitochondria.unwrap().atp_mol > 0.0 && s.pools.atp < 1e-25);
}
#[test]
fn ant_block_retains_updated_profile_atp_in_matrix() {
    let tr = MitochondrialTransport {
        ant_max_mol_s: 0.0,
        ..Default::default()
    };
    let mut c = CoupledNeuron::new_with_enzymes(
        demand(),
        geometry(),
        initial(),
        AdenylateKinase::default(),
        0.0,
        isolated(),
        tr,
        fast(),
    )
    .unwrap();
    fine(&mut c, 80000);
    let s = c.snapshot();
    assert!(s.transport.unwrap().matrix.atp > 0.0);
    assert_eq!(s.transport.unwrap().ant_extent_mol, 0.0);
    assert!(s.pools.atp < 1e-25);
}
#[test]
fn half_step_converges_through_delayed_atp_onset_with_the_reverse_constraint() {
    let mut a = cell(isolated(), calibrated());
    let mut b = a.clone();
    let mut dv = 0.0_f64;
    for i in 0..200000 {
        let input = if (2000..2400).contains(&i) { 0.2 } else { 0.0 };
        a.step(2.5e-6, input).unwrap();
        b.step(1.25e-6, input).unwrap();
        b.step(1.25e-6, input).unwrap();
        dv = dv.max((a.snapshot().membrane.voltage_v - b.snapshot().membrane.voltage_v).abs());
    }
    assert!(a.snapshot().mitochondria.unwrap().atp_mol > 0.0 && dv < 1e-6);
    near(a.snapshot().pools.atp, b.snapshot().pools.atp, 1e-22);
    near(
        a.snapshot().mitochondria.unwrap().psi_v,
        b.snapshot().mitochondria.unwrap().psi_v,
        1e-7,
    );
}
