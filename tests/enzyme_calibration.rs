use neurogenesis_atomic_core::constants::thermal_voltage_v;
use neurogenesis_atomic_core::{
    bioenergetics::{Bioenergetics, FuelKinetics, FuelPools, ProtonBuffer},
    coupled::{
        CoupledNeuron, CoupledParameters, Geometry, InitialConditions, HH_SQUID_TEMPERATURE_K,
    },
    enzyme_calibration::EnzymeCalibration,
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
fn run(c: &mut CoupledNeuron, n: usize) {
    for _ in 0..n {
        c.step(1e-5, 0.0).unwrap();
    }
}
fn near(a: f64, b: f64, t: f64) {
    assert!((a - b).abs() < t, "{a:e} != {b:e}");
}
fn calibrated() -> ShuttleEnzymes {
    EnzymeCalibration::human_liver().apply(model()).unwrap()
}
fn gps() -> ShuttleEnzymes {
    let mut m = calibrated();
    for protein in m.proteins.iter_mut().take(6) {
        protein.amount_mol = 0.0;
    }
    m.proteins[6].amount_mol = 3e-17;
    m.proteins[7].amount_mol = 3e-17;
    m
}
#[test]
fn literature_units_and_reference_conditions_are_explicit() {
    let p = EnzymeCalibration::human_liver();
    p.validate().unwrap();
    near(p.mdh1.kb, 51.0 * 1e-3, 1e-15);
    near(p.mdh1.kip, 10700.0 * 1e-3, 1e-12);
    near(p.mdh1.reverse_forward_capacity_ratio, 11.2 / 102.0, 1e-15);
    near(-((p.mdh1.reference_h_mol_m3 / 1000.0).log10()), 7.4, 1e-12);
    near(-((p.gpd1.reference_h_mol_m3 / 1000.0).log10()), 7.5, 1e-12);
    near(p.dhap_reactive_fraction, 0.55, 1e-15);
}
#[test]
fn crow_published_model_benchmark_reproduces_fifteen_rates_and_reversal() {
    let p = EnzymeCalibration::human_liver().mdh1;
    let expected = [
        [-1.13, -0.40, 0.22, 1.25, 2.39],
        [-0.35, 0.72, 1.65, 3.21, 5.0],
        [0.17, 1.48, 2.63, 4.59, 6.89],
    ];
    for (i, b) in [0.005, 0.010, 0.015].into_iter().enumerate() {
        for (j, a) in [0.001, 0.002, 0.003, 0.005, 0.008].into_iter().enumerate() {
            let rate = 102.0 * p.fraction([a, b, 0.5, 0.5], p.reference_h_mol_m3).unwrap();
            near(rate, expected[i][j], 0.012);
        }
    }
}
#[test]
fn gpd1_forward_and_reverse_half_saturation_match_reported_assays() {
    let p = EnzymeCalibration::human_liver();
    let h = p.gpd1.reference_h_mol_m3;
    near(
        p.gpd1_forward_turnover_per_s * p.gpd1.fraction([0.2, 0.052, 0.0, 0.0], h).unwrap(),
        120.0,
        1e-10,
    );
    near(
        -p.gpd1_forward_turnover_per_s * p.gpd1.fraction([0.0, 0.0, 0.190, 2.0], h).unwrap(),
        16.9 / 2.0,
        1e-10,
    );
    near(0.052 / p.dhap_reactive_fraction, 0.09454545454545455, 1e-12);
}
#[test]
fn gpd1_nad_dose_response_is_consistent_with_second_reference_scan() {
    let p = EnzymeCalibration::human_liver();
    let h = p.gpd1.reference_h_mol_m3;
    let v = -p.gpd1_forward_turnover_per_s * p.gpd1.fraction([0.0, 0.0, 0.8, 0.21], h).unwrap();
    assert!((v / (15.0 / 2.0) - 1.0).abs() < 0.03);
}
#[test]
fn haldane_equilibrium_and_proton_extension_preserve_reaction_direction() {
    let p = EnzymeCalibration::human_liver().mdh1;
    let eq = p.equilibrium_ratio().unwrap();
    let values = [0.001, 0.01, 0.1, eq * 0.001 * 0.01 / 0.1];
    near(
        p.fraction(values, p.reference_h_mol_m3).unwrap(),
        0.0,
        1e-12,
    );
    assert!(p.fraction(values, 2.0 * p.reference_h_mol_m3).unwrap() > 0.0);
    assert!(p.fraction(values, 0.5 * p.reference_h_mol_m3).unwrap() < 0.0);
}
#[test]
fn ordered_rates_handle_zeros_extremes_and_invalid_parameters() {
    let mut p = EnzymeCalibration::human_liver().mdh1;
    assert_eq!(p.fraction([0.0; 4], 0.0).unwrap(), 0.0);
    let r = p.fraction([f64::MAX; 4], f64::MAX).unwrap();
    assert!(r.is_finite() && r <= 1.0 && r >= -p.reverse_forward_capacity_ratio);
    assert!(p.fraction([f64::NAN, 0.0, 0.0, 0.0], 1.0).is_err());
    p.kb = 0.0;
    assert!(p.validate().is_err());
    let mut c = EnzymeCalibration::human_liver();
    c.dhap_reactive_fraction = 1.1;
    assert!(c.validate().is_err());
}
#[test]
fn applying_partial_profile_preserves_unmeasured_capacities_and_other_proteins() {
    let old = model();
    let p = calibrated();
    near(
        p.proteins[0].turnover_per_s,
        old.proteins[0].turnover_per_s,
        1e-15,
    );
    near(
        p.proteins[2].turnover_per_s,
        old.proteins[2].turnover_per_s,
        1e-15,
    );
    near(p.proteins[6].turnover_per_s, 248.04, 1e-12);
    for i in [1, 3, 4, 5, 7] {
        assert_eq!(p.proteins[i].amount_mol, old.proteins[i].amount_mol);
        assert_eq!(p.proteins[i].turnover_per_s, old.proteins[i].turnover_per_s);
    }
}
#[test]
fn mdh_abundance_and_turnover_cannot_be_identified_separately_from_capacity() {
    let a = calibrated();
    let mut b = a;
    b.proteins[0].amount_mol *= 0.5;
    b.proteins[0].turnover_per_s *= 2.0;
    let s = cell(isolated(), a).snapshot();
    let r = s.shuttles.unwrap();
    let mp = s.transport.unwrap().matrix.as_molar();
    let ra = a
        .rates(a.initial, r, s.pools, mp, [V, 2e-16], 1e-4, 0.0)
        .unwrap();
    let rb = b
        .rates(b.initial, r, s.pools, mp, [V, 2e-16], 1e-4, 0.0)
        .unwrap();
    near(ra[0], rb[0], 1e-28);
}
#[test]
fn reported_gpd_turnover_variation_propagates_to_assay_predictions() {
    let p = EnzymeCalibration::human_liver();
    let rate = p.gpd1_forward_turnover_per_s
        * p.gpd1
            .fraction([0.2, 0.052, 0.0, 0.0], p.gpd1.reference_h_mol_m3)
            .unwrap();
    near(rate * 230.0 / 240.0, 115.0, 1e-10);
    near(rate * 250.0 / 240.0, 125.0, 1e-10);
}
#[test]
fn gpd_reference_profile_supplies_q_respiration_atp_pump_and_membrane() {
    let m = gps();
    let mut blocked = m;
    blocked.proteins[6].amount_mol = 0.0;
    let mut a = cell(isolated(), m);
    let mut b = cell(isolated(), blocked);
    let mut dv = 0.0_f64;
    for _ in 0..20000 {
        a.step(1e-5, 0.0).unwrap();
        b.step(1e-5, 0.0).unwrap();
        dv = dv.max((a.snapshot().membrane.voltage_v - b.snapshot().membrane.voltage_v).abs());
    }
    let s = a.snapshot();
    assert!(
        s.shuttles.unwrap().quinol_oxidation_extent_mol > 0.0
            && s.mitochondria.unwrap().atp_mol > 0.0
    );
    assert!(s.cycles_mol > b.snapshot().cycles_mol && dv > 1e-4);
    assert!(a.charge_balance_residual_c().abs() < 1e-21);
}
#[test]
fn reference_mas_can_fail_cellular_supply_without_forcing_a_successful_neuron() {
    let mut a = cell(isolated(), calibrated());
    let mut b = cell(isolated(), model());
    run(&mut a, 20000);
    run(&mut b, 20000);
    let s = a.snapshot();
    let baseline = b.snapshot();
    assert!(s.metabolic_extents_mol[2] > 0.0);
    assert_eq!(s.mitochondria.unwrap().atp_mol, 0.0);
    assert!(baseline.mitochondria.unwrap().atp_mol > 0.0 && baseline.pools.atp > s.pools.atp);
    assert!((baseline.membrane.voltage_v - s.membrane.voltage_v).abs() > 1e-4);
}
#[test]
fn half_step_converges_for_partial_calibration_atp_redox_psi_and_spiking_voltage() {
    let mut a = cell(isolated(), gps());
    let mut b = a.clone();
    let mut dv = 0.0_f64;
    for i in 0..4000 {
        let input = if (500..600).contains(&i) { 0.2 } else { 0.0 };
        a.step(1e-5, input).unwrap();
        b.step(5e-6, input).unwrap();
        b.step(5e-6, input).unwrap();
        dv = dv.max((a.snapshot().membrane.voltage_v - b.snapshot().membrane.voltage_v).abs());
    }
    assert!(dv < 1e-5);
    near(a.snapshot().pools.atp, b.snapshot().pools.atp, 1e-22);
    near(
        a.snapshot().mitochondria.unwrap().psi_v,
        b.snapshot().mitochondria.unwrap().psi_v,
        1e-6,
    );
}
#[test]
fn unresolvable_calibrated_capacity_rolls_back_every_compartment() {
    let mut m = calibrated();
    m.proteins[0].turnover_per_s = 1e100;
    let mut c = cell(isolated(), m);
    let before = c.snapshot();
    assert!(c.step(1e-5, 0.0).is_err());
    let s = c.snapshot();
    assert_eq!(s.time_s, 0.0);
    assert_eq!(s.pools, before.pools);
    assert_eq!(s.enzymes.unwrap().pools, before.enzymes.unwrap().pools);
    assert_eq!(s.membrane, before.membrane);
}
