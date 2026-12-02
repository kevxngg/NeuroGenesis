use neurogenesis_atomic_core::constants::thermal_voltage_v;
use neurogenesis_atomic_core::{
    bioenergetics::{Bioenergetics, FuelKinetics, FuelPools, ProtonBuffer},
    coupled::{
        CoupledNeuron, CoupledParameters, Geometry, InitialConditions, HH_SQUID_TEMPERATURE_K,
    },
    enzyme_calibration::EnzymeCalibration,
    mdh2::Mdh2,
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
    EnzymeCalibration::human_liver()
        .with_mitochondrial_mdh2()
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
#[test]
fn source_units_and_reference_capacity_are_explicit() {
    let m = Mdh2::default();
    m.validate().unwrap();
    near(m.k1, 1.8e6, 1e-9);
    near(m.km4[1], 1.1, 1e-14);
    near(m.reference_turnover().unwrap(), 27.086953331162796, 1e-10);
    near(Mdh2::species_equilibrium(1e-5).unwrap(), 8.3e-5, 1e-16);
    let k = m.elementary(1e-4).unwrap();
    near(k[1], 2.8e6 / 60.0, 1e-9);
}
#[test]
fn source_equilibrium_respects_ph_and_species_binding_in_both_directions() {
    let m = Mdh2::default();
    for ph in [6.5, 7.0, 7.5, 8.0, 8.5, 9.0] {
        let h = 1000.0 * 10.0_f64.powf(-ph);
        let mal = 1.0;
        let nad = 1.0;
        let nadh = 0.1;
        let oaa = Mdh2::species_equilibrium(h).unwrap() * mal * nad / nadh
            * (1.0 + h / 1000.0 / 10.0_f64.powf(-3.9))
            / (1.0 + h / 1000.0 / 10.0_f64.powf(-4.715));
        near(m.turnover([nad, mal, oaa, nadh], h).unwrap(), 0.0, 1e-10);
        assert!(m.turnover([nad, mal, oaa * 0.5, nadh], h).unwrap() > 0.0);
        assert!(m.turnover([nad, mal, oaa * 2.0, nadh], h).unwrap() < 0.0);
    }
}
#[test]
fn source_bidirectional_assays_handle_zeros_and_product_inhibition() {
    let m = Mdh2::default();
    let h = 1e-4;
    near(m.turnover([0.0; 4], h).unwrap(), 0.0, 1e-15);
    let f = m.turnover([1.0, 5.0, 0.0, 0.0], h).unwrap();
    assert!(f > 0.0);
    assert!(m.turnover([1.0, 5.0, 0.05, 0.3], h).unwrap() < f);
    assert!(m.turnover([0.0, 0.0, 0.05, 0.3], h).unwrap() < 0.0);
}
#[test]
fn invalid_mitochondrial_parameters_or_substrates_are_rejected() {
    let m = Mdh2::default();
    for h in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(m.turnover([1.0; 4], h).is_err());
    }
    assert!(m.turnover([-1.0, 0.0, 0.0, 0.0], 1e-4).is_err());
    for x in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let mut b = m;
        b.k1 = x;
        assert!(b.validate().is_err());
    }
    let mut b = m;
    b.pk0[0] = 1000.0;
    assert!(b.validate().is_err());
}
#[test]
fn applying_mdh2_preserves_site_abundance_and_the_legacy_profile() {
    let old = EnzymeCalibration::human_liver();
    assert!(old.mdh2.is_none());
    let m = old.with_mitochondrial_mdh2().apply(model()).unwrap();
    near(
        m.proteins[2].amount_mol,
        model().proteins[2].amount_mol,
        1e-30,
    );
    near(
        m.proteins[2].turnover_per_s,
        Mdh2::default().reference_turnover().unwrap(),
        1e-12,
    );
}
#[test]
fn calibrated_mdh2_no_longer_borrows_mdh1_affinities() {
    let mut m = model();
    m.initial.matrix[1] = 0.1 * V;
    let p = EnzymeCalibration::human_liver().with_mitochondrial_mdh2();
    let a = cell(isolated(), p.apply(m).unwrap())
        .snapshot()
        .enzymes
        .unwrap()
        .rates_mol_s[2];
    let mut other = p;
    other.mdh1.kb *= 100.0;
    let b = cell(isolated(), other.apply(m).unwrap())
        .snapshot()
        .enzymes
        .unwrap()
        .rates_mol_s[2];
    assert!(a > 0.0);
    assert_eq!(a, b);
}
#[test]
fn reference_and_single_mdh2_capacity_change_do_not_force_atp_production() {
    let mut a = cell(isolated(), calibrated());
    let mut m = calibrated();
    m.proteins[2].amount_mol *= 10.0;
    let mut b = cell(isolated(), m);
    run(&mut a, 20000);
    run(&mut b, 20000);
    assert!(a.snapshot().metabolic_extents_mol[2] > 0.0);
    assert!(b.snapshot().metabolic_extents_mol[2] > a.snapshot().metabolic_extents_mol[2]);
    for c in [a, b] {
        assert_eq!(c.snapshot().mitochondria.unwrap().atp_mol, 0.0);
    }
}
#[test]
fn combined_capacity_sensitivity_connects_respiration_atp_pump_and_membrane() {
    let mut a = cell(isolated(), fast());
    let mut b = cell(isolated(), calibrated());
    run(&mut a, 20000);
    run(&mut b, 20000);
    let x = a.snapshot();
    let y = b.snapshot();
    assert!(x.metabolic_extents_mol[2] > y.metabolic_extents_mol[2]);
    assert!(x.mitochondria.unwrap().atp_mol > 0.0 && x.transport.unwrap().ant_extent_mol > 0.0);
    assert!(x.pools.atp > y.pools.atp && x.cycles_mol > y.cycles_mol);
    assert!((x.membrane.voltage_v - y.membrane.voltage_v).abs() > 1e-4);
    assert!(a.charge_balance_residual_c().abs() < 1e-21);
}
#[test]
fn blocked_mdh2_or_oxygen_cannot_bypass_respiration_in_high_capacity_mas() {
    let mut blocked = fast();
    blocked.proteins[2].amount_mol = 0.0;
    let mut b = isolated();
    b.initial.oxygen = 0.0;
    for mut c in [cell(isolated(), blocked), cell(b, fast())] {
        run(&mut c, 20000);
        let s = c.snapshot();
        assert_eq!(s.metabolic_extents_mol[2], 0.0);
        assert_eq!(s.mitochondria.unwrap().atp_mol, 0.0);
    }
}
#[test]
fn atp_export_remains_required_in_the_mdh2_capacity_control() {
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
    run(&mut c, 20000);
    let s = c.snapshot();
    assert!(s.mitochondria.unwrap().atp_mol > 0.0);
    assert!(s.transport.unwrap().matrix.atp > 0.0);
    assert_eq!(s.transport.unwrap().ant_extent_mol, 0.0);
    assert!(s.pools.atp < 1e-25);
}
#[test]
fn mdh2_coupling_converges_with_half_step_through_spiking_and_atp_supply() {
    let mut a = cell(isolated(), fast());
    let mut b = a.clone();
    let mut dv = 0.0_f64;
    for i in 0..8000 {
        let pulse = if (500..600).contains(&i) { 0.2 } else { 0.0 };
        a.step(1e-5, pulse).unwrap();
        b.step(5e-6, pulse).unwrap();
        b.step(5e-6, pulse).unwrap();
        dv = dv.max((a.snapshot().membrane.voltage_v - b.snapshot().membrane.voltage_v).abs());
    }
    assert!(a.snapshot().mitochondria.unwrap().atp_mol > 0.0);
    assert!(dv < 1e-5);
    near(a.snapshot().pools.atp, b.snapshot().pools.atp, 1e-22);
    near(
        a.snapshot().mitochondria.unwrap().psi_v,
        b.snapshot().mitochondria.unwrap().psi_v,
        1e-6,
    );
}
#[test]
fn unresolvable_mdh2_capacity_rolls_back_compartments_and_voltage() {
    let mut m = calibrated();
    m.initial.matrix[1] = 0.1 * V;
    m.proteins[2].turnover_per_s = 1e100;
    let mut c = cell(isolated(), m);
    let before = c.snapshot();
    assert!(c.step(1e-5, 0.0).is_err());
    let after = c.snapshot();
    assert_eq!(after.pools, before.pools);
    assert_eq!(after.time_s, 0.0);
    assert_eq!(after.enzymes.unwrap().pools, before.enzymes.unwrap().pools);
    assert_eq!(after.membrane, before.membrane);
}
