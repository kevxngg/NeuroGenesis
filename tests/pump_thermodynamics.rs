use neurogenesis_atomic_core::{
    coupled::{FARADAY_C_MOL, HH_SQUID_TEMPERATURE_K},
    pump_thermodynamics::{calibrate_basal, PumpModel, ReversiblePump},
};
#[path = "../examples/support/activity_model.rs"]
mod activity_model;

#[test]
fn log_domain_retains_representable_flux_with_extreme_finite_capacity() {
    let mut s = activity_model::setup("reference").unwrap();
    s.initial.pools.sodium_inside = 1e-125; // 1e-110 mol/m3
    s.initial.pools.adp = 0.0;
    let mut k = ReversiblePump::conditional_reference();
    k.capacity_mol_m2_s = 1e100;
    let x = k
        .measure(s.initial.pools, s.geometry, -0.065, HH_SQUID_TEMPERATURE_K)
        .unwrap();
    assert!(x.forward_mol_m2_s > 1e-234 && x.forward_mol_m2_s < 1e-231);
    assert_eq!(x.reverse_mol_m2_s, 0.0);
    assert_eq!(x.net_mol_m2_s, x.forward_mol_m2_s);
}

#[test]
fn invalid_energy_domains_and_underflowing_fitted_capacity_are_rejected() {
    let mut s = activity_model::setup("reference").unwrap();
    let k = ReversiblePump::conditional_reference();
    assert!(k
        .measure(s.initial.pools, s.geometry, -0.065, 1e308)
        .is_err());
    assert!(k
        .measure(
            s.initial.pools,
            s.geometry,
            f64::NAN,
            HH_SQUID_TEMPERATURE_K
        )
        .is_err());
    assert!(ReversiblePump {
        reference_h_mol_m3: 0.0,
        ..k
    }
    .validate()
    .is_err());
    s.initial.pools.atp = 0.8e-15;
    s.initial.pools.adp = 1.22e-15;
    s.initial.pools.phosphate = 4.22e-15;
    s.parameters.sodium_s_m2 = 0.0;
    s.parameters.potassium_s_m2 = 1e-315;
    assert!(calibrate_basal(s.parameters, s.geometry, s.initial, k, 0.0).is_err());
}

#[test]
fn isolated_reverse_cycle_preserves_all_stoichiometry_and_rolls_back_bad_stages() {
    use neurogenesis_atomic_core::{
        bioenergetics::{Bioenergetics, ProtonBuffer},
        coupled::CoupledNeuron,
        regeneration::AdenylateKinase,
    };
    let mut s = activity_model::setup("reference").unwrap();
    s.parameters.sodium_s_m2 = 0.0;
    s.parameters.potassium_s_m2 = 0.0;
    s.parameters.chloride_s_m2 = 0.0;
    let bio = Bioenergetics {
        buffer: ProtonBuffer {
            total_mol: 2e-14,
            ..ProtonBuffer::default()
        },
        ..Bioenergetics::default()
    };
    let model = PumpModel {
        kinetics: ReversiblePump::conditional_reference(),
        sodium_background_s_m2: 0.0,
        potassium_background_s_m2: 0.0,
    };
    let mut c = CoupledNeuron::new_with_bioenergetics(
        s.parameters,
        s.geometry,
        s.initial,
        AdenylateKinase::default(),
        0.0,
        bio,
    )
    .unwrap()
    .with_pump_model(model)
    .unwrap();
    let first = c.snapshot();
    for _ in 0..400 {
        c.step(2.5e-6, 0.0).unwrap();
    }
    let end = c.snapshot();
    let e = end.cycles_mol;
    assert!(e < 0.0);
    let residuals = [
        end.pools.atp - first.pools.atp + e,
        end.pools.adp - first.pools.adp - e,
        end.pools.phosphate - first.pools.phosphate - e,
        end.pools.water - first.pools.water + e,
        end.pools.protons + end.buffer_bound_protons_mol
            - first.pools.protons
            - first.buffer_bound_protons_mol
            - e,
        end.pools.sodium_inside - first.pools.sodium_inside + 3.0 * e,
        end.pools.potassium_outside - first.pools.potassium_outside + 2.0 * e,
    ];
    assert!(residuals.iter().all(|x| x.abs() < 1e-26));
    let before = format!("{:?}", c.snapshot());
    assert!(c.step(2.5e-6, 1e300).is_err());
    assert_eq!(format!("{:?}", c.snapshot()), before);
    assert!(c.charge_balance_residual_c().abs() < 1e-21);
}

#[test]
fn conditional_standard_energy_sensitivity_preserves_dissipation_sign() {
    let mut s = activity_model::setup("reference").unwrap();
    for standard in [-27900.0, -30500.0, -33500.0] {
        let k = ReversiblePump {
            standard_hydrolysis_j_mol: standard,
            ..ReversiblePump::conditional_reference()
        };
        let x = k
            .measure(s.initial.pools, s.geometry, -0.065, HH_SQUID_TEMPERATURE_K)
            .unwrap();
        assert!(x.net_mol_m2_s * x.affinity_j_mol.unwrap() >= 0.0);
        assert!(x.net_mol_m2_s.abs() <= k.capacity_mol_m2_s);
    }
    s.initial.pools.atp = 0.8e-15;
    s.initial.pools.adp = 1.22e-15;
    s.initial.pools.phosphate = 4.22e-15;
    let a = calibrate_basal(
        s.parameters,
        s.geometry,
        s.initial,
        ReversiblePump::conditional_reference(),
        0.0,
    )
    .unwrap();
    let b = calibrate_basal(
        s.parameters,
        s.geometry,
        s.initial,
        ReversiblePump::conditional_reference(),
        1.0,
    )
    .unwrap();
    assert!(b.model.kinetics.capacity_mol_m2_s > a.model.kinetics.capacity_mol_m2_s);
    assert!(b.model.sodium_background_s_m2 > a.model.sodium_background_s_m2);
}

#[test]
fn near_stall_calibration_does_not_subtract_capacity_scaled_large_rates() {
    let mut s = activity_model::setup("reference").unwrap();
    s.initial.pools.atp = 0.8e-15;
    s.initial.pools.adp = 1.22e-15;
    s.initial.pools.phosphate = 4.22e-15;
    let mut k = ReversiblePump::conditional_reference();
    k.standard_hydrolysis_j_mol = -23878.99727700726;
    let fit = calibrate_basal(s.parameters, s.geometry, s.initial, k, 0.0).unwrap();
    let x = fit
        .model
        .kinetics
        .measure(
            fit.initial.pools,
            s.geometry,
            -0.065,
            HH_SQUID_TEMPERATURE_K,
        )
        .unwrap();
    assert!((FARADAY_C_MOL * x.net_mol_m2_s - fit.pump_current_a_m2).abs() < 1e-11);
}

#[test]
fn strongly_favorable_affinity_preserves_legacy_substrate_saturation() {
    let s = activity_model::setup("reference").unwrap();
    let mut k = ReversiblePump::conditional_reference();
    k.standard_hydrolysis_j_mol = -1e6;
    let x = k
        .measure(s.initial.pools, s.geometry, -0.065, HH_SQUID_TEMPERATURE_K)
        .unwrap();
    // Independently specified old forward saturation, before thermodynamic backflow.
    let expected = 1e-6
        * (50.0_f64 / 60.0).powi(3)
        * (16.345313403697915_f64 / 18.345313403697915).powi(2)
        * (0.02 / 0.021)
        * (55000.0 / 55001.0);
    assert!((x.net_mol_m2_s - expected).abs() < 1e-20);
}

#[test]
fn energy_depends_on_adp_phosphate_protons_and_one_molar_standard() {
    let s = activity_model::setup("reference").unwrap();
    let k = ReversiblePump::conditional_reference();
    let x = k
        .measure(s.initial.pools, s.geometry, -0.065, HH_SQUID_TEMPERATURE_K)
        .unwrap();
    assert!(x.net_mol_m2_s < 0.0); // 0.02 mM ATP cannot pay for these gradients.
    let mut p = s.initial.pools;
    p.atp = 0.8 * 1e-15;
    p.adp = 1.22 * 1e-15;
    p.phosphate = 4.22 * 1e-15;
    let a = k
        .measure(p, s.geometry, -0.065, HH_SQUID_TEMPERATURE_K)
        .unwrap();
    assert!(a.net_mol_m2_s > 0.0);
    let expected = -30500.0
        + 8.31446261815324 * HH_SQUID_TEMPERATURE_K * (1.22 * 4.22 / (0.8 * 1000.0_f64)).ln()
        + FARADAY_C_MOL * 0.369;
    assert!((a.affinity_j_mol.unwrap() + expected).abs() < 1e-8);
    p.adp *= 2.0;
    let b = k
        .measure(p, s.geometry, -0.065, HH_SQUID_TEMPERATURE_K)
        .unwrap();
    assert!(
        (a.affinity_j_mol.unwrap()
            - b.affinity_j_mol.unwrap()
            - 8.31446261815324 * HH_SQUID_TEMPERATURE_K * 2.0_f64.ln())
        .abs()
            < 1e-8
    );
    p.protons *= 10.0;
    let c = k
        .measure(p, s.geometry, -0.065, HH_SQUID_TEMPERATURE_K)
        .unwrap();
    assert!(
        (b.affinity_j_mol.unwrap()
            - c.affinity_j_mol.unwrap()
            - 8.31446261815324 * HH_SQUID_TEMPERATURE_K * 10.0_f64.ln())
        .abs()
            < 1e-8
    );
}

#[test]
fn detailed_balance_stall_and_zero_substrate_limits() {
    let s = activity_model::setup("reference").unwrap();
    let mut p = s.initial.pools;
    let k = ReversiblePump::conditional_reference();
    let a = k
        .measure(p, s.geometry, -0.065, HH_SQUID_TEMPERATURE_K)
        .unwrap();
    assert!(
        ((a.forward_mol_m2_s / a.reverse_mol_m2_s).ln()
            - a.affinity_j_mol.unwrap() / (8.31446261815324 * HH_SQUID_TEMPERATURE_K))
            .abs()
            < 1e-10
    );
    let stall_v = -0.065 - a.affinity_j_mol.unwrap() / FARADAY_C_MOL;
    let stall = k
        .measure(p, s.geometry, stall_v, HH_SQUID_TEMPERATURE_K)
        .unwrap();
    assert!(stall.net_mol_m2_s.abs() < 1e-19);
    p.atp = 0.0;
    let reverse = k
        .measure(p, s.geometry, -0.065, HH_SQUID_TEMPERATURE_K)
        .unwrap();
    assert_eq!(reverse.forward_mol_m2_s, 0.0);
    assert!(reverse.net_mol_m2_s < 0.0 && reverse.affinity_j_mol.is_none());
    p.adp = 0.0;
    assert_eq!(
        k.measure(p, s.geometry, -0.065, HH_SQUID_TEMPERATURE_K)
            .unwrap()
            .net_mol_m2_s,
        0.0
    );
}

#[test]
fn conditional_basal_closure_has_zero_species_residuals_and_rejects_low_energy() {
    let mut s = activity_model::setup("reference").unwrap();
    let k = ReversiblePump::conditional_reference();
    assert!(calibrate_basal(s.parameters, s.geometry, s.initial, k, 0.0).is_err());
    s.initial.pools.atp = 0.8e-15;
    s.initial.pools.adp = 1.22e-15;
    s.initial.pools.phosphate = 4.22e-15;
    let fit = calibrate_basal(s.parameters, s.geometry, s.initial, k, 0.0).unwrap();
    assert!(fit.model.sodium_background_s_m2 > 0.0);
    let mut cell = neurogenesis_atomic_core::coupled::CoupledNeuron::new(
        s.parameters,
        s.geometry,
        fit.initial,
    )
    .unwrap()
    .with_pump_model(fit.model)
    .unwrap();
    let x = cell.snapshot();
    assert!((x.currents.sodium_a_m2 + 3.0 * x.pump_a_m2).abs() < 1e-12);
    assert!((x.currents.potassium_a_m2 - 2.0 * x.pump_a_m2).abs() < 1e-12);
    assert!(x.currents.leak_a_m2.abs() < 1e-12);
    cell.step(2.5e-6, 0.0).unwrap();
    assert!(cell.with_pump_model(fit.model).is_err());
    let invalid = PumpModel {
        sodium_background_s_m2: -1.0,
        ..fit.model
    };
    assert!(invalid.validate().is_err());
}

#[test]
fn reverse_pump_generates_atp_only_by_spending_ions_and_buffered_protons() {
    let s = activity_model::setup("reference").unwrap();
    let model = PumpModel {
        kinetics: ReversiblePump::conditional_reference(),
        sodium_background_s_m2: 0.0,
        potassium_background_s_m2: 0.0,
    };
    let mut cell = s.build().unwrap().with_pump_model(model).unwrap();
    for _ in 0..400 {
        cell.step(2.5e-6, 0.0).unwrap();
    }
    let x = cell.snapshot();
    assert!(x.cycles_mol < 0.0);
    assert!(
        (x.pools.atp
            - s.initial.pools.atp
            - 2.0 * x.metabolic_extents_mol[0]
            - x.transport.unwrap().ant_extent_mol
            + x.cycles_mol)
            .abs()
            < 1e-28
    );
    assert!(
        (x.pools.sodium_inside - s.initial.pools.sodium_inside
            + x.sodium_channel_outward_mol
            + 3.0 * x.cycles_mol)
            .abs()
            < 1e-27
    );
    assert!(cell.charge_balance_residual_c().abs() < 1e-21);
}
