//! v0.18 audit: the v0.17 basal closure equilibrates chloride by raising
//! extracellular Cl, which leaves far more permeant anions than cations outside.
use neurogenesis_atomic_core::{
    coupled::{CoupledNeuron, FARADAY_C_MOL, HH_SQUID_TEMPERATURE_K},
    pump_thermodynamics::{calibrate_basal, calibrate_basal_with, ChlorideClosure, ReversiblePump},
};
#[path = "../examples/support/activity_model.rs"]
#[allow(dead_code)]
mod activity_model;

const R: f64 = 8.31446261815324;

fn healthy() -> activity_model::Setup {
    let mut s = activity_model::setup("reference").unwrap();
    s.initial.pools.atp = 0.8e-15;
    s.initial.pools.adp = 1.22e-15;
    s.initial.pools.phosphate = 4.22e-15;
    s
}

/// Permeant cations minus permeant anions outside, in mol/m3 (numerically mM).
fn outside_excess_mm(s: &activity_model::Setup, cl_outside_mol: f64) -> f64 {
    (s.initial.pools.sodium_outside + s.initial.pools.potassium_outside - cl_outside_mol)
        / s.geometry.outside_volume_m3
}

fn chloride_reversal_v(cl_inside_mol: f64, cl_outside_mol: f64, s: &activity_model::Setup) -> f64 {
    let ci = cl_inside_mol / s.geometry.inside_volume_m3;
    let co = cl_outside_mol / s.geometry.outside_volume_m3;
    -(R * HH_SQUID_TEMPERATURE_K / FARADAY_C_MOL) * (co / ci).ln()
}

#[test]
fn extracellular_closure_leaves_a_large_permeant_anion_excess_outside() {
    let s = healthy();
    let k = ReversiblePump::conditional_reference();
    let fit = calibrate_basal(s.parameters, s.geometry, s.initial, k, 0.0).unwrap();
    // Fixture: about +33.6 mM of cations, attributable to unmodelled anions.
    assert!(outside_excess_mm(&s, s.initial.chloride_outside_mol) > 0.0);
    // v0.17 closure: about -180 mM, which needs absent extracellular cations.
    assert!(outside_excess_mm(&s, fit.initial.chloride_outside_mol) < -150.0);
}

#[test]
fn intracellular_closure_keeps_outside_composition_and_sets_ecl_to_vm() {
    let s = healthy();
    let k = ReversiblePump::conditional_reference();
    let legacy = calibrate_basal(s.parameters, s.geometry, s.initial, k, 0.0).unwrap();
    let fit = calibrate_basal_with(
        s.parameters,
        s.geometry,
        s.initial,
        k,
        0.0,
        ChlorideClosure::Intracellular,
    )
    .unwrap();
    assert_eq!(
        fit.initial.chloride_outside_mol,
        s.initial.chloride_outside_mol
    );
    assert!(fit.initial.chloride_inside_mol < s.initial.chloride_inside_mol);
    assert!(outside_excess_mm(&s, fit.initial.chloride_outside_mol) > 0.0);
    let ecl = chloride_reversal_v(
        fit.initial.chloride_inside_mol,
        fit.initial.chloride_outside_mol,
        &s,
    );
    assert!((ecl - s.initial.voltage_v).abs() < 1e-12);
    // Chloride does not enter the Na/K closure: same pump capacity and leak.
    assert_eq!(
        fit.model.kinetics.capacity_mol_m2_s,
        legacy.model.kinetics.capacity_mol_m2_s
    );
    assert_eq!(
        fit.model.sodium_background_s_m2,
        legacy.model.sodium_background_s_m2
    );
    let x = CoupledNeuron::new(s.parameters, s.geometry, fit.initial)
        .unwrap()
        .with_pump_model(fit.model)
        .unwrap()
        .snapshot();
    assert!((x.currents.sodium_a_m2 + 3.0 * x.pump_a_m2).abs() < 1e-12);
    assert!((x.currents.potassium_a_m2 - 2.0 * x.pump_a_m2).abs() < 1e-12);
    assert!(x.currents.leak_a_m2.abs() < 1e-12);
}

#[test]
fn explicit_extracellular_closure_reproduces_the_v017_function() {
    let s = healthy();
    let k = ReversiblePump::conditional_reference();
    let legacy = calibrate_basal(s.parameters, s.geometry, s.initial, k, 0.0).unwrap();
    let explicit = calibrate_basal_with(
        s.parameters,
        s.geometry,
        s.initial,
        k,
        0.0,
        ChlorideClosure::Extracellular,
    )
    .unwrap();
    assert_eq!(
        explicit.initial.chloride_outside_mol,
        legacy.initial.chloride_outside_mol
    );
    assert_eq!(
        explicit.initial.chloride_inside_mol,
        legacy.initial.chloride_inside_mol
    );
}
