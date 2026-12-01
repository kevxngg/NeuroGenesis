//! v0.18: lumped Fick exchange of glucose and O2 with a fixed boundary.
use neurogenesis_atomic_core::substrate_supply::{lumped_conductance_m3_s, SubstrateSupply};
#[path = "../examples/support/activity_model.rs"]
mod activity_model;

const V: f64 = 1e-15;

fn supply(g_glc: f64, g_o2: f64) -> SubstrateSupply {
    SubstrateSupply {
        glucose_boundary_mol_m3: 1.0,
        oxygen_boundary_mol_m3: 0.2,
        glucose_conductance_m3_s: g_glc,
        oxygen_conductance_m3_s: g_o2,
    }
}

#[test]
fn fick_rates_vanish_at_the_boundary_and_follow_the_gradient_sign() {
    let s = supply(2e-15, 8e-14);
    let [g0, o0] = s.rates_mol_s(1.0 * V, 0.2 * V, V).unwrap();
    assert!(g0.abs() < 1e-30 && o0.abs() < 1e-30);
    let [g, o] = s.rates_mol_s(0.5 * V, 0.3 * V, V).unwrap();
    assert!((g - 2e-15 * 0.5).abs() < 1e-30);
    assert!((o - 8e-14 * -0.1).abs() < 1e-28);
    assert!(o < 0.0, "O2 above the boundary must leave the cell");
}

#[test]
fn invalid_supply_parameters_and_states_are_rejected() {
    assert!(supply(-1e-15, 0.0).validate().is_err());
    assert!(supply(0.0, f64::NAN).validate().is_err());
    let mut s = supply(0.0, 0.0);
    s.oxygen_boundary_mol_m3 = -0.1;
    assert!(s.validate().is_err());
    assert!(supply(1e-15, 1e-15).rates_mol_s(-1e-18, 0.0, V).is_err());
    assert!(supply(1e-15, 1e-15).rates_mol_s(0.0, 0.0, 0.0).is_err());
    assert!(lumped_conductance_m3_s(1e-9, 1e-9, 0.0).is_err());
    assert!(lumped_conductance_m3_s(-1e-9, 1e-9, 1e-5).is_err());
}

#[test]
fn conditional_reference_matches_documented_derivation() {
    // Stokes-Einstein scaling from 298.15 K to the model temperature 279.45 K,
    // water viscosity 0.8900 -> 1.463 mPa s; L = 15 um (Tsai et al. 2009).
    let scale = (279.45 / 298.15) * (0.8900 / 1.463);
    let area = 1e-9;
    let o2 = 2.10e-9 * scale * area / 15e-6;
    // Glucose stays in the extracellular space: alpha=0.2, lambda=1.6.
    let glc = 0.2 * 6.73e-10 * scale / (1.6 * 1.6) * area / 15e-6;
    let s = SubstrateSupply::conditional_reference(area).unwrap();
    assert!((s.oxygen_conductance_m3_s / o2 - 1.0).abs() < 1e-12);
    assert!((s.glucose_conductance_m3_s / glc - 1.0).abs() < 1e-12);
    assert_eq!(s.glucose_boundary_mol_m3, 1.0);
    assert_eq!(s.oxygen_boundary_mol_m3, 0.2);
}

fn steps(cell: &mut neurogenesis_atomic_core::coupled::CoupledNeuron, n: usize, dt: f64) {
    for _ in 0..n {
        cell.step(dt, 0.0).unwrap();
    }
}

#[test]
fn zero_conductance_supply_reproduces_the_closed_cell_exactly() {
    let s = activity_model::setup("reference").unwrap();
    let mut closed = s.build().unwrap();
    let mut open = s
        .build()
        .unwrap()
        .with_substrate_supply(supply(0.0, 0.0))
        .unwrap();
    steps(&mut closed, 2000, 2.5e-6);
    steps(&mut open, 2000, 2.5e-6);
    let (a, b) = (closed.snapshot(), open.snapshot());
    assert_eq!(a.membrane.voltage_v, b.membrane.voltage_v);
    assert_eq!(a.pools.atp, b.pools.atp);
    assert_eq!(a.fuels.oxygen, b.fuels.oxygen);
    assert_eq!(a.fuels.glucose, b.fuels.glucose);
    assert_eq!(b.oxygen_import_mol, 0.0);
    assert_eq!(b.glucose_import_mol, 0.0);
}

#[test]
fn supplied_cell_imports_what_it_consumes_and_keeps_exact_fuel_ledgers() {
    let s = activity_model::setup("reference").unwrap();
    let reference = SubstrateSupply::conditional_reference(s.geometry.area_m2).unwrap();
    let mut closed = s.build().unwrap();
    let mut open = s.build().unwrap().with_substrate_supply(reference).unwrap();
    steps(&mut closed, 20000, 2.5e-6);
    steps(&mut open, 20000, 2.5e-6);
    let (c, o) = (closed.snapshot(), open.snapshot());
    assert!(o.oxygen_import_mol > 0.0 && o.glucose_import_mol > 0.0);
    assert!(o.fuels.oxygen > c.fuels.oxygen);
    assert!(o.fuels.glucose > c.fuels.glucose);
    // Glucose: initial + import - glycolysis extent.
    let glucose = s.bio.initial.glucose + o.glucose_import_mol - o.metabolic_extents_mol[0];
    assert!((o.fuels.glucose - glucose).abs() < 1e-28);
    // O2: initial + import - pool must equal respiratory use 0.5 (NR + FR + Qox),
    // computed from independently integrated pathway extents.
    let consumed = s.bio.initial.oxygen + o.oxygen_import_mol - o.fuels.oxygen;
    let qox = o.shuttles.unwrap().quinol_oxidation_extent_mol;
    let respiratory = 0.5 * (o.metabolic_extents_mol[2] + o.metabolic_extents_mol[3] + qox);
    assert!(consumed > 0.0);
    assert!((consumed - respiratory).abs() < 1e-27);
    assert!(open.charge_balance_residual_c().abs() < 1e-21);
}

#[test]
fn oxygen_free_boundary_drains_cellular_oxygen_by_efflux() {
    let s = activity_model::setup("reference").unwrap();
    let mut boundary = SubstrateSupply::conditional_reference(s.geometry.area_m2).unwrap();
    boundary.oxygen_boundary_mol_m3 = 0.0;
    let mut cell = s.build().unwrap().with_substrate_supply(boundary).unwrap();
    steps(&mut cell, 4000, 2.5e-6);
    let x = cell.snapshot();
    assert!(x.oxygen_import_mol < 0.0);
    assert!(x.oxygen_import_mol_s <= 0.0);
}

#[test]
fn supply_must_be_selected_before_advancing() {
    let s = activity_model::setup("reference").unwrap();
    let mut cell = s.build().unwrap();
    cell.step(2.5e-6, 0.0).unwrap();
    assert!(cell.with_substrate_supply(supply(0.0, 0.0)).is_err());
    let bad = s.build().unwrap().with_substrate_supply(supply(-1.0, 0.0));
    assert!(bad.is_err());
}

#[test]
fn halving_the_step_converges_with_supply() {
    let s = activity_model::setup("reference").unwrap();
    let reference = SubstrateSupply::conditional_reference(s.geometry.area_m2).unwrap();
    let mut coarse = s.build().unwrap().with_substrate_supply(reference).unwrap();
    let mut fine = s.build().unwrap().with_substrate_supply(reference).unwrap();
    steps(&mut coarse, 4000, 2.5e-6);
    steps(&mut fine, 8000, 1.25e-6);
    let (a, b) = (coarse.snapshot(), fine.snapshot());
    assert!((a.membrane.voltage_v - b.membrane.voltage_v).abs() < 1e-9);
    assert!((a.fuels.oxygen - b.fuels.oxygen).abs() < 1e-6 * s.bio.initial.oxygen);
    assert!((a.oxygen_import_mol - b.oxygen_import_mol).abs() < 1e-6 * s.bio.initial.oxygen);
}
