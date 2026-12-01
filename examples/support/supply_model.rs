//! v0.18 substrate-supply study conditions, built on the v0.17 basal fixture.
use super::activity_model::Setup;
use super::basal_model;
use neurogenesis_atomic_core::{
    pump_thermodynamics::{calibrate_basal_with, ChlorideClosure, PumpModel, ReversiblePump},
    substrate_supply::SubstrateSupply,
};
pub const CONDITIONS: [&str; 5] = [
    "closed",
    "supplied",
    "supplied_icl",
    "supplied_no_o2",
    "supplied_low_o2",
];
pub fn setup(condition: &str) -> Result<(Setup, PumpModel, Option<SubstrateSupply>), &'static str> {
    if !CONDITIONS.contains(&condition) {
        return Err("unknown supply condition");
    }
    let (mut s, pump) = basal_model::setup("basal_healthy")?;
    let mut pump = pump.ok_or("basal fixture must use the reversible pump")?;
    if condition == "supplied_icl" {
        // Re-solve the same closure from the unbalanced high-energy state with
        // the intracellular chloride choice; Na/K parameters are unchanged.
        let (base, _) = basal_model::setup("healthy_unbalanced")?;
        let fit = calibrate_basal_with(
            base.parameters,
            base.geometry,
            base.initial,
            ReversiblePump::conditional_reference(),
            0.0,
            ChlorideClosure::Intracellular,
        )?;
        s.initial = fit.initial;
        pump = fit.model;
    }
    if condition == "closed" {
        return Ok((s, pump, None));
    }
    let mut supply = SubstrateSupply::conditional_reference(s.geometry.area_m2)?;
    if condition == "supplied_no_o2" {
        supply.oxygen_boundary_mol_m3 = 0.0;
    }
    if condition == "supplied_low_o2" {
        supply.oxygen_conductance_m3_s *= 0.01;
    }
    Ok((s, pump, Some(supply)))
}
