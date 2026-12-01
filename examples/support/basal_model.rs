use super::activity_model::{self, Setup};
use neurogenesis_atomic_core::pump_thermodynamics::{calibrate_basal, PumpModel, ReversiblePump};
pub const CONDITIONS: [&str; 5] = [
    "legacy",
    "thermo_low",
    "healthy_unbalanced",
    "basal_healthy",
    "basal_no_oxygen",
];
pub fn setup(condition: &str) -> Result<(Setup, Option<PumpModel>), &'static str> {
    if !CONDITIONS.contains(&condition) {
        return Err("unknown basal condition");
    }
    let mut s = activity_model::setup("reference")?;
    if condition == "legacy" {
        return Ok((s, None));
    }
    let kinetics = ReversiblePump::conditional_reference();
    let mut model = PumpModel {
        kinetics,
        sodium_background_s_m2: 0.0,
        potassium_background_s_m2: 0.0,
    };
    if condition != "thermo_low" {
        // Prescribed higher-energy initial reference, not a hidden reaction/event.
        // Adenylate sum and total P match the old reference; H/O need not match.
        s.initial.pools.atp = 0.8e-15;
        s.initial.pools.adp = 1.22e-15;
        s.initial.pools.phosphate = 4.22e-15;
    }
    if condition.starts_with("basal_") {
        let fit = calibrate_basal(s.parameters, s.geometry, s.initial, kinetics, 0.0)?;
        s.initial = fit.initial;
        model = fit.model;
    }
    if condition == "basal_no_oxygen" {
        s.bio.initial.oxygen = 0.0;
    }
    Ok((s, Some(model)))
}
