//! v0.18: repeated activity in a closed versus a glucose/O2-supplied basal cell.
//! No pool is reset; a failing trajectory is recorded as a result, not hidden.
#[path = "support/activity_model.rs"]
mod activity_model;
#[path = "support/basal_model.rs"]
#[allow(dead_code)]
mod basal_model;
#[path = "support/shuttle_csv.rs"]
mod shuttle_csv;
#[path = "support/supply_model.rs"]
mod supply_model;

use neurogenesis_atomic_core::activity::PulseTrain;
use neurogenesis_atomic_core::outer_membrane::OuterMembrane;
use neurogenesis_atomic_core::respiration_thermodynamics::RespiratoryPotentials;
use neurogenesis_atomic_core::synthase_kinetics::SynthaseKinetics;
use neurogenesis_atomic_core::synthase_thermodynamics::ReversibleSynthase;
use std::{
    error::Error,
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};

/// 10 s at 2.5 us; samples every 1 ms; same five-pulse protocol as v0.16/v0.17.
const STEPS: usize = 4_000_000;
const SAMPLE_EVERY: usize = 400;

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let folder = args
        .next()
        .unwrap_or_else(|| "output/substrate_supply".into());
    // Optional duration divisor for local smoke runs only; CI uses the full study.
    let mut divisor = 1usize;
    let mut divisor_seen = false;
    let mut outer_mode = false;
    let mut synthase_mode = false;
    let mut factorization = false;
    let mut redox = false;
    let mut respiration = false;
    for arg in args {
        let free = !outer_mode && !synthase_mode && !factorization && !redox && !respiration;
        if arg == "--respiration" && free {
            // v0.22 study B: R synthase; fixed versus real-potential respiration gates.
            respiration = true;
        } else if arg == "--redox" && free {
            // v0.22 study: reversible synthase R; only nad_redox_j_mol varies.
            redox = true;
        } else if arg == "--factorization" && !outer_mode && !synthase_mode && !factorization {
            factorization = true;
        } else if arg == "--outer" && !outer_mode && !synthase_mode && !factorization {
            outer_mode = true;
        } else if arg == "--synthase" && !outer_mode && !synthase_mode && !factorization {
            // v0.20 study: nominal v0.19 outer membrane, synthase mode varies.
            synthase_mode = true;
        } else if !divisor_seen {
            divisor = arg.parse()?;
            divisor_seen = true;
        } else {
            return Err(
                "usage: substrate_supply <folder> [duration-divisor] [--outer|--synthase|--factorization|--redox|--respiration]"
                    .into(),
            );
        }
    }
    if divisor == 0 {
        return Err("duration divisor must be positive".into());
    }
    let root = Path::new(&folder);
    fs::create_dir_all(root)?;
    let mut metadata = BufWriter::new(File::create(root.join("experiments.csv"))?);
    let mut summary = BufWriter::new(File::create(root.join("activity.csv"))?);
    writeln!(summary, "scenario,dt_s,steps,pulse_start_s,pulse_width_s,pulse_period_s,pulse_count,amplitude_a_m2,spikes,train_spikes,recovery_spikes,min_atp_mol,completed_steps,failure")?;
    let mut pumps = BufWriter::new(File::create(root.join("pump.csv"))?);
    writeln!(
        pumps,
        "scenario,capacity,g0,h_ref,na_scale,k_scale,atp_scale,gNa_background,gK_background"
    )?;
    let mut supplies = BufWriter::new(File::create(root.join("supply.csv"))?);
    writeln!(
        supplies,
        "scenario,enabled,glc_boundary,o2_boundary,glc_conductance,o2_conductance"
    )?;
    let mut index = 0;
    let mut controls = if factorization {
        let mut w = BufWriter::new(File::create(root.join("factorization.csv"))?);
        writeln!(
            w,
            "scenario,kinetics,switch_s,proton_half,gate_resolution_limit"
        )?;
        Some(w)
    } else {
        None
    };
    let mut synthase_csv = if synthase_mode || factorization || redox || respiration {
        let mut w = BufWriter::new(File::create(root.join("synthase.csv"))?);
        writeln!(
            w,
            "scenario,reversible,g0,h_ref,adp_scale,pi_scale,atp_scale,h_scale,h_per_atp,capacity"
        )?;
        Some(w)
    } else {
        None
    };
    let outer_mode_any = outer_mode || synthase_mode || factorization || redox || respiration;
    let mut outer_csv = if outer_mode_any {
        let mut w = BufWriter::new(File::create(root.join("outer.csv"))?);
        writeln!(w, "scenario,gH,gK,initial_K")?;
        Some(w)
    } else {
        None
    };
    let conditions: &[&str] = if respiration {
        &["gate220", "real_nadh", "real_nadh_q", "real_nadh_no_o2"]
    } else if redox {
        &["redox_210", "redox_220", "redox_230"]
    } else if factorization {
        &[
            "fixed_after_warmup",
            "mass_action",
            "proton_saturated",
            "real_gate",
        ]
    } else if synthase_mode {
        &[
            "fixed",
            "reversible",
            "rev_g0_weak",
            "rev_g0_strong",
            "rev_no_o2",
        ]
    } else if outer_mode {
        &["blocked", "open", "low", "high", "no_o2"]
    } else {
        &supply_model::CONDITIONS
    };
    for &condition in conditions {
        let refined = if respiration {
            "real_nadh"
        } else if redox {
            "redox_220"
        } else if synthase_mode {
            "reversible"
        } else if outer_mode {
            "open"
        } else {
            "supplied"
        };
        let refinements = if condition == refined || factorization {
            2
        } else {
            1
        };
        for refinement in 0..refinements {
            let scale = 1usize << refinement;
            let dt_s = 2.5e-6 / scale as f64;
            let steps = STEPS * scale / divisor;
            let sample_every = SAMPLE_EVERY * scale;
            for stimulate in [false, true] {
                let suffix = if refinement == 0 { "" } else { "_half" };
                let mode = if stimulate { "train" } else { "rest" };
                let name = format!("{condition}_{mode}{suffix}");
                let (mut setup, pump, mut supply) = supply_model::setup(if outer_mode_any {
                    "supplied_icl"
                } else {
                    condition
                })?;
                if (outer_mode && condition == "no_o2")
                    || (synthase_mode && condition == "rev_no_o2")
                {
                    supply.as_mut().unwrap().oxygen_boundary_mol_m3 = 0.0;
                }
                if synthase_mode && condition != "fixed" {
                    let mut model = ReversibleSynthase::conditional_reference();
                    model.standard_hydrolysis_j_mol = match condition {
                        "rev_g0_weak" => -27900.0,
                        "rev_g0_strong" => -33500.0,
                        _ => -30500.0,
                    };
                    setup.carrier.mitochondria.reversible_synthase = Some(model);
                }
                if respiration {
                    setup.carrier.mitochondria.reversible_synthase =
                        Some(ReversibleSynthase::conditional_reference());
                    if condition != "gate220" {
                        let mut potentials = RespiratoryPotentials::thauer_reference();
                        potentials.real_quinol_gate = condition == "real_nadh_q";
                        setup.carrier.mitochondria.respiratory_potentials = Some(potentials);
                    }
                    if condition == "real_nadh_no_o2" {
                        supply.as_mut().unwrap().oxygen_boundary_mol_m3 = 0.0;
                    }
                }
                if redox {
                    // Same R law as the v0.20 `reversible` arm; the fixed redox gate
                    // energy of NADH respiration is the only change between arms.
                    setup.carrier.mitochondria.reversible_synthase =
                        Some(ReversibleSynthase::conditional_reference());
                    setup.carrier.mitochondria.nad_redox_j_mol = match condition {
                        "redox_210" => 210000.0,
                        "redox_230" => 230000.0,
                        _ => 220000.0,
                    };
                }
                let selected = match condition {
                    "fixed_after_warmup" => SynthaseKinetics::LegacyFixedDiagnostic,
                    "proton_saturated" => SynthaseKinetics::ProtonSaturatedBalance,
                    "real_gate" => SynthaseKinetics::LegacyPrefactorAffinityGate,
                    _ => SynthaseKinetics::MassAction,
                };
                if factorization {
                    setup.carrier.mitochondria.reversible_synthase =
                        Some(ReversibleSynthase::conditional_reference());
                    writeln!(
                        controls.as_mut().unwrap(),
                        "{name},{},0.05,{:.17e},{:.17e}",
                        selected as u8,
                        neurogenesis_atomic_core::synthase_kinetics::LEGACY_PROTON_HALF_MOL_M3,
                        neurogenesis_atomic_core::coupled::DIRECT_GATE_RESOLUTION_LIMIT
                    )?;
                }
                if let Some(w) = synthase_csv.as_mut() {
                    let m = setup.carrier.mitochondria;
                    let r = m
                        .reversible_synthase
                        .unwrap_or(ReversibleSynthase::conditional_reference());
                    writeln!(
                        w,
                        "{name},{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
                        u8::from(m.reversible_synthase.is_some()),
                        r.standard_hydrolysis_j_mol,
                        r.reference_h_mol_m3,
                        r.adp_scale_mol_m3,
                        r.phosphate_scale_mol_m3,
                        r.atp_scale_mol_m3,
                        r.proton_scale_mol_m3,
                        m.protons_per_atp,
                        m.synthase_max_mol_s
                    )?;
                }
                let mut cell = setup.build()?.with_pump_model(pump)?;
                if let Some(s) = supply {
                    cell = cell.with_substrate_supply(s)?;
                }
                if let Some(w) = outer_csv.as_mut() {
                    let volume = setup.carrier.matrix_volume_m3
                        + setup.carrier.mitochondria.intermembrane_volume_m3;
                    let area = 4.0
                        * std::f64::consts::PI
                        * (3.0 * volume / (4.0 * std::f64::consts::PI)).powf(2.0 / 3.0);
                    let pores = area * 5000e12;
                    let geometry = pores * std::f64::consts::PI * 1e-18 / 5e-9;
                    let scale = 0.6
                        * (neurogenesis_atomic_core::coupled::HH_SQUID_TEMPERATURE_K / 298.15)
                        * (0.8900 / 1.463);
                    let factor = match condition {
                        "blocked" => 0.0,
                        "low" => 0.1,
                        "high" => 10.0,
                        _ => 1.0,
                    };
                    let outer = OuterMembrane {
                        proton_conductance_m3_s: 9.3e-9 * scale * geometry * factor,
                        potassium_conductance_m3_s: 1.95e-9 * scale * geometry * factor,
                        initial_potassium_mol: setup.initial.pools.potassium_inside
                            / setup.geometry.inside_volume_m3
                            * setup.carrier.mitochondria.intermembrane_volume_m3,
                    };
                    cell = cell.with_outer_membrane(outer)?;
                    writeln!(
                        w,
                        "{name},{:.17e},{:.17e},{:.17e}",
                        outer.proton_conductance_m3_s,
                        outer.potassium_conductance_m3_s,
                        outer.initial_potassium_mol
                    )?;
                }
                let k = pump.kinetics;
                writeln!(
                    pumps,
                    "{name},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
                    k.capacity_mol_m2_s,
                    k.standard_hydrolysis_j_mol,
                    k.reference_h_mol_m3,
                    k.sodium_scale_mol_m3,
                    k.potassium_scale_mol_m3,
                    k.atp_scale_mol_m3,
                    pump.sodium_background_s_m2,
                    pump.potassium_background_s_m2
                )?;
                let s = supply.unwrap_or(
                    neurogenesis_atomic_core::substrate_supply::SubstrateSupply {
                        glucose_boundary_mol_m3: 0.0,
                        oxygen_boundary_mol_m3: 0.0,
                        glucose_conductance_m3_s: 0.0,
                        oxygen_conductance_m3_s: 0.0,
                    },
                );
                writeln!(
                    supplies,
                    "{name},{},{:.17e},{:.17e},{:.17e},{:.17e}",
                    u8::from(supply.is_some()),
                    s.glucose_boundary_mol_m3,
                    s.oxygen_boundary_mol_m3,
                    s.glucose_conductance_m3_s,
                    s.oxygen_conductance_m3_s
                )?;
                let mut exported_carrier = setup.carrier;
                if factorization {
                    exported_carrier.mitochondria.synthase_kinetics = selected;
                }
                shuttle_csv::write_metadata(
                    &mut metadata,
                    index,
                    &name,
                    setup.geometry,
                    setup.parameters,
                    setup.enzymes,
                    setup.bio,
                    exported_carrier,
                    steps,
                    sample_every,
                    dt_s,
                )?;
                index += 1;
                let train = PulseTrain::new(
                    40000 * scale,
                    400 * scale,
                    20000 * scale,
                    5,
                    if stimulate { 0.2 } else { 0.0 },
                )?;
                let mut csv = BufWriter::new(File::create(root.join(format!("{name}.csv")))?);
                shuttle_csv::write_header(&mut csv)?;
                let (mut spikes, mut train_spikes, mut recovery_spikes) = (0, 0, 0);
                let mut min_atp = f64::INFINITY;
                let mut previous_v = cell.snapshot().membrane.voltage_v;
                let mut completed = 0usize;
                let mut failure = String::from("none");
                for i in 0..=steps {
                    if i > 0 {
                        if let Err(e) = cell.step(dt_s, train.current_at(i - 1)) {
                            failure = e.replace(',', ";");
                            break;
                        }
                        completed = i;
                    }
                    if factorization && i == 20000 * scale {
                        cell = cell.with_synthase_kinetics(selected)?;
                    }
                    let snap = cell.snapshot();
                    if previous_v < 0.0 && snap.membrane.voltage_v >= 0.0 {
                        spikes += 1;
                        if i >= 40000 * scale && i <= 140000 * scale {
                            train_spikes += 1;
                        }
                        if i > 140000 * scale {
                            recovery_spikes += 1;
                        }
                    }
                    previous_v = snap.membrane.voltage_v;
                    min_atp = min_atp.min(snap.pools.atp);
                    if i % sample_every == 0 {
                        shuttle_csv::write_snapshot(&mut csv, &cell)?;
                    }
                }
                csv.flush()?;
                writeln!(summary, "{name},{dt_s:.17e},{steps},0.1,0.001,0.05,5,{:.17e},{spikes},{train_spikes},{recovery_spikes},{min_atp:.17e},{completed},{failure}",
                    if stimulate { 0.2 } else { 0.0 })?;
                summary.flush()?;
                let end = cell.snapshot();
                println!(
                    "{name}: t={:.4} s; failure={failure}; spikes={spikes}; ATP={:.6e}; O2={:.6e}; cycles={:.6e}",
                    end.time_s, end.pools.atp, end.fuels.oxygen, end.cycles_mol
                );
            }
        }
    }
    for w in [&mut metadata, &mut pumps, &mut supplies] {
        w.flush()?;
    }
    if let Some(w) = outer_csv.as_mut() {
        w.flush()?;
    }
    if let Some(w) = synthase_csv.as_mut() {
        w.flush()?;
    }
    if let Some(w) = controls.as_mut() {
        w.flush()?;
    }
    Ok(())
}
