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
    let divisor: usize = match args.next() {
        None => 1,
        Some(v) => v.parse()?,
    };
    if divisor == 0 || args.next().is_some() {
        return Err("usage: substrate_supply <folder> [duration-divisor]".into());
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
    for condition in supply_model::CONDITIONS {
        let refinements = if condition == "supplied" { 2 } else { 1 };
        for refinement in 0..refinements {
            let scale = 1usize << refinement;
            let dt_s = 2.5e-6 / scale as f64;
            let steps = STEPS * scale / divisor;
            let sample_every = SAMPLE_EVERY * scale;
            for stimulate in [false, true] {
                let suffix = if refinement == 0 { "" } else { "_half" };
                let mode = if stimulate { "train" } else { "rest" };
                let name = format!("{condition}_{mode}{suffix}");
                let (setup, pump, supply) = supply_model::setup(condition)?;
                let mut cell = setup.build()?.with_pump_model(pump)?;
                if let Some(s) = supply {
                    cell = cell.with_substrate_supply(s)?;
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
                shuttle_csv::write_metadata(
                    &mut metadata,
                    index,
                    &name,
                    setup.geometry,
                    setup.parameters,
                    setup.enzymes,
                    setup.bio,
                    setup.carrier,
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
    Ok(())
}
