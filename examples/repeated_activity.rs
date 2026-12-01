//! Repeated stimulation without resetting pools or changing kinetic capacities.
#[path = "support/activity_model.rs"]
mod activity_model;
#[path = "support/basal_model.rs"]
mod basal_model;
#[path = "support/shuttle_csv.rs"]
mod shuttle_csv;

use neurogenesis_atomic_core::activity::{pump_transport_work_j_mol, PulseTrain};
use std::{
    error::Error,
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};

fn main() -> Result<(), Box<dyn Error>> {
    let basal = match std::env::args().nth(2).as_deref() {
        None => false,
        Some("--basal") => true,
        _ => return Err("unknown activity study option".into()),
    };
    if std::env::args().len() > 3 {
        return Err("too many activity arguments".into());
    }
    let folder = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "output/repeated_activity".into());
    let root = Path::new(&folder);
    fs::create_dir_all(root)?;
    let mut metadata = BufWriter::new(File::create(root.join("experiments.csv"))?);
    let mut summary = BufWriter::new(File::create(root.join("activity.csv"))?);
    writeln!(summary, "scenario,dt_s,steps,pulse_start_s,pulse_width_s,pulse_period_s,pulse_count,amplitude_a_m2,spikes,train_spikes,recovery_spikes,min_atp_mol,max_pump_work_j_mol")?;
    let mut index = 0;
    let mut pump_metadata = if basal {
        let mut w = BufWriter::new(File::create(root.join("pump.csv"))?);
        writeln!(w,"scenario,enabled,capacity,g0,h_ref,na_scale,k_scale,atp_scale,gNa_background,gK_background")?;
        Some(w)
    } else {
        None
    };
    let conditions = if basal {
        basal_model::CONDITIONS
    } else {
        activity_model::CONDITIONS
    };
    for condition in conditions {
        let refinements = if condition == "reference" || condition == "basal_healthy" {
            2
        } else {
            1
        };
        for refinement in 0..refinements {
            let scale = 1usize << refinement;
            let dt_s = 2.5e-6 / scale as f64;
            let steps = 800000 * scale;
            let sample_every = 200 * scale;
            for stimulate in [false, true] {
                let suffix = if refinement == 0 { "" } else { "_half" };
                let mode = if stimulate { "train" } else { "rest" };
                let name = format!("{condition}_{mode}{suffix}");
                let (setup, pump) = if basal {
                    basal_model::setup(condition)?
                } else {
                    (activity_model::setup(condition)?, None)
                };
                let mut cell = setup.build()?;
                if let Some(model) = pump {
                    cell = cell.with_pump_model(model)?;
                }
                if let Some(w) = pump_metadata.as_mut() {
                    let model=pump.unwrap_or(neurogenesis_atomic_core::pump_thermodynamics::PumpModel {
                        kinetics:neurogenesis_atomic_core::pump_thermodynamics::ReversiblePump::conditional_reference(),
                        sodium_background_s_m2:0.0,potassium_background_s_m2:0.0,
                    });
                    let k = model.kinetics;
                    writeln!(
                        w,
                        "{name},{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
                        if pump.is_some() { 1 } else { 0 },
                        k.capacity_mol_m2_s,
                        k.standard_hydrolysis_j_mol,
                        k.reference_h_mol_m3,
                        k.sodium_scale_mol_m3,
                        k.potassium_scale_mol_m3,
                        k.atp_scale_mol_m3,
                        model.sodium_background_s_m2,
                        model.potassium_background_s_m2
                    )?;
                }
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
                let mut spikes = 0;
                let mut train_spikes = 0;
                let mut recovery_spikes = 0;
                let mut min_atp = f64::INFINITY;
                let mut max_work = f64::NEG_INFINITY;
                let mut previous_v = cell.snapshot().membrane.voltage_v;
                for i in 0..=steps {
                    if i > 0 {
                        cell.step(dt_s, train.current_at(i - 1))?;
                    }
                    let s = cell.snapshot();
                    if previous_v < 0.0 && s.membrane.voltage_v >= 0.0 {
                        spikes += 1;
                        if i >= 40000 * scale && i <= 140000 * scale {
                            train_spikes += 1;
                        }
                        if i > 140000 * scale {
                            recovery_spikes += 1;
                        }
                    }
                    previous_v = s.membrane.voltage_v;
                    min_atp = min_atp.min(s.pools.atp);
                    max_work = max_work.max(pump_transport_work_j_mol(
                        s.sodium_reversal_v,
                        s.potassium_reversal_v,
                        s.membrane.voltage_v,
                    )?);
                    if i % sample_every == 0 {
                        shuttle_csv::write_snapshot(&mut csv, &cell)?;
                    }
                }
                csv.flush()?;
                writeln!(summary, "{name},{dt_s:.17e},{steps},0.1,0.001,0.05,5,{:.17e},{spikes},{train_spikes},{recovery_spikes},{min_atp:.17e},{max_work:.17e}",
                    if stimulate { 0.2 } else { 0.0 })?;
                summary.flush()?;
                let end = cell.snapshot();
                println!("{name}: spikes={spikes}; ATP={:.6e}; production={:.6e}; cycles={:.6e}; V={:.3} mV",
                    end.pools.atp, end.fuel_atp_produced_mol, end.cycles_mol, 1000.0*end.membrane.voltage_v);
            }
        }
    }
    metadata.flush()?;
    if let Some(w) = pump_metadata.as_mut() {
        w.flush()?;
    }
    Ok(())
}
