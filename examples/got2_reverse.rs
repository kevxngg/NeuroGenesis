#[path = "support/shuttle_csv.rs"]
mod shuttle_csv;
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
use std::{
    error::Error,
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};
const V: f64 = 1e-15;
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
fn main() -> Result<(), Box<dyn Error>> {
    let folder = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "output/got2_reverse".into());
    let root = Path::new(&folder);
    fs::create_dir_all(root)?;
    let base = Bioenergetics {
        initial: FuelPools {
            glucose: V,
            oxygen: 0.2 * V,
            nad: 0.0,
            fad: 0.2 * V,
            ..FuelPools::default()
        },
        kinetics: FuelKinetics {
            nad_atp_yield: 0.0,
            fad_atp_yield: 0.0,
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
    };
    let geometry = Geometry {
        area_m2: 1e-9,
        inside_volume_m3: V,
        outside_volume_m3: V,
    };
    let demand = CoupledParameters {
        pump: PumpKinetics {
            maximum_mol_m2_s: 1e-6,
            atp_half_mol_m3: 0.001,
            ..PumpKinetics::default()
        },
        ..CoupledParameters::default()
    };
    let carrier = MitochondrialTransport::default();
    let mut mas = ShuttleEnzymes::default();
    mas.redox.cytosol = NadPool {
        nad: 0.5 * V,
        nadh: 0.5 * V,
    };
    let profile = EnzymeCalibration::human_liver();
    let mut isolated = base;
    isolated.initial.glucose = 0.0;
    let mut no_ant = carrier;
    no_ant.ant_max_mol_s = 0.0;
    let off = AdenylateKinase::default();
    let old = profile.with_mitochondrial_mdh2().with_human_got();
    let calibrated = old.with_got2_reverse_assay()?;
    let reference = calibrated.apply(mas)?;
    let mut low = old;
    low.got2 = Some(
        old.got2
            .unwrap()
            .with_reverse_glutamate_assay(8.91, 0.2, 0.001)?,
    );
    let mut high = old;
    high.got2 = Some(
        old.got2
            .unwrap()
            .with_reverse_glutamate_assay(8.91, 0.2, 0.1)?,
    );
    let mut got1_fast = reference;
    got1_fast.proteins[5].amount_mol *= 10.0;
    let mut got2_fast = reference;
    got2_fast.proteins[3].amount_mol *= 10.0;
    let mut all_fast = reference;
    for protein in all_fast.proteins.iter_mut().take(6) {
        protein.amount_mol *= 10.0;
    }
    let mut blocked_reference = reference;
    blocked_reference.proteins[2].amount_mol = 0.0;
    let mut blocked = all_fast;
    blocked.proteins[2].amount_mol = 0.0;
    let mut no_oxygen = isolated;
    no_oxygen.initial.oxygen = 0.0;
    let mut no_leak = carrier;
    no_leak.mitochondria.leak_mol_s_v = 0.0;
    let mut charged = carrier;
    charged.mitochondria.initial_psi_v = 0.22;
    let experiments = [
        (
            "long_legacy",
            isolated,
            demand,
            initial(),
            carrier,
            old.apply(mas)?,
        ),
        (
            "long_no_oxygen",
            no_oxygen,
            demand,
            initial(),
            carrier,
            reference,
        ),
        (
            "long_mdh2_blocked",
            isolated,
            demand,
            initial(),
            carrier,
            blocked_reference,
        ),
        (
            "legacy_reverse",
            isolated,
            demand,
            initial(),
            carrier,
            old.apply(mas)?,
        ),
        (
            "reverse_reference",
            isolated,
            demand,
            initial(),
            carrier,
            reference,
        ),
        (
            "low_oaa_hypothesis",
            isolated,
            demand,
            initial(),
            carrier,
            low.apply(mas)?,
        ),
        (
            "high_oaa_hypothesis",
            isolated,
            demand,
            initial(),
            carrier,
            high.apply(mas)?,
        ),
        ("got1_x10", isolated, demand, initial(), carrier, got1_fast),
        ("got2_x10", isolated, demand, initial(), carrier, got2_fast),
        (
            "long_reference",
            isolated,
            demand,
            initial(),
            carrier,
            reference,
        ),
        ("no_leak", isolated, demand, initial(), no_leak, reference),
        (
            "all_mas_x10",
            isolated,
            demand,
            initial(),
            carrier,
            all_fast,
        ),
        (
            "mdh2_blocked",
            isolated,
            demand,
            initial(),
            carrier,
            blocked,
        ),
        ("no_oxygen", no_oxygen, demand, initial(), carrier, all_fast),
        ("ant_blocked", isolated, demand, initial(), no_ant, all_fast),
        (
            "precharged",
            isolated,
            demand,
            initial(),
            charged,
            reference,
        ),
        (
            "precharged_no_oxygen",
            no_oxygen,
            demand,
            initial(),
            charged,
            reference,
        ),
    ];
    let mut metadata = BufWriter::new(File::create(root.join("experiments.csv"))?);
    for (index, (name, bio, p, init, carrier, model)) in experiments.into_iter().enumerate() {
        let steps = if name.starts_with("long_") {
            400000
        } else {
            80000
        };
        let sample_every = steps / 2000;
        shuttle_csv::write_metadata(
            &mut metadata,
            index,
            name,
            geometry,
            p,
            model,
            bio,
            carrier,
            steps,
            sample_every,
            2.5e-6,
        )?;
        let mut cell =
            CoupledNeuron::new_with_enzymes(p, geometry, init, off, 0.0, bio, carrier, model)?;
        let mut csv = BufWriter::new(File::create(root.join(format!("{name}.csv")))?);
        shuttle_csv::write_header(&mut csv)?;
        for i in 0..=steps {
            if i > 0 {
                cell.step(
                    2.5e-6,
                    if (2000..2400).contains(&(i - 1)) {
                        0.2
                    } else {
                        0.0
                    },
                )?;
            }
            if i % sample_every != 0 && i != steps {
                continue;
            }
            shuttle_csv::write_snapshot(&mut csv, &cell)?;
        }
        csv.flush()?;
        let end = cell.snapshot();
        println!("{name}: ATP={:.6e} mol; fuel ATP={:.6e}; O2={:.6e}; CO2={:.6e}; pump={:.6e} A/m2; V={:.3} mV",
            end.pools.atp,end.fuel_atp_produced_mol,end.fuels.oxygen,end.fuels.carbon_dioxide,end.pump_a_m2,end.membrane.voltage_v*1000.0);
    }
    metadata.flush()?;
    println!(
        "Partial calibrated shuttle extrapolation {} experiments saved in {}",
        env!("CARGO_PKG_VERSION"),
        root.display()
    );
    Ok(())
}
