use neurogenesis_atomic_core::constants::thermal_voltage_v;
use neurogenesis_atomic_core::{
    coupled::{
        CoupledNeuron, CoupledParameters, Geometry, InitialConditions, HH_SQUID_TEMPERATURE_K,
    },
    metabolism::{MolarPools, PumpKinetics},
};
use std::{
    error::Error,
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};

fn initial(volume: f64, atp: f64) -> InitialConditions {
    // Synthetic concentrations recovering the reference HH reversal potentials.
    let thermal = thermal_voltage_v(HH_SQUID_TEMPERATURE_K);
    InitialConditions {
        pools: MolarPools {
            sodium_inside: 50.0 * volume,
            sodium_outside: 50.0 * (0.050 / thermal).exp() * volume,
            potassium_inside: 400.0 * volume,
            potassium_outside: 400.0 * (-0.077 / thermal).exp() * volume,
            atp: atp * volume,
            adp: 0.5 * volume,
            phosphate: volume,
            water: 55000.0 * volume,
            protons: 1e-4 * volume,
        },
        chloride_inside_mol: 40.0 * volume,
        chloride_outside_mol: 40.0 * (0.0543 / thermal).exp() * volume,
        voltage_v: -0.065,
    }
}

fn main() -> Result<(), Box<dyn Error>> {
    let folder = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "output/coupled".into());
    let root = Path::new(&folder);
    fs::create_dir_all(root)?;
    let geometry = Geometry {
        area_m2: 1e-9,
        inside_volume_m3: 1e-15,
        outside_volume_m3: 1e-15,
    };
    let blocked = CoupledParameters {
        pump: PumpKinetics {
            maximum_mol_m2_s: 0.0,
            ..PumpKinetics::default()
        },
        ..CoupledParameters::default()
    };
    let pump_only = CoupledParameters {
        sodium_s_m2: 0.0,
        potassium_s_m2: 0.0,
        chloride_s_m2: 0.0,
        ..CoupledParameters::default()
    };
    let limited = CoupledParameters {
        pump: PumpKinetics {
            maximum_mol_m2_s: 1e-6,
            atp_half_mol_m3: 1e-5,
            ..PumpKinetics::default()
        },
        ..pump_only
    };
    let experiments = [
        ("active", CoupledParameters::default(), 2.0, true, 3000),
        ("blocked", blocked, 2.0, true, 3000),
        ("no_atp", CoupledParameters::default(), 0.0, true, 3000),
        ("pump_only", pump_only, 2.0, false, 1000),
        ("limited_atp", limited, 1e-4, false, 1000),
    ];
    let mut metadata = BufWriter::new(File::create(root.join("experiments.csv"))?);
    writeln!(metadata, "scenario,area_m2,inside_volume_m3,outside_volume_m3,temperature_k,capacitance_f_m2,gNa,gK,gCl,pump_max,na_half,k_half,atp_half,water_half,dt_s")?;
    for (name, parameters, atp, stimulate, steps) in experiments {
        let p = parameters.pump;
        writeln!(metadata, "{name},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},1e-5",
            geometry.area_m2, geometry.inside_volume_m3, geometry.outside_volume_m3, HH_SQUID_TEMPERATURE_K,
            parameters.capacitance_f_m2, parameters.sodium_s_m2, parameters.potassium_s_m2, parameters.chloride_s_m2,
            p.maximum_mol_m2_s, p.sodium_half_mol_m3, p.potassium_half_mol_m3, p.atp_half_mol_m3, p.water_half_mol_m3)?;
        let mut neuron = CoupledNeuron::new(parameters, geometry, initial(1e-15, atp))?;
        let mut csv = BufWriter::new(File::create(root.join(format!("{name}.csv")))?);
        writeln!(csv, "time_s,voltage_v,m,h,n,Na_i,Na_o,K_i,K_o,Cl_i,Cl_o,ATP,ADP,Pi,water,protons,ENa,EK,ECl,INa,IK,ICl,Ipump,cycles,Na_out,K_out,Cl_out,injected_charge_c,charge_residual_c")?;
        let mut peak = -1.0f64;
        for index in 0..=steps {
            if index > 0 {
                let injected = if stimulate && (500..600).contains(&(index - 1)) {
                    0.1
                } else {
                    0.0
                };
                neuron.step(1e-5, injected)?;
            }
            let s = neuron.snapshot();
            let p = s.pools;
            let values = [
                s.time_s,
                s.membrane.voltage_v,
                s.membrane.m,
                s.membrane.h,
                s.membrane.n,
                p.sodium_inside,
                p.sodium_outside,
                p.potassium_inside,
                p.potassium_outside,
                s.chloride_inside_mol,
                s.chloride_outside_mol,
                p.atp,
                p.adp,
                p.phosphate,
                p.water,
                p.protons,
                s.sodium_reversal_v,
                s.potassium_reversal_v,
                s.chloride_reversal_v,
                s.currents.sodium_a_m2,
                s.currents.potassium_a_m2,
                s.currents.leak_a_m2,
                s.pump_a_m2,
                s.cycles_mol,
                s.sodium_channel_outward_mol,
                s.potassium_channel_outward_mol,
                s.chloride_channel_outward_mol,
                neuron.injected_charge_c(),
                neuron.charge_balance_residual_c(),
            ];
            writeln!(
                csv,
                "{}",
                values
                    .iter()
                    .map(|v| format!("{v:.17e}"))
                    .collect::<Vec<_>>()
                    .join(",")
            )?;
            peak = peak.max(s.membrane.voltage_v);
        }
        csv.flush()?;
        let end = neuron.snapshot();
        println!("{name}: peak={:.3} mV; ATP={:.6e} mol; pump extent={:.6e} mol; charge residual={:.3e} C",
            peak * 1000.0, end.pools.atp, end.cycles_mol, neuron.charge_balance_residual_c());
    }
    metadata.flush()?;
    println!(
        "Coupled {} experiments saved in {}",
        env!("CARGO_PKG_VERSION"),
        root.display()
    );
    Ok(())
}
