use neurogenesis_atomic_core::constants::thermal_voltage_v;
use neurogenesis_atomic_core::{
    coupled::{
        CoupledNeuron, CoupledParameters, Geometry, InitialConditions, HH_SQUID_TEMPERATURE_K,
    },
    metabolism::{MolarPools, PumpKinetics},
    regeneration::{energy_charge, AdenylateKinase},
};
use std::{
    error::Error,
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};

const VOLUME: f64 = 1e-15;
fn initial(atp: f64, adp: f64) -> InitialConditions {
    let thermal = thermal_voltage_v(HH_SQUID_TEMPERATURE_K);
    InitialConditions {
        pools: MolarPools {
            sodium_inside: 50.0 * VOLUME,
            sodium_outside: 50.0 * (0.050 / thermal).exp() * VOLUME,
            potassium_inside: 400.0 * VOLUME,
            potassium_outside: 400.0 * (-0.077 / thermal).exp() * VOLUME,
            atp: atp * VOLUME,
            adp: adp * VOLUME,
            phosphate: VOLUME,
            water: 55000.0 * VOLUME,
            protons: 1e-4 * VOLUME,
        },
        chloride_inside_mol: 40.0 * VOLUME,
        chloride_outside_mol: 40.0 * (0.0543 / thermal).exp() * VOLUME,
        voltage_v: -0.065,
    }
}

fn main() -> Result<(), Box<dyn Error>> {
    let folder = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "output/regeneration".into());
    let root = Path::new(&folder);
    fs::create_dir_all(root)?;
    let geometry = Geometry {
        area_m2: 1e-9,
        inside_volume_m3: VOLUME,
        outside_volume_m3: VOLUME,
    };
    let isolated = CoupledParameters {
        sodium_s_m2: 0.0,
        potassium_s_m2: 0.0,
        chloride_s_m2: 0.0,
        pump: PumpKinetics {
            maximum_mol_m2_s: 0.0,
            ..PumpKinetics::default()
        },
        ..CoupledParameters::default()
    };
    let limited = CoupledParameters {
        pump: PumpKinetics {
            maximum_mol_m2_s: 1e-6,
            atp_half_mol_m3: 1e-5,
            ..PumpKinetics::default()
        },
        ..isolated
    };
    // Coefficients and initial pools are synthetic control experiments, not fits.
    let experiments = [
        (
            "regeneration",
            CoupledParameters::default(),
            0.0,
            2.0,
            0.0,
            100.0,
            true,
            5000,
        ),
        (
            "disabled",
            CoupledParameters::default(),
            0.0,
            2.0,
            0.0,
            0.0,
            true,
            5000,
        ),
        ("isolated", isolated, 0.0, 2.0, 0.0, 100.0, false, 5000),
        ("reverse", isolated, 1.0, 0.0, 1.0, 100.0, false, 5000),
        (
            "no_substrate",
            CoupledParameters::default(),
            0.0,
            0.0,
            0.0,
            100.0,
            false,
            5000,
        ),
        (
            "limited_reserve",
            limited,
            0.0,
            0.002,
            0.0,
            1e5,
            false,
            10000,
        ),
    ];
    let mut metadata = BufWriter::new(File::create(root.join("experiments.csv"))?);
    writeln!(metadata, "scenario,steps,area_m2,inside_volume_m3,outside_volume_m3,temperature_k,capacitance_f_m2,gNa,gK,gCl,pump_max,na_half,k_half,atp_half,water_half,kinase_forward,equilibrium_ratio,dt_s")?;
    for (name, parameters, atp, adp, amp, coefficient, stimulate, steps) in experiments {
        let p = parameters.pump;
        let kinase = AdenylateKinase {
            forward_m3_mol_s: coefficient,
            equilibrium_ratio: 1.0,
        };
        writeln!(metadata, "{name},{steps},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},1.0,1e-5",
            geometry.area_m2, VOLUME, VOLUME, HH_SQUID_TEMPERATURE_K, parameters.capacitance_f_m2,
            parameters.sodium_s_m2, parameters.potassium_s_m2, parameters.chloride_s_m2,
            p.maximum_mol_m2_s, p.sodium_half_mol_m3, p.potassium_half_mol_m3, p.atp_half_mol_m3,
            p.water_half_mol_m3, coefficient)?;
        let mut cell = CoupledNeuron::new_with_regeneration(
            parameters,
            geometry,
            initial(atp, adp),
            kinase,
            amp * VOLUME,
        )?;
        let mut csv = BufWriter::new(File::create(root.join(format!("{name}.csv")))?);
        writeln!(csv, "time_s,voltage_v,m,h,n,Na_i,Na_o,K_i,K_o,Cl_i,Cl_o,ATP,ADP,Pi,water,protons,ENa,EK,ECl,INa,IK,ICl,Ipump,cycles,Na_out,K_out,Cl_out,injected_charge_c,charge_residual_c,AMP,ak_extent,ak_rate")?;
        for i in 0..=steps {
            if i > 0 {
                cell.step(
                    1e-5,
                    if stimulate && (500..600).contains(&(i - 1)) {
                        0.1
                    } else {
                        0.0
                    },
                )?;
            }
            let s = cell.snapshot();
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
                cell.injected_charge_c(),
                cell.charge_balance_residual_c(),
                s.amp_mol,
                s.adenylate_extent_mol,
                s.regeneration_mol_s,
            ];
            writeln!(
                csv,
                "{}",
                values
                    .iter()
                    .map(|value| format!("{value:.17e}"))
                    .collect::<Vec<_>>()
                    .join(",")
            )?;
        }
        csv.flush()?;
        let end = cell.snapshot();
        let charge = energy_charge(end.pools, end.amp_mol)
            .map(|x| format!("{x:.6}"))
            .unwrap_or_else(|_| "undefined (empty pool)".into());
        println!("{name}: ATP={:.6e}; ADP={:.6e}; AMP={:.6e} mol; pump={:.6e} A/m2; cycles={:.6e} mol; energy_charge={charge}",
            end.pools.atp, end.pools.adp, end.amp_mol, end.pump_a_m2, end.cycles_mol);
    }
    metadata.flush()?;
    println!(
        "Regeneration {} experiments saved in {}",
        env!("CARGO_PKG_VERSION"),
        root.display()
    );
    Ok(())
}
