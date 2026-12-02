use neurogenesis_atomic_core::constants::thermal_voltage_v;
use neurogenesis_atomic_core::{
    bioenergetics::{Bioenergetics, FuelKinetics, FuelPools, ProtonBuffer},
    coupled::{
        CoupledNeuron, CoupledParameters, Geometry, InitialConditions, HH_SQUID_TEMPERATURE_K,
    },
    metabolism::{MolarPools, PumpKinetics},
    mitochondria::Mitochondria,
    regeneration::AdenylateKinase,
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
        .unwrap_or_else(|| "output/mitochondria".into());
    let root = Path::new(&folder);
    fs::create_dir_all(root)?;
    let base = Bioenergetics {
        initial: FuelPools {
            glucose: V,
            oxygen: 0.2 * V,
            nad: V,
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
    let mito = Mitochondria::default();
    let mut redox = base;
    redox.initial.glucose = 0.0;
    redox.initial.nadh = V;
    redox.initial.fadh2 = 0.2 * V;
    let mut anoxic = redox;
    anoxic.initial.oxygen = 0.0;
    let mut no_pi = initial();
    no_pi.pools.phosphate = 0.0;
    let mut no_pump = demand;
    no_pump.pump.maximum_mol_m2_s = 0.0;
    let off = AdenylateKinase::default();
    let experiments = [
        ("fuel", base, demand, initial(), mito),
        ("redox", redox, demand, initial(), mito),
        (
            "synthase_blocked",
            redox,
            demand,
            initial(),
            Mitochondria {
                synthase_max_mol_s: 0.0,
                ..mito
            },
        ),
        ("no_oxygen", anoxic, demand, initial(), mito),
        (
            "high_leak",
            redox,
            demand,
            initial(),
            Mitochondria {
                leak_mol_s_v: 1e-12,
                ..mito
            },
        ),
        ("no_phosphate", redox, no_pump, no_pi, mito),
        (
            "precharged",
            anoxic,
            demand,
            initial(),
            Mitochondria {
                initial_psi_v: 0.18,
                ..mito
            },
        ),
    ];
    let mut metadata = BufWriter::new(File::create(root.join("experiments.csv"))?);
    for (index, (name, bio, p, init, mito)) in experiments.into_iter().enumerate() {
        let steps = 15000;
        let kinase = off;
        let k = bio.kinetics;
        let pp = p.pump;
        let fields = [
            ("steps", steps as f64),
            ("ims_volume", mito.intermembrane_volume_m3),
            ("ims_buffer", mito.buffer.total_mol),
            ("ims_kd", mito.buffer.dissociation_mol_m3),
            ("mito_capacitance", mito.capacitance_f),
            ("h_per_atp", mito.protons_per_atp),
            ("atp_load", mito.phosphorylation_j_mol),
            ("nad_energy", mito.nad_redox_j_mol),
            ("fad_energy", mito.fad_redox_j_mol),
            ("synthase_max", mito.synthase_max_mol_s),
            ("leak_conductance", mito.leak_mol_s_v),
            ("sample_every", 10.0),
            ("area_m2", geometry.area_m2),
            ("inside_volume_m3", V),
            ("outside_volume_m3", V),
            ("temperature_k", HH_SQUID_TEMPERATURE_K),
            ("capacitance_f_m2", p.capacitance_f_m2),
            ("gNa", p.sodium_s_m2),
            ("gK", p.potassium_s_m2),
            ("gCl", p.chloride_s_m2),
            ("yield_n", k.nad_atp_yield),
            ("yield_f", k.fad_atp_yield),
            ("buffer_total", bio.buffer.total_mol),
            ("buffer_kd", bio.buffer.dissociation_mol_m3),
            ("kinase_forward", kinase.forward_m3_mol_s),
            ("kinase_equilibrium", kinase.equilibrium_ratio),
            ("gly_max", k.glycolysis_max_mol_m3_s),
            ("tca_max", k.tca_max_mol_m3_s),
            ("nad_max", k.nad_respiration_max_mol_m3_s),
            ("fad_max", k.fad_respiration_max_mol_m3_s),
            ("ldh_max", k.lactate_max_mol_m3_s),
            ("substrate_half", k.substrate_half_mol_m3),
            ("oxygen_half", k.oxygen_half_mol_m3),
            ("priming_half", k.atp_priming_half_mol_m3),
            ("proton_half", k.proton_half_mol_m3),
            ("pump_max", pp.maximum_mol_m2_s),
            ("na_half", pp.sodium_half_mol_m3),
            ("k_half", pp.potassium_half_mol_m3),
            ("atp_half", pp.atp_half_mol_m3),
            ("water_half", pp.water_half_mol_m3),
        ];
        if index == 0 {
            writeln!(
                metadata,
                "scenario,{}",
                fields
                    .iter()
                    .map(|(key, _)| *key)
                    .collect::<Vec<_>>()
                    .join(",")
            )?;
        }
        writeln!(
            metadata,
            "{name},{}",
            fields
                .iter()
                .map(|(_, value)| format!("{value:.17e}"))
                .collect::<Vec<_>>()
                .join(",")
        )?;
        let mut cell =
            CoupledNeuron::new_with_mitochondria(p, geometry, init, kinase, 0.0, bio, Some(mito))?;
        let mut csv = BufWriter::new(File::create(root.join(format!("{name}.csv")))?);
        writeln!(csv,"time_s,voltage_v,m,h,n,Na_i,Na_o,K_i,K_o,Cl_i,Cl_o,ATP,ADP,Pi,water,protons,ENa,EK,ECl,INa,IK,ICl,Ipump,cycles,Na_out,K_out,Cl_out,injected_charge_c,charge_residual_c,AMP,ak_extent,ak_rate,glucose,pyruvate,lactate,O2,CO2,NAD,NADH,FAD,FADH2,G,T,NR,FR,L,vg,vt,vn,vf,vl,food_ATP,food_rate,buffer_H,ims_H,ims_bound,transferred_H,psi,pmf,synth_ATP,synth_rate,leak_extent,leak_rate,nad_drive,fad_drive")?;
        for i in 0..=steps {
            if i > 0 {
                cell.step(
                    1e-5,
                    if (500..600).contains(&(i - 1)) {
                        0.2
                    } else {
                        0.0
                    },
                )?;
            }
            if i % 10 != 0 && i != steps {
                continue;
            }
            let s = cell.snapshot();
            let mt = s.mitochondria.unwrap();
            let mp = s.pools;
            let f = s.fuels;
            let e = s.metabolic_extents_mol;
            let r = s.pathway_rates_mol_s;
            let values = [
                s.time_s,
                s.membrane.voltage_v,
                s.membrane.m,
                s.membrane.h,
                s.membrane.n,
                mp.sodium_inside,
                mp.sodium_outside,
                mp.potassium_inside,
                mp.potassium_outside,
                s.chloride_inside_mol,
                s.chloride_outside_mol,
                mp.atp,
                mp.adp,
                mp.phosphate,
                mp.water,
                mp.protons,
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
                f.glucose,
                f.pyruvate,
                f.lactate,
                f.oxygen,
                f.carbon_dioxide,
                f.nad,
                f.nadh,
                f.fad,
                f.fadh2,
                e[0],
                e[1],
                e[2],
                e[3],
                e[4],
                r[0],
                r[1],
                r[2],
                r[3],
                r[4],
                s.fuel_atp_produced_mol,
                s.fuel_atp_production_mol_s,
                s.buffer_bound_protons_mol,
                mt.protons_mol,
                mt.bound_protons_mol,
                mt.transferred_protons_mol,
                mt.psi_v,
                mt.proton_motive_force_v,
                mt.atp_mol,
                mt.synthase_mol_s,
                mt.leak_extent_mol,
                mt.leak_mol_s,
                mt.nad_drive,
                mt.fad_drive,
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
        println!("{name}: ATP={:.6e} mol; fuel ATP={:.6e}; O2={:.6e}; CO2={:.6e}; pump={:.6e} A/m2; V={:.3} mV",
            end.pools.atp,end.fuel_atp_produced_mol,end.fuels.oxygen,end.fuels.carbon_dioxide,end.pump_a_m2,end.membrane.voltage_v*1000.0);
    }
    metadata.flush()?;
    println!(
        "Chemiosmosis {} experiments saved in {}",
        env!("CARGO_PKG_VERSION"),
        root.display()
    );
    Ok(())
}
