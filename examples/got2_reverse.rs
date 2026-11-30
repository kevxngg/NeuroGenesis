use neurogenesis_atomic_core::{
    bioenergetics::{Bioenergetics, FuelKinetics, FuelPools, ProtonBuffer},
    constants::ELEMENTARY_CHARGE_C,
    coupled::{CoupledNeuron, CoupledParameters, Geometry, InitialConditions, TEMPERATURE_K},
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
    let thermal = 1.380649e-23 * TEMPERATURE_K / ELEMENTARY_CHARGE_C;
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
        let redox = model.redox;
        let mito = carrier.mitochondria;
        let kinase = off;
        let k = bio.kinetics;
        let pp = p.pump;
        let mut fields = vec![
            ("steps", steps as f64),
            (
                "calibration",
                if model.calibration.is_some() {
                    1.0
                } else {
                    0.0
                },
            ),
            ("enzyme_scale", model.substrate_scale_mol_m3),
            ("enzyme_h_scale", model.proton_scale_mol_m3),
            ("mas_max", redox.mas_max_mol_s),
            ("gps_max", redox.glycerol_max_mol_s),
            ("qox_max", redox.quinol_oxidation_max_mol_s),
            ("redox_scale", redox.redox_scale_mol_m3),
            ("shuttle_h_scale", redox.proton_scale_mol_m3),
            ("q_oxygen_half", redox.oxygen_half_mol_m3),
            ("matrix_volume", carrier.matrix_volume_m3),
            ("matrix_buffer", carrier.matrix_buffer.total_mol),
            ("matrix_kd", carrier.matrix_buffer.dissociation_mol_m3),
            ("ant_max", carrier.ant_max_mol_s),
            ("pic_max", carrier.phosphate_max_mol_s),
            ("nucleotide_scale", carrier.nucleotide_scale_mol_m3),
            ("phosphate_scale", carrier.phosphate_scale_mol_m3),
            ("transport_h_scale", carrier.proton_scale_mol_m3),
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
            ("sample_every", sample_every as f64),
            ("dt_s", 2.5e-6),
            ("area_m2", geometry.area_m2),
            ("inside_volume_m3", V),
            ("outside_volume_m3", V),
            ("temperature_k", TEMPERATURE_K),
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
        let protein_fields = [
            ("MDH1_amount", "MDH1_kcat", "MDH1_keq"),
            ("OGC_amount", "OGC_kcat", "OGC_keq"),
            ("MDH2_amount", "MDH2_kcat", "MDH2_keq"),
            ("GOT2_amount", "GOT2_kcat", "GOT2_keq"),
            ("AGC_amount", "AGC_kcat", "AGC_keq"),
            ("GOT1_amount", "GOT1_kcat", "GOT1_keq"),
            ("GPD1_amount", "GPD1_kcat", "GPD1_keq"),
            ("GPD2_amount", "GPD2_kcat", "GPD2_keq"),
        ];
        for (i, (amount, kcat, keq)) in protein_fields.into_iter().enumerate() {
            fields.push((amount, model.proteins[i].amount_mol));
            fields.push((kcat, model.proteins[i].turnover_per_s));
            fields.push((keq, model.proteins[i].equilibrium_ratio));
        }
        let exported = model.calibration.unwrap_or(profile);
        let parameter_names = [
            (
                "MDH1_ka",
                "MDH1_kb",
                "MDH1_kp",
                "MDH1_kq",
                "MDH1_kia",
                "MDH1_kib",
                "MDH1_kip",
                "MDH1_kiq",
                "MDH1_ratio",
                "MDH1_h_ref",
            ),
            (
                "GPD1_ka",
                "GPD1_kb",
                "GPD1_kp",
                "GPD1_kq",
                "GPD1_kia",
                "GPD1_kib",
                "GPD1_kip",
                "GPD1_kiq",
                "GPD1_ratio",
                "GPD1_h_ref",
            ),
        ];
        for (i, (ka, kb, kp, kq, kia, kib, kip, kiq, ratio, h)) in
            parameter_names.into_iter().enumerate()
        {
            let p = if i == 0 { exported.mdh1 } else { exported.gpd1 };
            fields.extend([
                (ka, p.ka),
                (kb, p.kb),
                (kp, p.kp),
                (kq, p.kq),
                (kia, p.kia),
                (kib, p.kib),
                (kip, p.kip),
                (kiq, p.kiq),
                (ratio, p.reverse_forward_capacity_ratio),
                (h, p.reference_h_mol_m3),
            ]);
        }
        fields.push(("dhap_reactive_fraction", exported.dhap_reactive_fraction));
        fields.push((
            "mdh2_model",
            if exported.mdh2.is_some() { 1.0 } else { 0.0 },
        ));
        let mdh2 = exported.mdh2.unwrap_or_default();
        fields.extend([
            ("mdh2_k1", mdh2.k1),
            ("mdh2_km1", mdh2.km1),
            ("mdh2_k2", mdh2.k2),
            ("mdh2_km2", mdh2.km2),
            ("mdh2_k3", mdh2.k3),
            ("mdh2_k4", mdh2.k4),
            ("mdh2_km4a", mdh2.km4[0]),
            ("mdh2_km4b", mdh2.km4[1]),
            ("mdh2_km4c", mdh2.km4[2]),
            ("mdh2_pk01", mdh2.pk0[0]),
            ("mdh2_pk02", mdh2.pk0[1]),
            ("mdh2_pkq1", mdh2.pkq[0]),
            ("mdh2_pkq2", mdh2.pkq[1]),
        ]);

        for (name, model, default) in [
            (
                "GOT1",
                exported.got1,
                neurogenesis_atomic_core::got::Got::human_got1(),
            ),
            (
                "GOT2",
                exported.got2,
                neurogenesis_atomic_core::got::Got::human_got2(),
            ),
        ] {
            let g = model.unwrap_or(default);
            if name == "GOT1" {
                fields.extend([
                    ("GOT1_profile", if model.is_some() { 1.0 } else { 0.0 }),
                    ("GOT1_ka", g.ka),
                    ("GOT1_kb", g.kb),
                    ("GOT1_kp", g.kp),
                    ("GOT1_kq", g.kq),
                    ("GOT1_forward", g.forward_per_s),
                    ("GOT1_reverse", g.reverse_per_s),
                ]);
            } else {
                fields.extend([
                    ("GOT2_profile", if model.is_some() { 1.0 } else { 0.0 }),
                    ("GOT2_ka", g.ka),
                    ("GOT2_kb", g.kb),
                    ("GOT2_kp", g.kp),
                    ("GOT2_kq", g.kq),
                    ("GOT2_forward", g.forward_per_s),
                    ("GOT2_reverse", g.reverse_per_s),
                ]);
            }
        }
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
            CoupledNeuron::new_with_enzymes(p, geometry, init, kinase, 0.0, bio, carrier, model)?;
        let mut csv = BufWriter::new(File::create(root.join(format!("{name}.csv")))?);
        writeln!(csv,"time_s,voltage_v,m,h,n,Na_i,Na_o,K_i,K_o,Cl_i,Cl_o,ATP,ADP,Pi,water,protons,ENa,EK,ECl,INa,IK,ICl,Ipump,cycles,Na_out,K_out,Cl_out,injected_charge_c,charge_residual_c,AMP,ak_extent,ak_rate,glucose,pyruvate,lactate,O2,CO2,NAD,NADH,FAD,FADH2,G,T,NR,FR,L,vg,vt,vn,vf,vl,food_ATP,food_rate,buffer_H,ims_H,ims_bound,transferred_H,psi,pmf,synth_ATP,synth_rate,leak_extent,leak_rate,nad_drive,fad_drive,matrix_ATP,matrix_ADP,matrix_Pi,matrix_water,matrix_H,matrix_bound,ANT,PiC,ANT_rate,PiC_rate,transfer_charge,NAD_c,NADH_c,NAD_m,NADH_m,Q,QH2,MAS,GPS,Qox,MAS_rate,GPS_rate,Qox_rate,OAA_c,Mal_c,Asp_c,Glu_c,AKG_c,OAA_m,Mal_m,Asp_m,Glu_m,AKG_m,DHAP,G3P,MDH1_e,OGC_e,MDH2_e,GOT2_e,AGC_e,GOT1_e,GPD1_e,GPD2_e,MDH1_v,OGC_v,MDH2_v,GOT2_v,AGC_v,GOT1_v,GPD1_v,GPD2_v")?;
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
            let s = cell.snapshot();
            let mt = s.mitochondria.unwrap();
            let rx = s.shuttles.unwrap();
            let enz = s.enzymes.unwrap();
            let tr = s.transport.unwrap();
            let matrix = tr.matrix;
            let mp = s.pools;
            let f = s.fuels;
            let e = s.metabolic_extents_mol;
            let r = s.pathway_rates_mol_s;
            let mut values = vec![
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
                matrix.atp,
                matrix.adp,
                matrix.phosphate,
                matrix.water,
                matrix.protons,
                tr.matrix_bound_protons_mol,
                tr.ant_extent_mol,
                tr.phosphate_extent_mol,
                tr.ant_mol_s,
                tr.phosphate_mol_s,
                mt.transferred_charge_mol,
                rx.cytosol.nad,
                rx.cytosol.nadh,
                rx.matrix.nad,
                rx.matrix.nadh,
                rx.quinone_mol,
                rx.quinol_mol,
                rx.mas_extent_mol,
                rx.glycerol_extent_mol,
                rx.quinol_oxidation_extent_mol,
                rx.mas_mol_s,
                rx.glycerol_mol_s,
                rx.quinol_oxidation_mol_s,
            ];
            values.extend(enz.pools.amounts());
            values.extend(enz.extents_mol);
            values.extend(enz.rates_mol_s);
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
        "Partial calibrated shuttle extrapolation {} experiments saved in {}",
        env!("CARGO_PKG_VERSION"),
        root.display()
    );
    Ok(())
}
