//! Shared calibrated-shuttle experiment CSV schema and parameter provenance.
use neurogenesis_atomic_core::{
    bioenergetics::Bioenergetics,
    coupled::{CoupledNeuron, CoupledParameters, Geometry, HH_SQUID_TEMPERATURE_K},
    enzyme_calibration::EnzymeCalibration,
    mitochondrial_transport::MitochondrialTransport,
    regeneration::AdenylateKinase,
    respiration_thermodynamics::RespiratoryPotentials,
    shuttle_enzymes::ShuttleEnzymes,
    synthase_thermodynamics::ReversibleSynthase,
};
use std::io::{self, Write};

#[allow(clippy::too_many_arguments)]
pub fn write_metadata(
    metadata: &mut impl Write,
    index: usize,
    name: &str,
    geometry: Geometry,
    p: CoupledParameters,
    model: ShuttleEnzymes,
    bio: Bioenergetics,
    carrier: MitochondrialTransport,
    steps: usize,
    sample_every: usize,
    dt_s: f64,
) -> io::Result<()> {
    let v = geometry.inside_volume_m3;
    let redox = model.redox;
    let mito = carrier.mitochondria;
    // Legacy rows export the reference values with synthase_reversible = 0.
    let synthase = mito
        .reversible_synthase
        .unwrap_or(ReversibleSynthase::conditional_reference());
    // Legacy rows export the reference potentials with respiration_real = 0.
    let potentials = mito
        .respiratory_potentials
        .unwrap_or(RespiratoryPotentials::thauer_reference());
    let kinase = AdenylateKinase::default();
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
        (
            "synthase_reversible",
            if mito.reversible_synthase.is_some() {
                1.0
            } else {
                0.0
            },
        ),
        ("synthase_g0", synthase.standard_hydrolysis_j_mol),
        ("synthase_href", synthase.reference_h_mol_m3),
        ("synthase_kd", synthase.adp_scale_mol_m3),
        ("synthase_kp", synthase.phosphate_scale_mol_m3),
        ("synthase_kt", synthase.atp_scale_mol_m3),
        (
            "respiration_real",
            f64::from(u8::from(mito.respiratory_potentials.is_some())),
        ),
        (
            "respiration_quinol_real",
            f64::from(u8::from(
                mito.respiratory_potentials
                    .is_some_and(|r| r.real_quinol_gate),
            )),
        ),
        ("resp_nad_e0", potentials.nad_e0_v),
        ("resp_o2_e0", potentials.o2_e0_v),
        ("resp_q_e0", potentials.ubiquinone_e0_v),
        ("resp_href", potentials.reference_h_mol_m3),
        ("resp_henry", potentials.o2_henry_298_mol_m3_pa),
        ("resp_henry_t", potentials.o2_henry_temperature_k),
        ("resp_p0", potentials.standard_pressure_pa),
        ("synthase_kh", synthase.proton_scale_mol_m3),
        ("synthase_kinetics", mito.synthase_kinetics as u8 as f64),
        (
            "synthase_proton_half",
            neurogenesis_atomic_core::synthase_kinetics::LEGACY_PROTON_HALF_MOL_M3,
        ),
        ("sample_every", sample_every as f64),
        ("dt_s", dt_s),
        ("area_m2", geometry.area_m2),
        ("inside_volume_m3", v),
        ("outside_volume_m3", geometry.outside_volume_m3),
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
    let exported = model
        .calibration
        .unwrap_or(EnzymeCalibration::human_liver());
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
    Ok(())
}

pub fn write_header(csv: &mut impl Write) -> io::Result<()> {
    writeln!(csv,"time_s,voltage_v,m,h,n,Na_i,Na_o,K_i,K_o,Cl_i,Cl_o,ATP,ADP,Pi,water,protons,ENa,EK,ECl,INa,IK,ICl,Ipump,cycles,Na_out,K_out,Cl_out,injected_charge_c,charge_residual_c,AMP,ak_extent,ak_rate,glucose,pyruvate,lactate,O2,CO2,NAD,NADH,FAD,FADH2,G,T,NR,FR,L,vg,vt,vn,vf,vl,food_ATP,food_rate,buffer_H,ims_H,ims_bound,transferred_H,psi,pmf,synth_ATP,synth_rate,leak_extent,leak_rate,nad_drive,fad_drive,matrix_ATP,matrix_ADP,matrix_Pi,matrix_water,matrix_H,matrix_bound,ANT,PiC,ANT_rate,PiC_rate,transfer_charge,NAD_c,NADH_c,NAD_m,NADH_m,Q,QH2,MAS,GPS,Qox,MAS_rate,GPS_rate,Qox_rate,OAA_c,Mal_c,Asp_c,Glu_c,AKG_c,OAA_m,Mal_m,Asp_m,Glu_m,AKG_m,DHAP,G3P,MDH1_e,OGC_e,MDH2_e,GOT2_e,AGC_e,GOT1_e,GPD1_e,GPD2_e,MDH1_v,OGC_v,MDH2_v,GOT2_v,AGC_v,GOT1_v,GPD1_v,GPD2_v,glc_import,O2_import,glc_import_rate,O2_import_rate,ims_K,outer_H,outer_H_rate,outer_phi")?;
    Ok(())
}

pub fn write_snapshot(csv: &mut impl Write, cell: &CoupledNeuron) -> io::Result<()> {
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
    values.extend([
        s.glucose_import_mol,
        s.oxygen_import_mol,
        s.glucose_import_mol_s,
        s.oxygen_import_mol_s,
        s.outer_membrane.map_or(0.0, |o| o.potassium_mol),
        s.outer_membrane.map_or(0.0, |o| o.proton_extent_mol),
        s.outer_membrane.map_or(0.0, |o| o.proton_mol_s),
        s.outer_membrane.map_or(0.0, |o| o.dimensionless_potential),
    ]);
    writeln!(
        csv,
        "{}",
        values
            .iter()
            .map(|value| format!("{value:.17e}"))
            .collect::<Vec<_>>()
            .join(",")
    )?;
    Ok(())
}
