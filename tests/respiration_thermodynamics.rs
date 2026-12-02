//! v0.22: respiration gates from real redox potentials (NAD+/NADH, Q/QH2, O2/H2O).
use neurogenesis_atomic_core::{
    coupled::{FARADAY_C_MOL, HH_SQUID_TEMPERATURE_K},
    mitochondria::Mitochondria,
    respiration_thermodynamics::RespiratoryPotentials,
};
#[path = "../examples/support/activity_model.rs"]
#[allow(dead_code)]
mod activity_model;

const R: f64 = 8.31446261815324;
const F: f64 = FARADAY_C_MOL;

fn rp() -> RespiratoryPotentials {
    RespiratoryPotentials::thauer_reference()
}

/// O2 concentration (mol/m3) whose activity is 1 at the model temperature.
fn unit_o2(p: RespiratoryPotentials) -> f64 {
    p.o2_henry_mol_m3_pa(HH_SQUID_TEMPERATURE_K) * p.standard_pressure_pa
}

#[test]
fn standard_energies_follow_the_cited_potentials() {
    let p = rp();
    assert_eq!(
        (p.nad_e0_v, p.o2_e0_v, p.ubiquinone_e0_v),
        (-0.320, 0.818, 0.113)
    );
    assert!((p.nadh_standard_j_mol() - (-2.0 * F * (0.818 + 0.320))).abs() < 1e-9);
    assert!((p.quinol_standard_j_mol() - (-2.0 * F * (0.818 - 0.113))).abs() < 1e-9);
    // Close to the legacy fixed 220 kJ/mol: the legacy gate is this standard value.
    assert!((-p.nadh_standard_j_mol() - 219_600.0).abs() < 200.0);
}

#[test]
fn henry_constant_and_temperature_dependence_match_the_compilation() {
    let p = rp();
    assert!((p.o2_henry_mol_m3_pa(298.15) - 1.3e-5).abs() < 1e-20);
    let expected = 1.3e-5 * (1500.0 * (1.0 / HH_SQUID_TEMPERATURE_K - 1.0 / 298.15)).exp();
    assert!((p.o2_henry_mol_m3_pa(HH_SQUID_TEMPERATURE_K) / expected - 1.0).abs() < 1e-12);
}

#[test]
fn nadh_affinity_matches_an_independent_free_energy() {
    let p = rp();
    let (nad, nadh, o2, hm, water, pmf): (f64, f64, f64, f64, f64, f64) =
        (0.2, 0.05, 0.15, 6e-5, 55000.0, 0.2);
    let rt = R * HH_SQUID_TEMPERATURE_K;
    let a_o2 = o2 / unit_o2(p);
    let dg = -2.0 * F * (0.818 + 0.320)
        + rt * ((nad / nadh).ln() - (hm / 1e-4).ln() + (water / 55000.0).ln() - 0.5 * a_o2.ln());
    let expected = -dg - 10.0 * F * pmf;
    let a = p
        .nadh_affinity_j_mol(nad, nadh, o2, hm, water, pmf, HH_SQUID_TEMPERATURE_K)
        .unwrap();
    assert!((a - expected).abs() < 1e-6, "{a} vs {expected}");
}

#[test]
fn quinol_affinity_has_no_net_proton_and_six_pumped_charges() {
    let p = rp();
    let (q, qh2, o2, water, pmf): (f64, f64, f64, f64, f64) = (0.03, 0.01, 0.15, 55000.0, 0.21);
    let rt = R * HH_SQUID_TEMPERATURE_K;
    let a_o2 = o2 / unit_o2(p);
    let dg = -2.0 * F * (0.818 - 0.113) + rt * ((q / qh2).ln() - 0.5 * a_o2.ln());
    let a = p
        .quinol_affinity_j_mol(q, qh2, o2, water, pmf, HH_SQUID_TEMPERATURE_K)
        .unwrap();
    assert!((a - (-dg - 6.0 * F * pmf)).abs() < 1e-6);
}

#[test]
fn affinity_rises_with_reduced_nad_oxygen_and_matrix_acidity() {
    let p = rp();
    let a = |nad: f64, nadh: f64, o2: f64, hm: f64| {
        p.nadh_affinity_j_mol(nad, nadh, o2, hm, 55000.0, 0.2, HH_SQUID_TEMPERATURE_K)
            .unwrap()
    };
    let base = a(0.2, 0.05, 0.15, 1e-4);
    assert!(a(0.05, 0.2, 0.15, 1e-4) > base);
    assert!(a(0.2, 0.05, 0.3, 1e-4) > base);
    assert!(a(0.2, 0.05, 0.15, 2e-4) > base);
}

#[test]
fn gate_is_forward_only_zero_at_static_head_and_never_against_affinity() {
    let p = rp();
    let rt = R * HH_SQUID_TEMPERATURE_K;
    for pmf in [0.0, 0.1, 0.2, 0.22, 0.23, 0.25, 0.4] {
        let a = p
            .nadh_affinity_j_mol(0.2, 0.05, 0.15, 1e-4, 55000.0, pmf, HH_SQUID_TEMPERATURE_K)
            .unwrap();
        let d = p.drive(Some(a), HH_SQUID_TEMPERATURE_K);
        assert!((0.0..=1.0).contains(&d));
        if a <= 0.0 {
            assert_eq!(d, 0.0);
        } else {
            assert!((d - (-(-a / rt).exp_m1())).abs() < 1e-15);
        }
    }
    // Static head: the pmf that makes A = 0 stops the gate.
    let a0 = p
        .nadh_affinity_j_mol(0.2, 0.05, 0.15, 1e-4, 55000.0, 0.0, HH_SQUID_TEMPERATURE_K)
        .unwrap();
    let head = a0 / (10.0 * F);
    let a = p
        .nadh_affinity_j_mol(0.2, 0.05, 0.15, 1e-4, 55000.0, head, HH_SQUID_TEMPERATURE_K)
        .unwrap();
    assert!(a.abs() < 1e-6 && p.drive(Some(a), HH_SQUID_TEMPERATURE_K) < 1e-9);
}

#[test]
fn depleted_reactants_close_or_saturate_the_gate_without_nan() {
    let p = rp();
    let d = |nad: f64, nadh: f64, o2: f64| {
        p.drive(
            p.nadh_affinity_j_mol(nad, nadh, o2, 1e-4, 55000.0, 0.2, HH_SQUID_TEMPERATURE_K),
            HH_SQUID_TEMPERATURE_K,
        )
    };
    assert_eq!(
        p.nadh_affinity_j_mol(0.2, 0.0, 0.15, 1e-4, 55000.0, 0.2, HH_SQUID_TEMPERATURE_K),
        Some(f64::NEG_INFINITY)
    );
    assert_eq!(d(0.2, 0.0, 0.15), 0.0); // no NADH
    assert_eq!(d(0.2, 0.05, 0.0), 0.0); // no O2
    assert_eq!(d(0.0, 0.05, 0.15), 1.0); // no NAD+: infinitely favourable
    let q = |q: f64, qh2: f64, o2: f64| {
        p.drive(
            p.quinol_affinity_j_mol(q, qh2, o2, 55000.0, 0.2, HH_SQUID_TEMPERATURE_K),
            HH_SQUID_TEMPERATURE_K,
        )
    };
    assert_eq!(q(0.03, 0.0, 0.15), 0.0);
    assert_eq!(q(0.0, 0.01, 0.15), 1.0);
}

#[test]
fn invalid_inputs_are_rejected() {
    let p = rp();
    assert!(p
        .nadh_affinity_j_mol(-1.0, 0.05, 0.15, 1e-4, 55000.0, 0.2, HH_SQUID_TEMPERATURE_K)
        .is_none_or(|a| a.is_nan()));
    let mut bad = rp();
    bad.standard_pressure_pa = 0.0;
    assert!(bad.validate().is_err());
    let m = Mitochondria {
        respiratory_potentials: Some(bad),
        ..Mitochondria::default()
    };
    assert!(m.validate().is_err());
}

fn steps(cell: &mut neurogenesis_atomic_core::coupled::CoupledNeuron, n: usize, dt: f64) {
    for _ in 0..n {
        cell.step(dt, 0.0).unwrap();
    }
}

#[test]
fn default_mode_keeps_the_fixed_energy_gates() {
    let s = activity_model::setup("reference").unwrap();
    assert!(s.carrier.mitochondria.respiratory_potentials.is_none());
    let mut cell = s.build().unwrap();
    let m = s.carrier.mitochondria;
    let rt = R * HH_SQUID_TEMPERATURE_K;
    for _ in 0..20 {
        steps(&mut cell, 1000, 2.5e-6);
        let mito = cell.snapshot().mitochondria.unwrap();
        let gate = |e: f64, n: f64| {
            let a = e - n * F * mito.proton_motive_force_v;
            if a > 0.0 {
                -(-a / rt).exp_m1()
            } else {
                0.0
            }
        };
        assert!((mito.nad_drive - gate(m.nad_redox_j_mol, 10.0)).abs() < 1e-15);
        assert!((mito.fad_drive - gate(m.fad_redox_j_mol, 6.0)).abs() < 1e-15);
        assert_eq!(mito.quinol_drive, mito.fad_drive);
    }
}

#[test]
fn real_potential_mode_uses_matrix_nad_oxygen_and_protons() {
    let mut s = activity_model::setup("reference").unwrap();
    s.carrier.mitochondria.respiratory_potentials = Some(rp());
    let p = rp();
    let mut cell = s.build().unwrap();
    for _ in 0..20 {
        steps(&mut cell, 1000, 2.5e-6);
        let x = cell.snapshot();
        let mito = x.mitochondria.unwrap();
        let tr = x.transport.unwrap();
        let rx = x.shuttles.unwrap();
        let vm = s.carrier.matrix_volume_m3;
        let a = p.nadh_affinity_j_mol(
            rx.matrix.nad / vm,
            rx.matrix.nadh / vm,
            x.fuels.oxygen / s.geometry.inside_volume_m3,
            tr.matrix.protons / vm,
            tr.matrix.water / vm,
            mito.proton_motive_force_v,
            HH_SQUID_TEMPERATURE_K,
        );
        assert!((mito.nad_drive - p.drive(a, HH_SQUID_TEMPERATURE_K)).abs() < 1e-15);
        // FAD branch keeps its fixed gate (flavoprotein potential not identified).
        let fixed = s.carrier.mitochondria.fad_redox_j_mol - 6.0 * F * mito.proton_motive_force_v;
        let expected_fad = if fixed > 0.0 {
            -(-fixed / (R * HH_SQUID_TEMPERATURE_K)).exp_m1()
        } else {
            0.0
        };
        assert!((mito.fad_drive - expected_fad).abs() < 1e-15);
        if let Some(a) = a {
            assert!(
                mito.nad_drive == 0.0 || a > 0.0,
                "respiration against its affinity"
            );
        }
    }
}

#[test]
fn real_potential_mode_converges_and_rejects_invalid_steps_atomically() {
    let mut s = activity_model::setup("reference").unwrap();
    s.carrier.mitochondria.respiratory_potentials = Some(rp());
    let mut coarse = s.build().unwrap();
    let mut fine = s.build().unwrap();
    steps(&mut coarse, 4000, 2.5e-6);
    steps(&mut fine, 8000, 1.25e-6);
    let (a, b) = (coarse.snapshot(), fine.snapshot());
    assert!((a.membrane.voltage_v - b.membrane.voltage_v).abs() < 1e-9);
    assert!(
        (a.metabolic_extents_mol[2] - b.metabolic_extents_mol[2]).abs()
            <= 1e-6 * a.metabolic_extents_mol[2].abs().max(1e-24)
    );
    let before = coarse.snapshot();
    assert!(coarse.step(1.0, 0.0).is_err());
    assert_eq!(before.time_s, coarse.snapshot().time_s);
}

#[test]
fn real_potential_mode_requires_separate_matrix_nad_pools() {
    // Transport without redox shuttles has no matrix NAD/NADH or Q pools: the
    // cell-wide NAD would be misread as matrix NAD, so the mode must be rejected.
    let s = activity_model::setup("reference").unwrap();
    let mut carrier = s.carrier;
    carrier.mitochondria.respiratory_potentials = Some(rp());
    let built = neurogenesis_atomic_core::coupled::CoupledNeuron::new_with_transport(
        s.parameters,
        s.geometry,
        s.initial,
        neurogenesis_atomic_core::regeneration::AdenylateKinase::default(),
        0.0,
        s.bio,
        carrier,
    );
    assert!(built.is_err());
}

#[test]
fn real_potential_mode_requires_explicit_matrix_transport() {
    let m = Mitochondria {
        respiratory_potentials: Some(rp()),
        ..Mitochondria::default()
    };
    let p = neurogenesis_atomic_core::mitochondrial_transport::MatrixPools {
        atp: 1e-18,
        adp: 1e-18,
        phosphate: 1e-18,
        water: 5.5e-11,
        protons: 1e-19,
    }
    .as_molar();
    assert!(m.measure(p, 1e-15, [0.0, 0.0, 0.0, 0.0]).is_err());
}
