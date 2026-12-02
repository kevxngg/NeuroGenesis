//! v0.20: reversible ATP synthase driven by the real matrix phosphorylation potential.
use neurogenesis_atomic_core::{
    coupled::{FARADAY_C_MOL, HH_SQUID_TEMPERATURE_K},
    metabolism::MolarPools,
    mitochondria::Mitochondria,
    mitochondrial_transport::MatrixPools,
    synthase_thermodynamics::ReversibleSynthase,
};
#[path = "../examples/support/activity_model.rs"]
#[allow(dead_code)]
mod activity_model;

const R: f64 = 8.31446261815324;
const VM: f64 = 1e-16; // matrix volume used only for these unit checks, m3
const N: f64 = 8.0 / 3.0;
const CAP: f64 = 5e-15;

fn matrix(atp: f64, adp: f64, pi: f64, h: f64) -> MolarPools {
    MatrixPools {
        atp: atp * VM,
        adp: adp * VM,
        phosphate: pi * VM,
        water: 55000.0 * VM,
        protons: h * VM,
    }
    .as_molar()
}

/// Independent thermodynamic affinity of synthesis, J/mol: dG_hydrolysis + n F pmf.
fn affinity(s: ReversibleSynthase, atp: f64, adp: f64, pi: f64, hm: f64, hi: f64, psi: f64) -> f64 {
    let rt = R * HH_SQUID_TEMPERATURE_K;
    let q = (adp / 1000.0) * (pi / 1000.0) * (hm / s.reference_h_mol_m3) / ((atp / 1000.0) * 1.0);
    let dg_h = s.standard_hydrolysis_j_mol + rt * q.ln();
    let pmf = psi + rt / FARADAY_C_MOL * (hi / hm).ln();
    dg_h + N * FARADAY_C_MOL * pmf
}

fn state(
    s: ReversibleSynthase,
    atp: f64,
    adp: f64,
    pi: f64,
    hm: f64,
    hi: f64,
    psi: f64,
) -> (f64, f64, f64, Option<f64>) {
    let x = s
        .rate(
            CAP,
            N,
            matrix(atp, adp, pi, hm),
            VM,
            hi,
            psi,
            HH_SQUID_TEMPERATURE_K,
        )
        .unwrap();
    (
        x.forward_mol_s,
        x.reverse_mol_s,
        x.net_mol_s,
        x.affinity_j_mol,
    )
}

#[test]
fn affinity_and_detailed_balance_match_the_independent_free_energy() {
    let s = ReversibleSynthase::conditional_reference();
    let (atp, adp, pi, hm, hi, psi) = (2.0, 0.5, 3.0, 1e-4, 2e-4, 0.15);
    let (f, b, net, a) = state(s, atp, adp, pi, hm, hi, psi);
    let expected = affinity(s, atp, adp, pi, hm, hi, psi);
    let a = a.unwrap();
    assert!(
        (a - expected).abs() < 1e-6 * expected.abs().max(1.0),
        "{a} vs {expected}"
    );
    assert!(((f / b).ln() - a / (R * HH_SQUID_TEMPERATURE_K)).abs() < 1e-9);
    assert!((net - (f - b)).abs() <= 1e-12 * f.max(b));
}

#[test]
fn net_flux_vanishes_at_thermodynamic_equilibrium() {
    let s = ReversibleSynthase::conditional_reference();
    let (atp, adp, pi, hm, hi) = (2.0, 0.5, 3.0, 1e-4, 1e-4);
    // psi that makes A = 0 with equal pH: n F psi = -dG_h.
    let rt = R * HH_SQUID_TEMPERATURE_K;
    let dg_h = affinity(s, atp, adp, pi, hm, hi, 0.0);
    let psi_eq = -dg_h / (N * FARADAY_C_MOL);
    let (f, _, net, a) = state(s, atp, adp, pi, hm, hi, psi_eq);
    assert!(a.unwrap().abs() < 1e-6 * rt);
    assert!(net.abs() < 1e-9 * f, "net {net} forward {f}");
}

#[test]
fn high_pmf_synthesizes_and_collapsed_pmf_hydrolyses_atp() {
    let s = ReversibleSynthase::conditional_reference();
    let (_, _, syn, a1) = state(s, 2.0, 0.5, 3.0, 1e-4, 1e-4, 0.25);
    assert!(a1.unwrap() > 0.0 && syn > 0.0);
    let (_, _, hyd, a2) = state(s, 2.0, 0.5, 3.0, 1e-4, 1e-4, 0.0);
    assert!(a2.unwrap() < 0.0 && hyd < 0.0);
}

#[test]
fn depleted_reactants_bound_the_direction_without_nan() {
    let s = ReversibleSynthase::conditional_reference();
    // No ATP: only synthesis possible, even at zero pmf.
    let (_, b, net, a) = state(s, 0.0, 0.5, 3.0, 1e-4, 1e-4, 0.0);
    assert!(b == 0.0 && net >= 0.0 && a.is_none());
    // No ADP or no Pi: only hydrolysis, even at high pmf.
    for (adp, pi) in [(0.0, 3.0), (0.5, 0.0)] {
        let (f, _, net, a) = state(s, 2.0, adp, pi, 1e-4, 1e-4, 0.3);
        assert!(f == 0.0 && net <= 0.0 && a.is_none());
    }
    // No IMS protons: synthesis impossible, hydrolysis pumps into the IMS.
    let (f, _, net, _) = state(s, 2.0, 0.5, 3.0, 1e-4, 0.0, 0.3);
    assert!(f == 0.0 && net < 0.0);
    // Nothing to react.
    let (f, b, net, _) = state(s, 0.0, 0.0, 0.0, 1e-4, 1e-4, 0.2);
    assert_eq!((f, b, net), (0.0, 0.0, 0.0));
}

#[test]
fn extreme_inputs_stay_finite_bounded_and_dissipative() {
    let s = ReversibleSynthase::conditional_reference();
    for psi in [-0.5, -0.1, 0.0, 0.1, 0.2, 0.3, 0.5] {
        for atp in [1e-30, 1e-6, 2.0, 50.0] {
            for adp in [1e-30, 1e-3, 0.5, 50.0] {
                for hi in [1e-12, 1e-4, 1e-2] {
                    let (f, b, net, a) = state(s, atp, adp, 3.0, 1e-4, hi, psi);
                    assert!(f.is_finite() && b.is_finite() && net.is_finite());
                    assert!(net.abs() <= CAP * (1.0 + 1e-12));
                    let a = a.unwrap();
                    assert!(net * a >= -1e-30, "negative dissipation {net} {a}");
                }
            }
        }
    }
}

#[test]
fn hand_computed_balanced_point_gives_one_sixth_capacity_each_way() {
    // s = p = 1 (ADP = Pi = ATP = 0.1 mM, H_m = H_IMS = H_ref, a_w = 1) and psi
    // chosen so L = 0: sigma(0) = 1/2, J+ = J- = V (1/2)(1)/(1+1+1) = V/6.
    let s = ReversibleSynthase::conditional_reference();
    let rt = R * HH_SQUID_TEMPERATURE_K;
    let l0 = -30500.0 / rt - 1000f64.ln() + 0.1f64.ln();
    let psi = -l0 * rt / (N * FARADAY_C_MOL);
    let x = s
        .rate(
            CAP,
            N,
            matrix(0.1, 0.1, 0.1, 1e-4),
            VM,
            1e-4,
            psi,
            HH_SQUID_TEMPERATURE_K,
        )
        .unwrap();
    assert!((x.forward_mol_s - CAP / 6.0).abs() < 1e-12 * CAP);
    assert!((x.reverse_mol_s - CAP / 6.0).abs() < 1e-12 * CAP);
    assert!(x.net_mol_s.abs() < 1e-12 * CAP);
}

#[test]
fn invalid_parameters_and_states_are_rejected() {
    let mut s = ReversibleSynthase::conditional_reference();
    s.adp_scale_mol_m3 = 0.0;
    assert!(s.validate().is_err());
    let m = Mitochondria {
        reversible_synthase: Some(s),
        ..Mitochondria::default()
    };
    assert!(m.validate().is_err());
    let s = ReversibleSynthase::conditional_reference();
    assert!(s
        .rate(
            -1.0,
            N,
            matrix(1.0, 1.0, 1.0, 1e-4),
            VM,
            1e-4,
            0.1,
            HH_SQUID_TEMPERATURE_K
        )
        .is_err());
    assert!(s
        .rate(
            CAP,
            0.0,
            matrix(1.0, 1.0, 1.0, 1e-4),
            VM,
            1e-4,
            0.1,
            HH_SQUID_TEMPERATURE_K
        )
        .is_err());
    assert!(s
        .rate(
            CAP,
            N,
            matrix(1.0, 1.0, 1.0, 1e-4),
            VM,
            f64::NAN,
            0.1,
            HH_SQUID_TEMPERATURE_K
        )
        .is_err());
    assert!(s
        .rate(
            CAP,
            N,
            matrix(1.0, 1.0, 1.0, 1e-4),
            0.0,
            1e-4,
            0.1,
            HH_SQUID_TEMPERATURE_K
        )
        .is_err());
}

#[test]
fn mitochondria_without_explicit_transport_reject_the_reversible_mode() {
    let m = Mitochondria {
        reversible_synthase: Some(ReversibleSynthase::conditional_reference()),
        ..Mitochondria::default()
    };
    let p = MatrixPools {
        atp: 1e-18,
        adp: 1e-18,
        phosphate: 1e-18,
        water: 5.5e-11,
        protons: 1e-19,
    }
    .as_molar();
    assert!(m.measure(p, 1e-15, [0.0, 0.0, 0.0, 0.0]).is_err());
}

fn steps(cell: &mut neurogenesis_atomic_core::coupled::CoupledNeuron, n: usize, dt: f64) {
    for _ in 0..n {
        cell.step(dt, 0.0).unwrap();
    }
}

fn reversible(s: &mut activity_model::Setup) {
    s.carrier.mitochondria.reversible_synthase = Some(ReversibleSynthase::conditional_reference());
}

#[test]
fn default_fixed_load_mode_still_uses_the_legacy_gate() {
    let s = activity_model::setup("reference").unwrap();
    assert!(s.carrier.mitochondria.reversible_synthase.is_none());
    let mut cell = s.build().unwrap();
    let m = s.carrier.mitochondria;
    let vm = s.carrier.matrix_volume_m3;
    let vi = m.intermembrane_volume_m3;
    let rt = R * HH_SQUID_TEMPERATURE_K;
    let mut synthesized = false;
    for _ in 0..40 {
        steps(&mut cell, 1000, 2.5e-6);
        let x = cell.snapshot();
        let mito = x.mitochondria.unwrap();
        let mx = x.transport.unwrap().matrix;
        // Legacy formula written out independently of src/mitochondria.rs.
        let sat = |amount: f64, half: f64| amount / (amount + half * vm);
        let a = m.protons_per_atp * FARADAY_C_MOL * mito.proton_motive_force_v
            - m.phosphorylation_j_mol;
        let drive = if a > 0.0 { -(-a / rt).exp_m1() } else { 0.0 };
        let expected =
            m.synthase_max_mol_s * sat(mx.adp, 0.1) * sat(mx.phosphate, 0.1) * mito.protons_mol
                / (mito.protons_mol + 1e-6 * vi)
                * sat(mx.protons, 1e-6)
                * drive;
        assert!((mito.synthase_mol_s - expected).abs() <= 1e-12 * expected.abs() + 1e-35);
        assert!(mito.synthase_mol_s >= 0.0 && mito.atp_mol >= 0.0);
        synthesized |= mito.synthase_mol_s > 0.0;
    }
    assert!(synthesized, "legacy gate never opened in 0.1 s");
}

#[test]
fn without_oxygen_the_reversible_synthase_hydrolyses_atp_with_exact_ledgers() {
    let mut s = activity_model::setup("no_oxygen").unwrap();
    s.initial.pools.atp = 0.8e-15;
    s.initial.pools.adp = 1.22e-15;
    s.initial.pools.phosphate = 4.22e-15;
    let matrix_atp0 = s.carrier.initial.atp;
    reversible(&mut s);
    let mut cell = s.build().unwrap();
    let mut min_rate = f64::INFINITY;
    for _ in 0..4000 {
        cell.step(2.5e-6, 0.0).unwrap();
        min_rate = min_rate.min(cell.snapshot().mitochondria.unwrap().synthase_mol_s);
    }
    let x = cell.snapshot();
    let tr = x.transport.unwrap();
    let mito = x.mitochondria.unwrap();
    assert!(min_rate < 0.0, "no hydrolytic synthase turnover without O2");
    // Matrix ATP = initial + TCA + signed synthase - ANT export.
    let expected = matrix_atp0 + x.metabolic_extents_mol[1] + mito.atp_mol - tr.ant_extent_mol;
    assert!((tr.matrix.atp - expected).abs() < 1e-27);
    assert!(cell.charge_balance_residual_c().abs() < 1e-21);
}

#[test]
fn reversible_mode_converges_when_the_step_is_halved() {
    let mut s = activity_model::setup("reference").unwrap();
    reversible(&mut s);
    let mut coarse = s.build().unwrap();
    let mut fine = s.build().unwrap();
    steps(&mut coarse, 4000, 2.5e-6);
    steps(&mut fine, 8000, 1.25e-6);
    let (a, b) = (coarse.snapshot(), fine.snapshot());
    assert!((a.membrane.voltage_v - b.membrane.voltage_v).abs() < 1e-9);
    let (ma, mb) = (
        a.mitochondria.unwrap().atp_mol,
        b.mitochondria.unwrap().atp_mol,
    );
    assert!((ma - mb).abs() <= 1e-6 * ma.abs().max(1e-24));
}

#[test]
fn invalid_reversible_step_is_rejected_atomically() {
    let mut s = activity_model::setup("reference").unwrap();
    reversible(&mut s);
    let mut cell = s.build().unwrap();
    steps(&mut cell, 10, 2.5e-6);
    let before = cell.snapshot();
    assert!(cell.step(1.0, 0.0).is_err());
    let after = cell.snapshot();
    assert_eq!(before.time_s, after.time_s);
    assert_eq!(
        before.mitochondria.unwrap().atp_mol,
        after.mitochondria.unwrap().atp_mol
    );
}
