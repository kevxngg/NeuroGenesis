use neurogenesis_atomic_core::{
    coupled::{FARADAY_C_MOL, HH_SQUID_TEMPERATURE_K},
    metabolism::MolarPools,
    mitochondrial_transport::MatrixPools,
    synthase_kinetics::SynthaseKinetics,
    synthase_thermodynamics::{ReversibleSynthase, SynthaseState},
};
const V: f64 = 1e-16;
const CAP: f64 = 5e-15;
const N: f64 = 8.0 / 3.0;
const R: f64 = 8.31446261815324;
#[path = "../examples/support/activity_model.rs"]
mod activity_model;
#[test]
fn selecting_a_control_preserves_state_and_signed_history() {
    let mut setup = activity_model::setup("reference").unwrap();
    setup.carrier.mitochondria.reversible_synthase =
        Some(ReversibleSynthase::conditional_reference());
    let mut cell = setup.build().unwrap();
    for _ in 0..20000 {
        cell.step(2.5e-6, 0.0).unwrap();
    }
    let before = cell.snapshot();
    for mode in [
        SynthaseKinetics::MassAction,
        SynthaseKinetics::ProtonSaturatedBalance,
        SynthaseKinetics::LegacyPrefactorAffinityGate,
        SynthaseKinetics::LegacyFixedDiagnostic,
    ] {
        let changed = cell.clone().with_synthase_kinetics(mode).unwrap();
        let after = changed.snapshot();
        assert_eq!(before.pools, after.pools);
        assert_eq!(before.time_s, after.time_s);
        assert_eq!(before.membrane.voltage_v, after.membrane.voltage_v);
        assert_eq!(
            before.mitochondria.unwrap().atp_mol,
            after.mitochondria.unwrap().atp_mol
        );
        assert_eq!(
            before.transport.unwrap().matrix,
            after.transport.unwrap().matrix
        );
        assert_eq!(
            before.mitochondria.unwrap().psi_v,
            after.mitochondria.unwrap().psi_v
        );
    }
    let mut unchanged = cell
        .clone()
        .with_synthase_kinetics(SynthaseKinetics::MassAction)
        .unwrap();
    cell.step(2.5e-6, 0.0).unwrap();
    unchanged.step(2.5e-6, 0.0).unwrap();
    assert_eq!(cell.snapshot().pools, unchanged.snapshot().pools);
}

#[test]
fn cold_direct_gate_is_rejected_as_unresolved_instead_of_overshooting_equilibrium() {
    let mut setup = activity_model::setup("reference").unwrap();
    setup.carrier.mitochondria.reversible_synthase =
        Some(ReversibleSynthase::conditional_reference());
    setup.carrier.mitochondria.synthase_kinetics = SynthaseKinetics::LegacyPrefactorAffinityGate;
    let mut cell = setup.build().unwrap();
    let before = cell.snapshot();
    assert!(cell.step(2.5e-6, 0.0).is_err());
    assert_eq!(before.pools, cell.snapshot().pools);
    assert_eq!(before.time_s, cell.snapshot().time_s);
}

#[test]
fn disabled_direct_gate_has_zero_relaxation_even_with_zero_initial_matrix_atp() {
    let mut setup = activity_model::setup("reference").unwrap();
    setup.carrier.mitochondria.reversible_synthase =
        Some(ReversibleSynthase::conditional_reference());
    setup.carrier.mitochondria.synthase_kinetics = SynthaseKinetics::LegacyPrefactorAffinityGate;
    setup.carrier.mitochondria.synthase_max_mol_s = 0.0;
    let mut cell = setup.build().unwrap();
    cell.step(2.5e-6, 0.0).unwrap();
    assert_eq!(cell.snapshot().mitochondria.unwrap().synthase_mol_s, 0.0);
}

#[test]
fn direct_controls_retain_a_negative_accumulated_synthase_extent() {
    let mut setup = activity_model::setup("reference").unwrap();
    setup.carrier.mitochondria.reversible_synthase =
        Some(ReversibleSynthase::conditional_reference());
    setup.carrier.initial.atp = 0.05 * setup.carrier.matrix_volume_m3;
    setup.bio.kinetics.tca_max_mol_m3_s = 0.0;
    setup.bio.kinetics.nad_respiration_max_mol_m3_s = 0.0;
    setup.bio.kinetics.fad_respiration_max_mol_m3_s = 0.0;
    let mut cell = setup.build().unwrap();
    for _ in 0..400 {
        cell.step(2.5e-6, 0.0).unwrap();
    }
    let before = cell.snapshot();
    assert!(before.mitochondria.unwrap().atp_mol < 0.0);
    for mode in [
        SynthaseKinetics::LegacyPrefactorAffinityGate,
        SynthaseKinetics::LegacyFixedDiagnostic,
    ] {
        let mut changed = cell.clone().with_synthase_kinetics(mode).unwrap();
        assert_eq!(
            changed.snapshot().mitochondria.unwrap().atp_mol,
            before.mitochondria.unwrap().atp_mol
        );
        changed.step(2.5e-6, 0.0).unwrap();
        assert!(changed.snapshot().mitochondria.unwrap().atp_mol < 0.0);
    }
    let old = activity_model::setup("reference").unwrap().build().unwrap();
    assert!(old
        .with_synthase_kinetics(SynthaseKinetics::ProtonSaturatedBalance)
        .is_err());
}
fn pools(atp: f64, adp: f64, pi: f64, h: f64) -> MolarPools {
    MatrixPools {
        atp: atp * V,
        adp: adp * V,
        phosphate: pi * V,
        water: 55000.0 * V,
        protons: h * V,
    }
    .as_molar()
}
fn rate(mode: SynthaseKinetics, m: MolarPools, hi: f64, psi: f64) -> SynthaseState {
    mode.rate(
        ReversibleSynthase::conditional_reference(),
        CAP,
        N,
        m,
        V,
        hi,
        psi,
        HH_SQUID_TEMPERATURE_K,
    )
    .unwrap()
}
#[test]
fn saturated_law_preserves_real_affinity_and_detailed_balance() {
    for psi in [0.0, 0.15, 0.25, 0.4] {
        for hi in [1e-7, 1e-4, 1e-2] {
            let m = pools(2.0, 0.5, 3.0, 1e-4);
            let s = rate(SynthaseKinetics::ProtonSaturatedBalance, m, hi, psi);
            let q = (0.5 / 1000.0) * (3.0 / 1000.0) / (2.0 / 1000.0);
            let a = -30500.0
                + R * HH_SQUID_TEMPERATURE_K * f64::ln(q)
                + N * FARADAY_C_MOL * psi
                + N * R * HH_SQUID_TEMPERATURE_K * (hi / 1e-4).ln();
            assert!((s.affinity_j_mol.unwrap() - a).abs() < 1e-8);
            assert!(
                ((s.forward_mol_s / s.reverse_mol_s).ln() - a / (R * HH_SQUID_TEMPERATURE_K)).abs()
                    < 1e-10
            );
            assert!(s.net_mol_s * a >= 0.0 && s.net_mol_s.abs() <= CAP);
        }
    }
}
#[test]
fn real_gate_keeps_the_independent_legacy_prefactor_and_cannot_hydrolyze() {
    let m = pools(2.0, 0.5, 3.0, 1e-4);
    let s = rate(SynthaseKinetics::LegacyPrefactorAffinityGate, m, 1e-4, 0.3);
    let a = s.affinity_j_mol.unwrap();
    let pref = CAP * (0.5 / 0.6) * (3.0 / 3.1) * (1e-4 / 1.01e-4) * (1e-4 / 1.01e-4);
    assert!(
        (s.net_mol_s / (pref * -(-a / (R * HH_SQUID_TEMPERATURE_K)).exp_m1()) - 1.0).abs() < 1e-12
    );
    let back = rate(SynthaseKinetics::LegacyPrefactorAffinityGate, m, 1e-4, 0.0);
    assert!(back.affinity_j_mol.unwrap() < 0.0);
    assert_eq!(
        (back.forward_mol_s, back.reverse_mol_s, back.net_mol_s),
        (0.0, 0.0, 0.0)
    );
}
#[test]
fn both_new_controls_stop_at_equilibrium_without_cancellation() {
    let m = pools(2.0, 0.5, 3.0, 1e-4);
    let dg = -30500.0 + R * HH_SQUID_TEMPERATURE_K * ((0.5_f64 * 3.0) / (1000.0 * 2.0)).ln();
    let psi = -dg / (N * FARADAY_C_MOL);
    for mode in [
        SynthaseKinetics::ProtonSaturatedBalance,
        SynthaseKinetics::LegacyPrefactorAffinityGate,
    ] {
        let at = rate(mode, m, 1e-4, psi);
        assert!(at.net_mol_s.abs() < 1e-26);
        assert!(rate(mode, m, 1e-4, psi + 1e-9).net_mol_s > 0.0);
        assert!(rate(mode, m, 1e-4, psi - 1e-9).net_mol_s <= 0.0);
    }
}
#[test]
fn missing_directional_reactants_and_positive_h_domain_are_explicit() {
    for mode in [
        SynthaseKinetics::ProtonSaturatedBalance,
        SynthaseKinetics::LegacyPrefactorAffinityGate,
    ] {
        let forward = rate(mode, pools(0.0, 0.5, 3.0, 1e-4), 1e-4, 0.0);
        assert!(forward.net_mol_s > 0.0 && forward.reverse_mol_s == 0.0);
        let absent = rate(mode, pools(0.0, 0.0, 0.0, 1e-4), 1e-4, 0.2);
        assert_eq!(absent.net_mol_s, 0.0);
        for (adp, pi) in [(0.0, 3.0), (0.5, 0.0)] {
            let back = rate(mode, pools(2.0, adp, pi, 1e-4), 1e-4, 0.2);
            assert_eq!(back.forward_mol_s, 0.0);
            assert!(back.net_mol_s <= 0.0);
        }
        assert!(mode
            .rate(
                ReversibleSynthase::conditional_reference(),
                CAP,
                N,
                pools(1.0, 1.0, 1.0, 0.0),
                V,
                1e-4,
                0.2,
                HH_SQUID_TEMPERATURE_K
            )
            .is_err());
    }
}
