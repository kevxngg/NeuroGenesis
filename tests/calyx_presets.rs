use neurogenesis_atomic_core::presynaptic::{
    ghk_single_channel_a, permeability_for_peak_current, voltage_at_peak_current,
    TerminalParameters, CALYX_P14_PEAK_CURRENT_A,
};

#[test]
fn frozen_study_e_preset_keeps_its_published_values() {
    let p = TerminalParameters::calyx_p14_study_e(2.0, 3);
    let i0 = ghk_single_channel_a(p.channel_permeability_m3_s, 0.0, 0.0, 2.0, p.temperature_k);
    assert!((i0 + 0.15e-12).abs() < 1e-18);
    assert_eq!(p.cluster_channels, 18.0);
    assert!(p.cluster_distances_m.is_none());
    assert_eq!(p.mobile_buffers[0].total_mol_m3, 0.176);
}

#[test]
fn peak_current_voltage_is_the_tail_after_a_square_pulse() {
    let p = TerminalParameters::calyx_p14_study_e(2.0, 0);
    let mut v = vec![-0.065; 50];
    v.extend(vec![0.0; 200]);
    v.extend(vec![-0.065; 300]);
    assert_eq!(voltage_at_peak_current(&v, 1e-6, 500, &p), -0.065);
    let mut held = vec![-0.065; 50];
    held.extend(vec![0.0; 500]);
    assert_eq!(voltage_at_peak_current(&held, 1e-6, 500, &p), 0.0);
}

#[test]
fn corrected_preset_carries_the_peak_current_and_geometry() {
    let reference = TerminalParameters::calyx_p14_study_e(2.0, 0);
    let v_star = -0.0437;
    let perm = permeability_for_peak_current(CALYX_P14_PEAK_CURRENT_A, v_star, &reference);
    let p = TerminalParameters::calyx_p14_corrected(2.0, 5, perm);
    let i = ghk_single_channel_a(perm, v_star, p.ca_rest_mol_m3, 2.0, p.temperature_k);
    assert!((i - CALYX_P14_PEAK_CURRENT_A).abs() < 1e-24);
    assert_eq!(p.cluster_channels, 16.0);
    let d = p.cluster_distances_m.as_ref().unwrap();
    assert_eq!(d.len(), 16);
    assert!((d.iter().cloned().fold(f64::MAX, f64::min) - 15e-9).abs() < 1e-21);
    assert_eq!(p.stochastic_seed, Some(5));
    let mut egta = p.clone();
    egta.add_egta_10mm_calyx_p14();
    assert_eq!(egta.mobile_buffers[0].total_mol_m3, 0.27);
    assert_eq!(egta.mobile_buffers.len(), 2);
    assert_eq!(egta.mobile_buffers[1].total_mol_m3, 10.0);
}

#[test]
fn constructor_from_the_spike_computes_its_own_permeability() {
    // Square "spike" with a repolarization: V* is the tail at -65 mV.
    let mut v = vec![-0.065; 50];
    v.extend(vec![0.0; 200]);
    v.extend(vec![-0.065; 300]);
    let auto = TerminalParameters::calyx_p14_corrected_for_spike(2.0, 4, &v, 1e-6, 500);
    let reference = TerminalParameters::calyx_p14_study_e(2.0, 0);
    let v_star = voltage_at_peak_current(&v, 1e-6, 500, &reference);
    let manual = TerminalParameters::calyx_p14_corrected(
        2.0,
        4,
        permeability_for_peak_current(CALYX_P14_PEAK_CURRENT_A, v_star, &reference),
    );
    assert_eq!(auto, manual);
}
