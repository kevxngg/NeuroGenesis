use neurogenesis_atomic_core::presynaptic::{
    calcium_gate_rates, PresynapticTerminal, SplitMix64, TerminalParameters,
};

#[test]
fn splitmix64_matches_the_reference_sequence() {
    // Reference values of SplitMix64 (Vigna) for seed 0.
    let mut r = SplitMix64::new(0);
    assert_eq!(r.next_u64(), 0xE220_A839_7B1D_CDAF);
    assert_eq!(r.next_u64(), 0x6E78_9E6A_A1B9_65F4);
    let u = SplitMix64::new(7).next_f64();
    assert!((0.0..1.0).contains(&u));
}

fn stochastic(seed: u64, channels: f64) -> TerminalParameters {
    let mut p = TerminalParameters::reference(2.0);
    p.cluster_channels = channels;
    p.stochastic_seed = Some(seed);
    p
}

#[test]
fn open_fraction_at_constant_voltage_matches_m_squared() {
    let v = -0.02;
    let (a, b) = calcium_gate_rates(v);
    let m = a / (a + b);
    let mut t = PresynapticTerminal::new(stochastic(11, 200.0), v).unwrap();
    let (mut open, mut n) = (0.0, 0.0);
    for _ in 0..20_000 {
        t.step(1e-6, v, v).unwrap();
        open += t.open_cluster_channels();
        n += 200.0;
    }
    assert!(
        ((open / n) - m * m).abs() < 0.02,
        "{} vs {}",
        open / n,
        m * m
    );
}

#[test]
fn seeds_are_reproducible_and_distinct() {
    let run = |seed| {
        let mut t = PresynapticTerminal::new(stochastic(seed, 3.0), -0.065).unwrap();
        let mut trace = Vec::new();
        for i in 0..2_000 {
            let v = if (200..800).contains(&i) { 0.0 } else { -0.065 };
            t.step(1e-6, v, v).unwrap();
            trace.push((
                t.open_cluster_channels(),
                t.report().released_sites.to_bits(),
            ));
        }
        trace
    };
    assert_eq!(run(1), run(1));
    assert_ne!(run(1), run(2));
}

#[test]
fn average_over_seeds_follows_the_mean_field_gate() {
    let (steps, seeds) = (1_500, 300u64);
    let mut mean = vec![0.0; steps];
    let mut mf = PresynapticTerminal::new(TerminalParameters::reference(2.0), -0.065).unwrap();
    let mut m2 = vec![0.0; steps];
    for (i, slot) in m2.iter_mut().enumerate() {
        let v = if i >= 300 { 0.0 } else { -0.065 };
        mf.step(1e-6, v, v).unwrap();
        *slot = mf.report().open_probability;
    }
    for seed in 0..seeds {
        let mut t = PresynapticTerminal::new(stochastic(seed, 3.0), -0.065).unwrap();
        for (i, slot) in mean.iter_mut().enumerate() {
            let v = if i >= 300 { 0.0 } else { -0.065 };
            t.step(1e-6, v, v).unwrap();
            *slot += t.open_cluster_channels() / (3.0 * seeds as f64);
        }
    }
    for i in [400, 800, 1_400] {
        assert!(
            (mean[i] - m2[i]).abs() < 0.06,
            "step {i}: {} vs {}",
            mean[i],
            m2[i]
        );
    }
}

#[test]
fn stochastic_mode_needs_a_whole_number_of_channels() {
    assert!(PresynapticTerminal::new(stochastic(1, 2.5), -0.065).is_err());
}

#[test]
fn calyx_p14_set_uses_the_sourced_values() {
    use neurogenesis_atomic_core::presynaptic::{ghk_single_channel_a, FARADAY};
    let p = TerminalParameters::calyx_p14_study_e(2.0, 7);
    // Nakamura et al. 2015, Table S2: 0.15 pA at 0 mV, 18 channels, ATP kon
    // 500 /mM/ms, koff 100 /ms, 0.176 mM; fixed buffer ratio 40; 10 nM basal.
    let i0 = ghk_single_channel_a(p.channel_permeability_m3_s, 0.0, 0.0, 2.0, p.temperature_k);
    assert!((i0 + 0.15e-12).abs() < 1e-18);
    assert_eq!(p.cluster_channels, 18.0);
    assert_eq!(p.stochastic_seed, Some(7));
    let atp = p.mobile_buffers[0];
    assert_eq!(
        (atp.total_mol_m3, atp.kon_m3_mol_s, atp.koff_s),
        (0.176, 5e5, 1e5)
    );
    assert_eq!(p.fixed_binding_ratio, 40.0);
    assert_eq!(p.ca_rest_mol_m3, 1e-5);
    assert!((p.coupling_distance_m - 19e-9).abs() < 1e-21);
    assert!((p.temperature_k - 297.15).abs() < 1e-12);
    let _ = FARADAY;
}
