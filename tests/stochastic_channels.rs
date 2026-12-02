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
