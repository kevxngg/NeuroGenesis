use neurogenesis_atomic_core::membrane::{HodgkinHuxley, Parameters};

fn spike(mut cell: HodgkinHuxley) -> (f64, f64) {
    let dt = 1e-6;
    let mut v = Vec::new();
    for i in 0..20_000 {
        let stim = if (5_000..6_000).contains(&i) {
            0.2
        } else {
            0.0
        };
        cell.step(dt, stim).unwrap();
        v.push(cell.state().voltage_v);
    }
    let peak = v.iter().cloned().fold(f64::MIN, f64::max);
    let half = -0.065 + (peak + 0.065) / 2.0;
    let above = v.iter().filter(|x| **x >= half).count() as f64 * dt;
    (peak, above)
}

#[test]
fn reference_temperature_is_byte_identical_to_the_default_neuron() {
    let mut a = HodgkinHuxley::new(Parameters::default(), -0.065).unwrap();
    let mut b = HodgkinHuxley::with_temperature(Parameters::default(), -0.065, 6.3).unwrap();
    assert_eq!(b.rate_factor(), 1.0);
    for i in 0..5_000 {
        let stim = if (1_000..2_000).contains(&i) {
            0.2
        } else {
            0.0
        };
        a.step(1e-6, stim).unwrap();
        b.step(1e-6, stim).unwrap();
        assert_eq!(a.state(), b.state());
    }
}

#[test]
fn q10_of_three_scales_all_gating_rates() {
    let cell = HodgkinHuxley::with_temperature(Parameters::default(), -0.065, 24.0).unwrap();
    let expected = 3f64.powf((24.0 - 6.3) / 10.0);
    assert!((cell.rate_factor() - expected).abs() < 1e-12);
}

#[test]
fn warmer_neuron_fires_a_narrower_spike() {
    let (cold_peak, cold_width) = spike(HodgkinHuxley::new(Parameters::default(), -0.065).unwrap());
    let (warm_peak, warm_width) =
        spike(HodgkinHuxley::with_temperature(Parameters::default(), -0.065, 24.0).unwrap());
    assert!(cold_peak > 0.0 && warm_peak > 0.0);
    assert!(
        warm_width < cold_width / 2.0,
        "{warm_width} vs {cold_width}"
    );
}

#[test]
fn temperatures_outside_the_supported_range_are_rejected() {
    for t in [-1.0, 41.0, f64::NAN] {
        assert!(HodgkinHuxley::with_temperature(Parameters::default(), -0.065, t).is_err());
    }
}
