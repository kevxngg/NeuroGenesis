use neurogenesis_atomic_core::postsynaptic::{
    convolve_release, decay_tau_80_20, mg_block_jahr_stevens, AmpaRates, CalciumShell,
    GlutamateTransient, NmdaRates, Receptors, AMPA_STATES, NMDA_STATES, POSTSYNAPTIC_TEMPERATURE_K,
};

#[test]
fn working_temperature_is_explicit_25_celsius() {
    assert!((POSTSYNAPTIC_TEMPERATURE_K - 298.15).abs() < 1e-12);
}

#[test]
fn sourced_rates_in_si_units() {
    let a = AmpaRates::postlethwaite_2007_25c();
    // Kufel & Wojcik 2018, Table 1: kb 1e7 /M/s = 1e4 m3/mol/s.
    assert_eq!(
        (
            a.binding_m3_mol_s,
            a.unbinding_s,
            a.opening_s,
            a.closing_s,
            a.desensitization_s,
            a.recovery_s
        ),
        (1e4, 8e3, 20e3, 10e3, 4e3, 15.0)
    );
    let n = NmdaRates::vargas_caballero_robinson_34c();
    assert_eq!((n.bind1_m3_mol_s, n.bind2_m3_mol_s), (2e4, 1e4));
    let cooled = n.at_celsius(25.0, 2.0);
    let f = 2.0f64.powf(-0.9);
    assert!((cooled.opening_s - 93.0 * f).abs() < 1e-9);
    assert!((cooled.bind1_m3_mol_s - 2e4 * f).abs() < 1e-6);
    let g = GlutamateTransient::kufel_wojcik_2018();
    assert_eq!((g.peak_mol_m3, g.decay_rate_s), (0.748, 2471.0));
    assert_eq!(g.concentration_mol_m3(-1e-6), 0.0);
    assert!((g.concentration_mol_m3(1e-3) - 0.748 * (-2.471f64).exp()).abs() < 1e-15);
}

#[test]
fn receptors_rest_closed_and_conserve_occupancy() {
    let mut r = Receptors::new(
        AmpaRates::postlethwaite_2007_25c(),
        NmdaRates::vargas_caballero_robinson_34c().at_celsius(25.0, 2.0),
    );
    assert_eq!(r.ampa_open_weight(), 0.0);
    assert_eq!(r.nmda_open(), 0.0);
    let g = GlutamateTransient::kufel_wojcik_2018();
    for k in 0..2_000 {
        r.step(1e-6, k as f64 * 1e-6, &g).unwrap();
        assert!((r.ampa().iter().sum::<f64>() - 1.0).abs() < 1e-12);
        assert!((r.nmda().iter().sum::<f64>() - 1.0).abs() < 1e-12);
        assert!(r.ampa().iter().chain(r.nmda().iter()).all(|x| *x >= -1e-15));
    }
    assert!(r.ampa_open_weight() > 0.0 && r.nmda_open() > 0.0);
    assert_eq!(r.ampa().len(), AMPA_STATES);
    assert_eq!(r.nmda().len(), NMDA_STATES);
    assert!(r.step(0.0, 0.0, &g).is_err());
}

#[test]
fn constant_glutamate_reaches_the_analytic_equilibrium() {
    // Saturating constant glutamate: AMPA equilibrium solved from detailed
    // balance of the loop-free scheme (C binding chain, O_i and D_i side states).
    let a = AmpaRates::postlethwaite_2007_25c();
    let g = GlutamateTransient {
        peak_mol_m3: 1.0,
        decay_rate_s: 0.0,
    };
    let mut r = Receptors::new(a, NmdaRates::vargas_caballero_robinson_34c());
    for k in 0..300_000 {
        r.step(1e-5, k as f64 * 1e-5, &g).unwrap();
    }
    let mut c = [1.0f64; 5];
    for i in 0..4 {
        c[i + 1] = c[i] * (4 - i) as f64 * a.binding_m3_mol_s / ((i + 1) as f64 * a.unbinding_s);
    }
    let mut w = c.to_vec();
    for &ci in &c[1..] {
        w.push(ci * a.opening_s / a.closing_s);
    }
    for &ci in &c[1..] {
        w.push(ci * a.desensitization_s / a.recovery_s);
    }
    let sum: f64 = w.iter().sum();
    for (i, x) in r.ampa().iter().enumerate() {
        assert!(
            (x - w[i] / sum).abs() < 1e-6,
            "state {i}: {x} vs {}",
            w[i] / sum
        );
    }
}

#[test]
fn jahr_stevens_block() {
    assert_eq!(mg_block_jahr_stevens(-0.07, 0.0), 1.0);
    let b = mg_block_jahr_stevens(-0.07, 1.0);
    let expected = 1.0 / (1.0 + 1.0 / 3.57 * (0.062f64 * 70.0).exp());
    assert!((b - expected).abs() < 1e-15);
    assert!(mg_block_jahr_stevens(0.04, 1.0) > 0.8);
}

#[test]
fn convolution_places_each_release_increment_at_its_step() {
    let released = [0.0, 0.0, 0.5, 0.75, 0.75];
    let kernel = [1.0, 0.5, 0.25];
    let out = convolve_release(&released, &kernel, 10.0).unwrap();
    // increments 0, 0, 0.5, 0.25, 0 (at steps 2 and 3), times 10 sites
    assert_eq!(out, vec![0.0, 0.0, 5.0, 5.0, 2.5]);
    assert!(convolve_release(&released, &[], 1.0).is_err());
}

#[test]
fn fit_recovers_a_known_exponential() {
    let dt = 1e-6;
    let t: Vec<f64> = (0..5_000).map(|k| k as f64 * dt).collect();
    let i: Vec<f64> = t
        .iter()
        .map(|&s| {
            if s < 1e-4 {
                -s / 1e-4
            } else {
                -(-(s - 1e-4) / 7.5e-4).exp()
            }
        })
        .collect();
    let tau = decay_tau_80_20(&i, dt).unwrap();
    assert!((tau - 7.5e-4).abs() < 1e-9, "{tau}");
    assert!(decay_tau_80_20(&[0.0; 10], dt).is_none());
}

#[test]
fn calcium_shell_integrates_inward_current_and_relaxes() {
    let s = CalciumShell::mntb_soma_hypothesis();
    let mut ca = s.rest_mol_m3;
    // 1 pA of Ca2+ current for 1 ms raises free Ca2+ by q / (2 F V (1 + kappa)).
    let mut x = ca;
    for _ in 0..1_000 {
        x = s.step(x, -1e-12, 1e-6).unwrap();
    }
    let rise = 1e-12 * 1e-3 / (2.0 * 96485.33212 * s.volume_m3 * (1.0 + s.binding_ratio));
    assert!(
        ((x - ca) - rise).abs() / rise < 0.02,
        "{} vs {rise}",
        x - ca
    );
    for _ in 0..1_000_000 {
        x = s.step(x, 0.0, 1e-6).unwrap();
    }
    ca = s.rest_mol_m3;
    assert!((x - ca).abs() < 1e-3 * rise);
}
