use neurogenesis_atomic_core::constants::thermal_voltage_v;
use neurogenesis_atomic_core::{
    bioenergetics::{Bioenergetics, FuelKinetics, FuelPools, ProtonBuffer},
    coupled::FARADAY_C_MOL,
    coupled::{
        CoupledNeuron, CoupledParameters, Geometry, InitialConditions, HH_SQUID_TEMPERATURE_K,
    },
    metabolism::{MolarPools, PumpKinetics},
    mitochondrial_transport::MitochondrialTransport,
    redox_shuttles::{NadPool, RedoxShuttles},
    regeneration::AdenylateKinase,
};
const V: f64 = 1e-15;
fn geometry() -> Geometry {
    Geometry {
        area_m2: 1e-9,
        inside_volume_m3: V,
        outside_volume_m3: V,
    }
}
fn initial() -> InitialConditions {
    let thermal = thermal_voltage_v(HH_SQUID_TEMPERATURE_K);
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
fn metabolism() -> Bioenergetics {
    Bioenergetics {
        initial: FuelPools {
            glucose: V,
            oxygen: 0.2 * V,
            nad: V,
            fad: 0.2 * V,
            ..FuelPools::default()
        },
        kinetics: FuelKinetics {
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
    }
}
fn demand() -> CoupledParameters {
    CoupledParameters {
        pump: PumpKinetics {
            maximum_mol_m2_s: 1e-6,
            atp_half_mol_m3: 0.001,
            ..PumpKinetics::default()
        },
        ..CoupledParameters::default()
    }
}
fn fuel() -> Bioenergetics {
    let mut b = metabolism();
    b.initial.nad = 0.0;
    b.kinetics.nad_atp_yield = 0.0;
    b.kinetics.fad_atp_yield = 0.0;
    b
}
fn isolated() -> Bioenergetics {
    let mut b = fuel();
    b.initial.glucose = 0.0;
    b
}
fn redox() -> RedoxShuttles {
    RedoxShuttles {
        cytosol: NadPool {
            nad: 0.5 * V,
            nadh: 0.5 * V,
        },
        ..RedoxShuttles::default()
    }
}
fn cell(b: Bioenergetics, r: RedoxShuttles) -> CoupledNeuron {
    CoupledNeuron::new_with_shuttles(
        demand(),
        geometry(),
        initial(),
        AdenylateKinase::default(),
        0.0,
        b,
        MitochondrialTransport::default(),
        r,
    )
    .unwrap()
}
fn run(c: &mut CoupledNeuron, n: usize) {
    for _ in 0..n {
        c.step(1e-5, 0.0).unwrap();
    }
}
fn near(a: f64, b: f64, t: f64) {
    assert!((a - b).abs() < t, "{a:e} != {b:e}");
}
#[test]
fn separate_nad_pools_conserve_molecules_and_quinone_tracks_two_electron_pairs() {
    let r = redox();
    let (f, s) = r
        .after(
            fuel().initial,
            [1e-18, 1e-18, 1e-18, 0.0, 0.0],
            [1e-18, 1e-18, 5e-19],
        )
        .unwrap();
    near(
        s.cytosol.nad + s.cytosol.nadh,
        r.cytosol.nad + r.cytosol.nadh,
        1e-29,
    );
    near(
        s.matrix.nad + s.matrix.nadh,
        r.matrix.nad + r.matrix.nadh,
        1e-29,
    );
    near(
        s.quinone_mol + s.quinol_mol,
        r.quinone_mol + r.quinol_mol,
        1e-29,
    );
    near(f.nadh, s.cytosol.nadh + s.matrix.nadh, 1e-29);
    near(
        s.cytosol.nadh + s.matrix.nadh + s.quinol_mol
            - r.cytosol.nadh
            - r.matrix.nadh
            - r.quinol_mol,
        2e-18 + 4e-18 - 1e-18 - 5e-19,
        1e-29,
    );
    assert!(r.after(fuel().initial, [0.0; 5], [0.0, 1.0, 0.0]).is_err());
}
#[test]
fn mas_reverses_and_obeys_redox_proton_and_voltage_equilibrium() {
    let r = RedoxShuttles {
        cytosol: NadPool { nad: V, nadh: V },
        matrix: NadPool {
            nad: 2e-16,
            nadh: 2e-16,
        },
        ..redox()
    };
    let (_, s) = r.after(fuel().initial, [0.0; 5], [0.0; 3]).unwrap();
    let p = initial().pools;
    let m = MitochondrialTransport::default().initial.as_molar();
    let rate = |psi| r.rates(s, p, m, [V, 2e-16], 1e-4, psi, 0.0, 1.0).unwrap()[0];
    near(rate(0.0), 0.0, 1e-29);
    assert!(rate(0.1) > 0.0 && rate(-0.1) < 0.0);
    let mut s2 = s;
    s2.matrix.nadh *= 2.0;
    let psi = 8.31446261815324 * HH_SQUID_TEMPERATURE_K / FARADAY_C_MOL * 2.0_f64.ln();
    near(
        r.rates(s2, p, m, [V, 2e-16], 1e-4, psi, 0.0, 1.0).unwrap()[0],
        0.0,
        1e-28,
    );
}
#[test]
fn glycerol_requires_cytosolic_nadh_protons_and_finite_quinone() {
    let r = RedoxShuttles {
        glycerol_max_mol_s: 3e-15,
        ..redox()
    };
    let (_, s) = r.after(fuel().initial, [0.0; 5], [0.0; 3]).unwrap();
    let p = initial().pools;
    let m = MitochondrialTransport::default().initial.as_molar();
    let a = r.rates(s, p, m, [V, 2e-16], 1e-4, 0.0, 0.0, 1.0).unwrap();
    assert!(a[1] > 0.0);
    assert_eq!(a[2], 0.0);
    let mut no_q = s;
    no_q.quinone_mol = 0.0;
    assert_eq!(
        r.rates(no_q, p, m, [V, 2e-16], 1e-4, 0.0, V, 1.0).unwrap()[1],
        0.0
    );
    let no_h = MolarPools { protons: 0.0, ..p };
    assert_eq!(
        r.rates(s, no_h, m, [V, 2e-16], 1e-4, 0.0, V, 1.0).unwrap()[1],
        0.0
    );
}
#[test]
fn rejects_hidden_legacy_nad_and_invalid_shuttle_inputs() {
    assert!(CoupledNeuron::new_with_shuttles(
        demand(),
        geometry(),
        initial(),
        AdenylateKinase::default(),
        0.0,
        metabolism(),
        MitochondrialTransport::default(),
        redox()
    )
    .is_err());
    assert!(RedoxShuttles {
        mas_max_mol_s: f64::NAN,
        ..redox()
    }
    .validate()
    .is_err());
    assert!(RedoxShuttles {
        matrix: NadPool {
            nad: -1.0,
            nadh: 0.0
        },
        ..redox()
    }
    .validate()
    .is_err());
}
#[test]
fn isolated_cytosolic_nadh_needs_shuttle_to_respire_sustain_pump_and_change_voltage() {
    let r = redox();
    let mut a = cell(isolated(), r);
    let mut b = cell(
        isolated(),
        RedoxShuttles {
            mas_max_mol_s: 0.0,
            ..r
        },
    );
    let mut dv = 0.0_f64;
    for _ in 0..20000 {
        a.step(1e-5, 0.0).unwrap();
        b.step(1e-5, 0.0).unwrap();
        dv = dv.max((a.snapshot().membrane.voltage_v - b.snapshot().membrane.voltage_v).abs());
    }
    let on = a.snapshot();
    let off = b.snapshot();
    assert!(on.shuttles.unwrap().mas_extent_mol > 0.0 && on.metabolic_extents_mol[2] > 0.0);
    assert!(on.mitochondria.unwrap().atp_mol > 0.0 && on.cycles_mol > off.cycles_mol);
    assert_eq!(off.metabolic_extents_mol[2], 0.0);
    assert_eq!(off.mitochondria.unwrap().atp_mol, 0.0);
    assert!(dv > 1e-4);
}
#[test]
fn glycerol_feeds_q_respiration_without_generating_matrix_nadh_or_extra_fadh2() {
    let r = RedoxShuttles {
        mas_max_mol_s: 0.0,
        glycerol_max_mol_s: 3e-15,
        ..redox()
    };
    let mut c = cell(isolated(), r);
    run(&mut c, 20000);
    let s = c.snapshot();
    let q = s.shuttles.unwrap();
    assert!(
        q.glycerol_extent_mol > 0.0
            && q.quinol_oxidation_extent_mol > 0.0
            && s.mitochondria.unwrap().atp_mol > 0.0
    );
    assert_eq!(s.metabolic_extents_mol[2], 0.0);
    assert_eq!(q.matrix.nadh, 0.0);
    assert_eq!(s.fuels.fadh2, 0.0);
    near(
        r.cytosol.nadh - q.cytosol.nadh,
        q.glycerol_extent_mol,
        1e-28,
    );
    near(
        isolated().initial.oxygen - s.fuels.oxygen,
        0.5 * q.quinol_oxidation_extent_mol,
        1e-28,
    );
}
#[test]
fn shuttles_recycle_cytosolic_nad_and_allow_glycolysis_beyond_initial_nad_reserve() {
    let r = RedoxShuttles {
        cytosol: NadPool {
            nad: 0.05 * V,
            nadh: 0.0,
        },
        ..redox()
    };
    let mut a = cell(fuel(), r);
    let mut b = cell(
        fuel(),
        RedoxShuttles {
            mas_max_mol_s: 0.0,
            ..r
        },
    );
    run(&mut a, 20000);
    run(&mut b, 20000);
    assert!(a.snapshot().metabolic_extents_mol[0] > b.snapshot().metabolic_extents_mol[0]);
    assert!(b.snapshot().metabolic_extents_mol[0] <= r.cytosol.nad / 2.0 + 1e-29);
    assert!(a.snapshot().shuttles.unwrap().mas_extent_mol > 0.0);
}
#[test]
fn anoxia_and_q_oxidation_block_leave_only_finite_redox_storage() {
    let r = RedoxShuttles {
        mas_max_mol_s: 0.0,
        glycerol_max_mol_s: 3e-15,
        ..redox()
    };
    let mut bio = isolated();
    bio.initial.oxygen = 0.0;
    let mut a = cell(bio, r);
    let mut b = cell(
        isolated(),
        RedoxShuttles {
            quinol_oxidation_max_mol_s: 0.0,
            ..r
        },
    );
    run(&mut a, 20000);
    run(&mut b, 20000);
    for c in [a, b] {
        let s = c.snapshot();
        let q = s.shuttles.unwrap();
        assert_eq!(q.quinol_oxidation_extent_mol, 0.0);
        assert_eq!(s.mitochondria.unwrap().atp_mol, 0.0);
        assert!(q.glycerol_extent_mol <= r.quinone_mol + 1e-29);
    }
}
#[test]
fn both_shuttles_conserve_three_proton_pools_and_reducing_equivalents() {
    let r = RedoxShuttles {
        glycerol_max_mol_s: 3e-15,
        ..redox()
    };
    let bio = fuel();
    let tr = MitochondrialTransport::default();
    let mut c = cell(bio, r);
    run(&mut c, 10000);
    let s = c.snapshot();
    let z = s.shuttles.unwrap();
    let ims = s.mitochondria.unwrap();
    let m = s.transport.unwrap();
    let [g, t, n, f, l] = s.metabolic_extents_mol;
    assert!(z.mas_extent_mol > 0.0 && z.glycerol_extent_mol > 0.0);
    near(
        z.cytosol.nadh + z.matrix.nadh + s.fuels.fadh2 + z.quinol_mol
            - r.cytosol.nadh
            - r.matrix.nadh
            - bio.initial.fadh2
            - r.quinol_mol,
        2.0 * g + 5.0 * t - n - f - l - z.quinol_oxidation_extent_mol,
        1e-28,
    );
    let h0 = initial().pools.protons
        + bio
            .buffer
            .initial_bound_mol(initial().pools.protons, V)
            .unwrap()
        + tr.initial.protons
        + tr.matrix_buffer
            .initial_bound_mol(tr.initial.protons, tr.matrix_volume_m3)
            .unwrap()
        + tr.mitochondria.initial_protons_mol
        + tr.mitochondria
            .buffer
            .initial_bound_mol(
                tr.mitochondria.initial_protons_mol,
                tr.mitochondria.intermembrane_volume_m3,
            )
            .unwrap();
    let h = s.pools.protons
        + s.buffer_bound_protons_mol
        + m.matrix.protons
        + m.matrix_bound_protons_mol
        + ims.protons_mol
        + ims.bound_protons_mol;
    near(
        h - h0,
        s.cycles_mol + 2.0 * g + 2.0 * t - n - l - ims.atp_mol - z.glycerol_extent_mol,
        1e-28,
    );
    let raw = 10.0 * n + 6.0 * f + 6.0 * z.quinol_oxidation_extent_mol
        - tr.mitochondria.protons_per_atp * ims.atp_mol
        - ims.leak_extent_mol
        - z.mas_extent_mol;
    near(ims.transferred_charge_mol, raw - m.ant_extent_mol, 1e-29);
    near(
        ims.transferred_protons_mol,
        raw - 2.0 * m.phosphate_extent_mol,
        1e-29,
    );
    assert!(c.charge_balance_residual_c().abs() < 1e-21);
}
#[test]
fn half_step_converges_for_redox_atp_psi_and_spiking_voltage() {
    let mut a = cell(fuel(), redox());
    let mut b = a.clone();
    let mut dv = 0.0_f64;
    for i in 0..5000 {
        let input = if (500..600).contains(&i) { 0.2 } else { 0.0 };
        a.step(1e-5, input).unwrap();
        b.step(5e-6, input).unwrap();
        b.step(5e-6, input).unwrap();
        dv = dv.max((a.snapshot().membrane.voltage_v - b.snapshot().membrane.voltage_v).abs());
    }
    assert!(dv < 1e-5);
    near(a.snapshot().pools.atp, b.snapshot().pools.atp, 1e-22);
    near(
        a.snapshot().shuttles.unwrap().cytosol.nadh,
        b.snapshot().shuttles.unwrap().cytosol.nadh,
        1e-22,
    );
    near(
        a.snapshot().mitochondria.unwrap().psi_v,
        b.snapshot().mitochondria.unwrap().psi_v,
        1e-6,
    );
}
#[test]
fn unresolvable_shuttle_step_rolls_back_all_inventories_and_voltage() {
    let mut c = cell(
        isolated(),
        RedoxShuttles {
            mas_max_mol_s: 1e100,
            ..redox()
        },
    );
    let before = c.snapshot();
    assert!(c.step(1e-5, 0.0).is_err());
    let after = c.snapshot();
    assert_eq!(after.pools, before.pools);
    assert_eq!(after.fuels, before.fuels);
    assert_eq!(
        after.shuttles.unwrap().cytosol,
        before.shuttles.unwrap().cytosol
    );
    assert_eq!(
        after.transport.unwrap().matrix,
        before.transport.unwrap().matrix
    );
    assert_eq!(after.membrane, before.membrane);
    assert_eq!(after.time_s, 0.0);
}
#[test]
fn reverse_mas_transfers_reducing_equivalents_back_without_crossing_nad_molecules() {
    let mut tr = MitochondrialTransport::default();
    tr.mitochondria.synthase_max_mol_s = 0.0;
    tr.mitochondria.leak_mol_s_v = 0.0;
    let r = RedoxShuttles {
        cytosol: NadPool { nad: V, nadh: 0.0 },
        matrix: NadPool {
            nad: 0.0,
            nadh: 2e-16,
        },
        ..redox()
    };
    let mut bio = isolated();
    bio.kinetics = FuelKinetics {
        nad_atp_yield: 0.0,
        fad_atp_yield: 0.0,
        ..FuelKinetics::default()
    };
    let mut p = demand();
    p.pump.maximum_mol_m2_s = 0.0;
    let mut c = CoupledNeuron::new_with_shuttles(
        p,
        geometry(),
        initial(),
        AdenylateKinase::default(),
        0.0,
        bio,
        tr,
        r,
    )
    .unwrap();
    run(&mut c, 5000);
    let s = c.snapshot().shuttles.unwrap();
    assert!(s.mas_extent_mol < 0.0 && s.cytosol.nadh > 0.0);
    near(s.cytosol.nad + s.cytosol.nadh, V, 1e-28);
    near(s.matrix.nad + s.matrix.nadh, 2e-16, 1e-28);
}
