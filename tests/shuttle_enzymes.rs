use neurogenesis_atomic_core::constants::thermal_voltage_v;
use neurogenesis_atomic_core::{
    bioenergetics::{Bioenergetics, FuelKinetics, FuelPools, ProtonBuffer},
    chemistry::{Reaction, Species, Term},
    coupled::{
        CoupledNeuron, CoupledParameters, Geometry, InitialConditions, HH_SQUID_TEMPERATURE_K,
    },
    metabolism::{MolarPools, PumpKinetics},
    mitochondrial_transport::MitochondrialTransport,
    redox_shuttles::NadPool,
    regeneration::AdenylateKinase,
    shuttle_enzymes::{Intermediates, ShuttleEnzymes, STOICHIOMETRY},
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
fn model() -> ShuttleEnzymes {
    let mut m = ShuttleEnzymes::default();
    m.redox.cytosol = NadPool {
        nad: 0.5 * V,
        nadh: 0.5 * V,
    };
    m
}
fn cell(b: Bioenergetics, m: ShuttleEnzymes) -> CoupledNeuron {
    CoupledNeuron::new_with_enzymes(
        demand(),
        geometry(),
        initial(),
        AdenylateKinase::default(),
        0.0,
        b,
        MitochondrialTransport::default(),
        m,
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
fn all_eight_reactions_balance_exact_atoms_isotopes_and_charge() {
    let form: [[i32; 6]; 5] = [
        [4, 2, 0, 5, 0, -2],
        [4, 4, 0, 5, 0, -2],
        [4, 6, 1, 4, 0, -1],
        [5, 8, 1, 4, 0, -1],
        [5, 4, 0, 5, 0, -2],
    ];
    let mut formulas = Vec::new();
    for _ in 0..2 {
        formulas.extend(form);
    }
    formulas.extend([
        [3, 5, 0, 6, 1, -2],
        [3, 7, 0, 6, 1, -2],
        [21, 26, 7, 14, 2, -1],
        [21, 27, 7, 14, 2, -2],
        [21, 26, 7, 14, 2, -1],
        [21, 27, 7, 14, 2, -2],
        [0, 1, 0, 0, 0, 1],
        [0, 1, 0, 0, 0, 1],
        [0, 1, 0, 0, 0, 1],
        [59, 90, 0, 4, 0, 0],
        [59, 92, 0, 4, 0, 0],
    ]);
    // Extra columns NADc,NADHc,NADm,NADHm,Hc,Hm,Hims,Q,QH2.
    let extras: [[i32; 9]; 8] = [
        [1, -1, 0, 0, -1, 0, 0, 0, 0],
        [0; 9],
        [0, 0, -1, 1, 0, 1, 0, 0, 0],
        [0; 9],
        [0, 0, 0, 0, 0, 1, -1, 0, 0],
        [0; 9],
        [1, -1, 0, 0, -1, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, -1, 1],
    ];
    for i in 0..8 {
        let coefficients: Vec<i32> = STOICHIOMETRY[i].into_iter().chain(extras[i]).collect();
        let mut left = Vec::new();
        let mut right = Vec::new();
        for (j, (f, c)) in formulas.iter().zip(coefficients).enumerate() {
            if c == 0 {
                continue;
            }
            let atoms: Vec<_> = [
                (6, 6, f[0]),
                (1, 0, f[1]),
                (7, 7, f[2]),
                (8, 8, f[3]),
                (15, 16, f[4]),
            ]
            .into_iter()
            .filter(|x| x.2 > 0)
            .map(|(z, n, k)| (z, n, k as u64))
            .collect();
            let term = Term {
                species: Species::new(&format!("s{j}"), &atoms, f[5]).unwrap(),
                coefficient: c.unsigned_abs(),
            };
            if c < 0 {
                left.push(term);
            } else {
                right.push(term);
            }
        }
        Reaction::new(left, right).unwrap();
    }
}
#[test]
fn closed_cycles_cancel_intermediates_but_open_steps_store_material() {
    let m = model();
    let mut e = [1e-20; 8];
    let p = m.initial.after(e).unwrap();
    assert_eq!(p, m.initial);
    e = [0.0; 8];
    e[0] = 1e-20;
    let p = m.initial.after(e).unwrap();
    near(p.cytosol[1] - m.initial.cytosol[1], 1e-20, 1e-30);
    assert!(m
        .initial
        .after([1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        .is_err());
}
#[test]
fn enzyme_amount_and_turnover_scale_capacity_and_invalid_or_double_cycles_are_rejected() {
    let m = model();
    let c = cell(isolated(), m);
    let s = c.snapshot();
    let tr = MitochondrialTransport::default();
    let rates = m
        .rates(
            m.initial,
            s.shuttles.unwrap(),
            s.pools,
            s.transport.unwrap().matrix.as_molar(),
            [V, tr.matrix_volume_m3],
            1e-4,
            0.0,
        )
        .unwrap();
    let mut doubled = m;
    doubled.proteins[0].amount_mol *= 2.0;
    let r = doubled
        .rates(
            m.initial,
            s.shuttles.unwrap(),
            s.pools,
            s.transport.unwrap().matrix.as_molar(),
            [V, tr.matrix_volume_m3],
            1e-4,
            0.0,
        )
        .unwrap();
    near(r[0], 2.0 * rates[0], 1e-29);
    let mut invalid = m;
    invalid.redox.mas_max_mol_s = 1.0;
    assert!(invalid.validate().is_err());
    invalid = m;
    invalid.proteins[0].equilibrium_ratio = 0.0;
    assert!(invalid.validate().is_err());
    invalid = m;
    invalid.proteins[1].turnover_per_s = f64::NAN;
    assert!(invalid.validate().is_err());
}
#[test]
fn mdh1_obeys_equilibrium_and_reverses_at_changed_substrate_ratio() {
    let mut m = model();
    m.redox.cytosol = NadPool { nad: V, nadh: V };
    m.proteins[0].equilibrium_ratio = 2.0;
    m.initial.cytosol[0] = V;
    m.initial.cytosol[1] = 2.0 * V;
    let s = cell(isolated(), m).snapshot();
    let mat = s.transport.unwrap().matrix.as_molar();
    let r = m
        .rates(
            m.initial,
            s.shuttles.unwrap(),
            s.pools,
            mat,
            [V, 2e-16],
            1e-4,
            0.0,
        )
        .unwrap();
    near(r[0], 0.0, 1e-28);
    let mut p = m.initial;
    p.cytosol[1] *= 2.0;
    assert!(
        m.rates(p, s.shuttles.unwrap(), s.pools, mat, [V, 2e-16], 1e-4, 0.0)
            .unwrap()[0]
            < 0.0
    );
}
#[test]
fn no_intermediates_means_no_shuttle_despite_available_nadh_and_enzymes() {
    let mut m = model();
    m.initial = Intermediates {
        cytosol: [0.0; 5],
        matrix: [0.0; 5],
        dhap_mol: 0.0,
        glycerol3p_mol: 0.0,
    };
    let mut c = cell(isolated(), m);
    run(&mut c, 10000);
    let s = c.snapshot();
    assert_eq!(s.enzymes.unwrap().extents_mol, [0.0; 8]);
    assert_eq!(s.metabolic_extents_mol[2], 0.0);
    assert_eq!(s.mitochondria.unwrap().atp_mol, 0.0);
}
#[test]
fn mdh2_block_accumulates_malate_and_cuts_respiration_atp_pump_and_voltage_response() {
    let m = model();
    let mut blocked = m;
    blocked.proteins[2].amount_mol = 0.0;
    let mut a = cell(isolated(), m);
    let mut b = cell(isolated(), blocked);
    let mut dv = 0.0_f64;
    for _ in 0..40000 {
        a.step(1e-5, 0.0).unwrap();
        b.step(1e-5, 0.0).unwrap();
        dv = dv.max((a.snapshot().membrane.voltage_v - b.snapshot().membrane.voltage_v).abs());
    }
    let s = a.snapshot();
    let off = b.snapshot();
    assert!(s.enzymes.unwrap().extents_mol[2] > 0.0 && s.mitochondria.unwrap().atp_mol > 0.0);
    assert_eq!(off.enzymes.unwrap().extents_mol[2], 0.0);
    assert_eq!(off.metabolic_extents_mol[2], 0.0);
    assert!(off.enzymes.unwrap().pools.matrix[1] > 0.0);
    assert!(s.cycles_mol > off.cycles_mol && dv > 1e-4);
    assert!(s.enzymes.unwrap().extents_mol[..6].iter().all(|v| *v > 0.0));
    assert!(s.enzymes.unwrap().extents_mol[0] > m.initial.cytosol[0]);
}
#[test]
fn ogc_block_prevents_malate_from_reaching_mitochondrial_mdh2() {
    let mut m = model();
    m.proteins[1].amount_mol = 0.0;
    let mut c = cell(isolated(), m);
    run(&mut c, 10000);
    let s = c.snapshot();
    let e = s.enzymes.unwrap();
    assert!(e.pools.cytosol[1] > 0.0);
    assert_eq!(e.pools.matrix[1], 0.0);
    assert_eq!(e.extents_mol[2], 0.0);
    assert_eq!(s.mitochondria.unwrap().atp_mol, 0.0);
}
#[test]
fn got2_block_limits_transfer_to_initial_matrix_oxoglutarate_reserve() {
    let mut m = model();
    m.proteins[3].amount_mol = 0.0;
    let mut c = cell(isolated(), m);
    run(&mut c, 20000);
    let s = c.snapshot();
    let e = s.enzymes.unwrap();
    assert_eq!(e.extents_mol[3], 0.0);
    assert!(e.extents_mol[1] <= m.initial.matrix[4] + 1e-28);
    assert!(s.metabolic_extents_mol[2] <= m.initial.matrix[4] + 1e-28);
}
#[test]
fn gpd2_block_stores_glycerol_phosphate_but_cannot_feed_q_respiration() {
    let mut m = model();
    for protein in m.proteins.iter_mut().take(6) {
        protein.amount_mol = 0.0;
    }
    m.proteins[6].amount_mol = 3e-17;
    m.proteins[7].amount_mol = 3e-17;
    let mut off = m;
    off.proteins[7].amount_mol = 0.0;
    let mut a = cell(isolated(), m);
    let mut b = cell(isolated(), off);
    run(&mut a, 20000);
    run(&mut b, 20000);
    let s = a.snapshot();
    let no = b.snapshot();
    assert!(s.shuttles.unwrap().quinol_oxidation_extent_mol > 0.0);
    assert_eq!(no.shuttles.unwrap().quinol_oxidation_extent_mol, 0.0);
    assert!(no.enzymes.unwrap().pools.glycerol3p_mol > 0.0);
    assert!(no.enzymes.unwrap().extents_mol[6] <= m.initial.dhap_mol + 1e-28);
}
#[test]
fn each_zero_protein_has_zero_rate_even_when_its_substrates_exist() {
    let mut m = model();
    m.initial.cytosol = [V; 5];
    m.initial.matrix = [2e-16; 5];
    m.initial.glycerol3p_mol = V;
    m.proteins[6].amount_mol = 3e-17;
    m.proteins[7].amount_mol = 3e-17;
    let s = cell(isolated(), m).snapshot();
    for i in 0..8 {
        let mut b = m;
        b.proteins[i].amount_mol = 0.0;
        let r = b
            .rates(
                b.initial,
                s.shuttles.unwrap(),
                s.pools,
                s.transport.unwrap().matrix.as_molar(),
                [V, 2e-16],
                1e-4,
                0.1,
            )
            .unwrap();
        assert_eq!(r[i], 0.0);
    }
}
#[test]
fn reducing_pairs_include_malate_and_glycerol_phosphate_and_charge_balances() {
    let m = model();
    let mut c = cell(fuel(), m);
    run(&mut c, 10000);
    let s = c.snapshot();
    let r = s.shuttles.unwrap();
    let p = s.enzymes.unwrap().pools;
    let [g, t, n, f, l] = s.metabolic_extents_mol;
    let pairs = r.cytosol.nadh
        + r.matrix.nadh
        + s.fuels.fadh2
        + r.quinol_mol
        + p.cytosol[1]
        + p.matrix[1]
        + p.glycerol3p_mol;
    let start = m.redox.cytosol.nadh
        + m.redox.matrix.nadh
        + m.redox.quinol_mol
        + m.initial.cytosol[1]
        + m.initial.matrix[1]
        + m.initial.glycerol3p_mol;
    near(
        pairs - start,
        2.0 * g + 5.0 * t - n - f - l - r.quinol_oxidation_extent_mol,
        1e-28,
    );
    assert!(c.charge_balance_residual_c().abs() < 1e-21);
}
#[test]
fn half_step_converges_for_intermediates_redox_atp_psi_and_spiking_voltage() {
    let mut a = cell(fuel(), model());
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
        a.snapshot().enzymes.unwrap().pools.cytosol[1],
        b.snapshot().enzymes.unwrap().pools.cytosol[1],
        1e-22,
    );
    near(
        a.snapshot().mitochondria.unwrap().psi_v,
        b.snapshot().mitochondria.unwrap().psi_v,
        1e-6,
    );
}
#[test]
fn unresolvable_enzyme_step_rolls_back_intermediates_redox_and_membrane() {
    let mut m = model();
    m.proteins[0].turnover_per_s = 1e100;
    let mut c = cell(isolated(), m);
    let before = c.snapshot();
    assert!(c.step(1e-5, 0.0).is_err());
    let s = c.snapshot();
    assert_eq!(s.time_s, 0.0);
    assert_eq!(s.pools, before.pools);
    assert_eq!(s.enzymes.unwrap().pools, before.enzymes.unwrap().pools);
    assert_eq!(
        s.shuttles.unwrap().cytosol,
        before.shuttles.unwrap().cytosol
    );
    assert_eq!(s.membrane, before.membrane);
}
