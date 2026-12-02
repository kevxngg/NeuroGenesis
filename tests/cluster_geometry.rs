use neurogenesis_atomic_core::presynaptic::{
    grid_distances_m, PresynapticTerminal, TerminalParameters,
};

#[test]
fn grid_distances_follow_the_geometry() {
    // 3 rows x 6 columns, 35 nm apart, sensor 19 nm outside column 2 of row 0.
    let d = grid_distances_m(3, 6, 35e-9, 2, 19e-9).unwrap();
    assert_eq!(d.len(), 18);
    let min = d.iter().cloned().fold(f64::MAX, f64::min);
    assert!((min - 19e-9).abs() < 1e-21);
    let far = ((3.0f64 * 35e-9).powi(2) + (19e-9f64 + 70e-9).powi(2)).sqrt();
    let max = d.iter().cloned().fold(0.0, f64::max);
    assert!((max - far).abs() < 1e-21);
    assert!(grid_distances_m(3, 6, 35e-9, 6, 19e-9).is_err());
}

#[test]
fn equal_distances_reproduce_the_single_distance_cluster() {
    let base = TerminalParameters::reference(2.0);
    let mut per = base.clone();
    per.cluster_distances_m = Some(vec![base.coupling_distance_m; 3]);
    let mut a = PresynapticTerminal::new(base, -0.065).unwrap();
    let mut b = PresynapticTerminal::new(per, -0.065).unwrap();
    for i in 0..3000 {
        let v = if (500..1200).contains(&i) {
            0.0
        } else {
            -0.065
        };
        a.step(1e-6, v, v).unwrap();
        b.step(1e-6, v, v).unwrap();
    }
    let (ra, rb) = (a.report(), b.report());
    assert!((ra.released_sites - rb.released_sites).abs() <= 1e-12 * ra.released_sites);
}

#[test]
fn farther_channels_contribute_less_calcium() {
    let mut near = TerminalParameters::reference(2.0);
    near.cluster_distances_m = Some(vec![20e-9, 20e-9, 20e-9]);
    let mut far = near.clone();
    far.cluster_distances_m = Some(vec![20e-9, 60e-9, 100e-9]);
    let n = PresynapticTerminal::new(near, 0.0).unwrap();
    let f = PresynapticTerminal::new(far, 0.0).unwrap();
    assert!(f.sensor_calcium_mol_m3() < n.sensor_calcium_mol_m3());
}

#[test]
fn distances_must_match_the_cluster() {
    let mut p = TerminalParameters::reference(2.0);
    p.cluster_distances_m = Some(vec![20e-9; 2]);
    assert!(PresynapticTerminal::new(p.clone(), -0.065).is_err());
    p.cluster_distances_m = Some(vec![20e-9, 0.0, 20e-9]);
    assert!(PresynapticTerminal::new(p, -0.065).is_err());
}
