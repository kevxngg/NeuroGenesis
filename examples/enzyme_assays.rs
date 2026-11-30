use neurogenesis_atomic_core::enzyme_calibration::EnzymeCalibration;
use std::{
    error::Error,
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};
fn main() -> Result<(), Box<dyn Error>> {
    let folder = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "output/enzyme_assays".into());
    let root = Path::new(&folder);
    fs::create_dir_all(root)?;
    let c = EnzymeCalibration::human_liver();
    c.validate()?;
    let mut metadata = BufWriter::new(File::create(root.join("profile.csv"))?);
    writeln!(
        metadata,
        "enzyme,ka,kb,kp,kq,kia,kib,kip,kiq,ratio,h_ref,forward_turnover,reactive_fraction"
    )?;
    for (name, p, turnover, fraction) in [
        ("MDH1", c.mdh1, 100.0, 1.0),
        (
            "GPD1",
            c.gpd1,
            c.gpd1_forward_turnover_per_s,
            c.dhap_reactive_fraction,
        ),
    ] {
        writeln!(metadata,"{name},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{turnover:.17e},{fraction:.17e}",
            p.ka,p.kb,p.kp,p.kq,p.kia,p.kib,p.kip,p.kiq,p.reverse_forward_capacity_ratio,p.reference_h_mol_m3)?;
    }
    let mut csv = BufWriter::new(File::create(root.join("assays.csv"))?);
    writeln!(csv, "assay,substrate,A,B,P,Q,H,rate")?;
    for b in [0.005, 0.010, 0.015] {
        for a in [0.001, 0.002, 0.003, 0.005, 0.008] {
            let h = c.mdh1.reference_h_mol_m3;
            let rate = 102.0 * c.mdh1.fraction([a, b, 0.5, 0.5], h)?;
            writeln!(
                csv,
                "mdh1_table_iv,{b:.17e},{a:.17e},{b:.17e},5e-1,5e-1,{h:.17e},{rate:.17e}"
            )?;
        }
    }
    let doses = [
        0.0001, 0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.0, 2.0, 4.0,
    ];
    for dose in doses {
        let h = c.mdh1.reference_h_mol_m3;
        let rate = 102.0 * c.mdh1.fraction([0.2, dose, 0.0, 0.0], h)?;
        writeln!(
            csv,
            "mdh1_oaa,{dose:.17e},2e-1,{dose:.17e},0,0,{h:.17e},{rate:.17e}"
        )?;
        let h = c.gpd1.reference_h_mol_m3;
        let b = c.dhap_reactive_fraction * dose;
        let rate = c.gpd1_forward_turnover_per_s * c.gpd1.fraction([0.2, b, 0.0, 0.0], h)?;
        writeln!(
            csv,
            "gpd1_forward,{dose:.17e},2e-1,{b:.17e},0,0,{h:.17e},{rate:.17e}"
        )?;
        if dose <= 0.8 {
            let rate = c.gpd1_forward_turnover_per_s * c.gpd1.fraction([0.0, 0.0, dose, 2.0], h)?;
            writeln!(
                csv,
                "gpd1_reverse,{dose:.17e},0,0,{dose:.17e},2,{h:.17e},{rate:.17e}"
            )?;
        }
        let rate = c.gpd1_forward_turnover_per_s * c.gpd1.fraction([0.0, 0.0, 0.8, dose], h)?;
        writeln!(
            csv,
            "gpd1_nad_scan,{dose:.17e},0,0,8e-1,{dose:.17e},{h:.17e},{rate:.17e}"
        )?;
    }
    metadata.flush()?;
    csv.flush()?;
    println!(
        "Partial literature assay profile and actual Rust dose responses saved in {}",
        root.display()
    );
    Ok(())
}
