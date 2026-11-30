use neurogenesis_atomic_core::mdh2::Mdh2;
use std::{
    error::Error,
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};
fn main() -> Result<(), Box<dyn Error>> {
    let folder = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "output/mdh2_assays".into());
    let root = Path::new(&folder);
    fs::create_dir_all(root)?;
    let m = Mdh2::default();
    let mut csv = BufWriter::new(File::create(root.join("assays.csv"))?);
    writeln!(
        csv,
        "ph,H,NAD,Mal,OAA,NADH,turnover,k1,km1,k2,km2,k3,km3,k4,km4,reference_turnover"
    )?;
    for ph in [6.5, 7.0, 7.5, 8.0, 8.5, 9.0] {
        let h = 1000.0 * 10.0_f64.powf(-ph);
        for p in [
            [1.0, 5.0, 0.0, 0.0],
            [0.0, 0.0, 0.05, 0.3],
            [1.0, 1.0, 0.05, 0.3],
            [2.0, 2.0, 0.1, 0.3],
            [5.8, 5.0, 0.0003, 0.8],
            [0.0; 4],
        ] {
            let rate = m.turnover(p, h)?;
            let k = m.elementary(h)?;
            write!(csv, "{ph},{h:.17e}")?;
            for v in p
                .into_iter()
                .chain([rate])
                .chain(k)
                .chain([m.reference_turnover()?])
            {
                write!(csv, ",{v:.17e}")?;
            }
            writeln!(csv)?;
        }
    }
    csv.flush()?;
    Ok(())
}
