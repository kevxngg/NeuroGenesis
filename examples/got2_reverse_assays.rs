use neurogenesis_atomic_core::got::Got;
use std::{
    error::Error,
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};
fn main() -> Result<(), Box<dyn Error>> {
    let folder = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "output/got2_reverse_assays".into());
    let root = Path::new(&folder);
    fs::create_dir_all(root)?;
    let mut csv = BufWriter::new(File::create(root.join("assays.csv"))?);
    writeln!(csv,"oaa_km_hypothesis,ka,kb,kp,kq,forward,reverse,glutamate,oaa,reverse_turnover,reverse_capacity_conditional,forward_turnover")?;
    for kp in [0.001, 0.01, 0.1] {
        let g = Got::human_got2().with_reverse_glutamate_assay(8.91, 0.2, kp)?;
        let capacity = g.reverse_per_s * 0.2 / (kp + 0.2);
        for q in [0.781, 1.5625, 3.125, 6.25, 8.91, 12.5, 25.0, 50.0] {
            let reverse = -g.turnover([0.0, 0.0, 0.2, q])?;
            let forward = g.turnover([0.41, 20.0, 0.0, 0.0])?;
            writeln!(csv,"{kp:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{q:.17e},2.00000000000000011e-1,{reverse:.17e},{capacity:.17e},{forward:.17e}",g.ka,g.kb,g.kp,g.kq,g.forward_per_s,g.reverse_per_s)?;
        }
    }
    csv.flush()?;
    Ok(())
}
