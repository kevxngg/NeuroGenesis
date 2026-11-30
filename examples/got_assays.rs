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
        .unwrap_or_else(|| "output/got_assays".into());
    let root = Path::new(&folder);
    fs::create_dir_all(root)?;
    let mut profile = BufWriter::new(File::create(root.join("profile.csv"))?);
    writeln!(profile, "enzyme,ka,kb,kp,kq,forward,reverse")?;
    for (name, g) in [("GOT1", Got::human_got1()), ("GOT2", Got::human_got2())] {
        writeln!(
            profile,
            "{name},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
            g.ka, g.kb, g.kp, g.kq, g.forward_per_s, g.reverse_per_s
        )?;
    }
    profile.flush()?;
    let mut csv = BufWriter::new(File::create(root.join("assays.csv"))?);
    writeln!(csv, "assay,enzyme,substrate,A,B,P,Q,turnover")?;
    for (assay, name, g, kind, cosubstrate) in [
        ("got1_aspartate", "GOT1", Got::human_got1(), 0, 0.25),
        ("got1_glutamate", "GOT1", Got::human_got1(), 1, 0.2),
        ("got2_aspartate", "GOT2", Got::human_got2(), 0, 20.0),
        (
            "got2_glutamate_prediction",
            "GOT2",
            Got::human_got2(),
            1,
            0.01,
        ),
        (
            "got1_alternative_assay_prediction",
            "GOT1",
            Got::human_got1(),
            0,
            20.0,
        ),
    ] {
        for substrate in [0.0, 0.05, 0.1, 0.2, 0.4, 0.8, 1.0, 2.0, 3.0, 5.0, 8.0, 10.0] {
            let pools = if kind == 0 {
                [substrate, cosubstrate, 0.0, 0.0]
            } else {
                [0.0, 0.0, cosubstrate, substrate]
            };
            writeln!(
                csv,
                "{assay},{name},{substrate:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
                pools[0],
                pools[1],
                pools[2],
                pools[3],
                g.turnover(pools)?
            )?;
        }
    }
    csv.flush()?;
    Ok(())
}
