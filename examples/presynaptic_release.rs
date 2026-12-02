//! Registered v0.23 study: Ca2+-driven transmitter release in a terminal driven
//! by the program's Hodgkin-Huxley spike. Writes one CSV per arm (every step)
//! and a metadata CSV with every parameter, for the independent validator.
use neurogenesis_atomic_core::{
    membrane::{HodgkinHuxley, Parameters},
    presynaptic::{MobileBuffer, PresynapticTerminal, TerminalParameters},
};
use std::{
    error::Error,
    fs::{create_dir_all, File},
    io::{BufWriter, Write},
    path::Path,
};

const DURATION_S: f64 = 0.060;
const PULSES_S: [f64; 2] = [0.005, 0.025];
const PULSE_WIDTH_S: f64 = 0.001;
const PULSE_A_M2: f64 = 0.2;
const REST_V: f64 = -0.065;
const REFERENCE_CELSIUS: f64 = 6.3;

struct Arm {
    name: &'static str,
    ca_out: f64,
    extra: Option<MobileBuffer>,
    clamp: bool,
    dt_s: f64,
}

fn run(root: &Path, arm: &Arm, celsius: f64, meta: &mut impl Write) -> Result<(), Box<dyn Error>> {
    let mut p = TerminalParameters::reference(arm.ca_out);
    if celsius != REFERENCE_CELSIUS {
        p.temperature_k = celsius + 273.15;
    }
    if let Some(b) = arm.extra {
        p.mobile_buffers.push(b);
    }
    p.clamp_residual = arm.clamp;
    let mut neuron = if celsius == REFERENCE_CELSIUS {
        HodgkinHuxley::new(Parameters::default(), REST_V)?
    } else {
        HodgkinHuxley::with_temperature(Parameters::default(), REST_V, celsius)?
    };
    let mut terminal = PresynapticTerminal::new(p.clone(), REST_V)?;
    let steps = (DURATION_S / arm.dt_s).round() as u64;
    let mut out = BufWriter::new(File::create(root.join(format!("{}.csv", arm.name)))?);
    writeln!(
        out,
        "time_s,v,m,ca_res,ca_sensor,x0,x1,x2,x3,x4,x5,empty,released,entered,extruded,i_single,release_rate"
    )?;
    let write = |t: f64, v: f64, term: &PresynapticTerminal, out: &mut BufWriter<File>| {
        let r = term.report();
        let x = term.sensor_states();
        writeln!(
            out,
            "{t:.17e},{v:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
            r.open_probability.sqrt(), r.residual_ca_mol_m3, r.sensor_ca_mol_m3,
            x[0], x[1], x[2], x[3], x[4], x[5], term.empty_sites(), r.released_sites,
            r.entered_mol, r.extruded_mol, r.single_channel_a, r.release_rate_s
        )
    };
    write(0.0, REST_V, &terminal, &mut out)?;
    let mut failure = String::from("none");
    for k in 0..steps {
        let t0 = k as f64 * arm.dt_s;
        let stim = if PULSES_S
            .iter()
            .any(|s| t0 + 1e-12 >= *s && t0 + 1e-12 < s + PULSE_WIDTH_S)
        {
            PULSE_A_M2
        } else {
            0.0
        };
        let v0 = neuron.state().voltage_v;
        if let Err(e) = neuron.step(arm.dt_s, stim) {
            failure = e.to_string();
            break;
        }
        let v1 = neuron.state().voltage_v;
        if let Err(e) = terminal.step(arm.dt_s, v0, v1) {
            failure = e.to_string();
            break;
        }
        write((k + 1) as f64 * arm.dt_s, v1, &terminal, &mut out)?;
    }
    let buffers: Vec<String> = p
        .mobile_buffers
        .iter()
        .map(|b| format!("{}:{}:{}", b.total_mol_m3, b.kon_m3_mol_s, b.koff_s))
        .collect();
    writeln!(
        meta,
        "{},{},{:e},{},{},{:e},{:e},{:e},{},{},{:e},{:e},{},{:e},{:e},{},{},{},{},{},{},{},{},{},{},{},{}",
        arm.name,
        celsius,
        arm.dt_s,
        steps,
        p.temperature_k,
        p.ca_out_mol_m3,
        p.ca_rest_mol_m3,
        p.channel_permeability_m3_s,
        p.cluster_channels,
        p.bouton_channels,
        p.coupling_distance_m,
        p.ca_diffusion_m2_s,
        buffers.join("|"),
        p.bouton_volume_m3,
        p.fixed_binding_ratio,
        p.extrusion_s,
        p.refill_s,
        p.sensor.kon_m3_mol_s,
        p.sensor.koff_s,
        p.sensor.b,
        p.sensor.f,
        p.sensor.l_plus_s,
        u8::from(p.clamp_residual),
        PULSES_S.map(|x| x.to_string()).join("|"),
        PULSE_WIDTH_S,
        PULSE_A_M2,
        failure
    )?;
    println!("{}: failure={failure}", arm.name);
    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = std::env::args().collect();
    let usage = "usage: presynaptic_release <output-dir> [--celsius T]";
    let root = Path::new(args.get(1).ok_or(usage)?);
    let celsius = match args.get(2).map(String::as_str) {
        None => REFERENCE_CELSIUS,
        Some("--celsius") => args.get(3).ok_or(usage)?.parse()?,
        Some(_) => return Err(usage.into()),
    };
    create_dir_all(root)?;
    let dt = 1e-6;
    let arms = [
        Arm {
            name: "ca050",
            ca_out: 0.5,
            extra: None,
            clamp: false,
            dt_s: dt,
        },
        Arm {
            name: "ca075",
            ca_out: 0.75,
            extra: None,
            clamp: false,
            dt_s: dt,
        },
        Arm {
            name: "ca100",
            ca_out: 1.0,
            extra: None,
            clamp: false,
            dt_s: dt,
        },
        Arm {
            name: "ca150",
            ca_out: 1.5,
            extra: None,
            clamp: false,
            dt_s: dt,
        },
        Arm {
            name: "ca200",
            ca_out: 2.0,
            extra: None,
            clamp: false,
            dt_s: dt,
        },
        Arm {
            name: "egta10",
            ca_out: 2.0,
            extra: Some(MobileBuffer::egta(10.0)),
            clamp: false,
            dt_s: dt,
        },
        Arm {
            name: "bapta10",
            ca_out: 2.0,
            extra: Some(MobileBuffer::bapta(10.0)),
            clamp: false,
            dt_s: dt,
        },
        Arm {
            name: "clamp100",
            ca_out: 1.0,
            extra: None,
            clamp: true,
            dt_s: dt,
        },
        Arm {
            name: "ca100_half",
            ca_out: 1.0,
            extra: None,
            clamp: false,
            dt_s: dt / 2.0,
        },
    ];
    let mut meta = BufWriter::new(File::create(root.join("metadata.csv"))?);
    writeln!(
        meta,
        "scenario,neuron_celsius,dt_s,steps,temperature_k,ca_out,ca_rest,p_channel,cluster_channels,bouton_channels,coupling_m,diffusion_m2_s,buffers,volume_m3,fixed_ratio,extrusion_s,refill_s,kon,koff,b,f,l_plus,clamp,pulses_s,pulse_width_s,pulse_a_m2,failure"
    )?;
    for arm in &arms {
        run(root, arm, celsius, &mut meta)?;
    }
    Ok(())
}
