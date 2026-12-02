//! Registered v0.24 study E: calyx P14 terminal with stochastic cluster
//! channels, driven by the HH spike at 24 deg C. Writes a per-seed summary of
//! every run, full traces for the first seeds of each arm and for the
//! mean-field arms, and a metadata CSV, for the independent validator.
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
const CELSIUS: f64 = 24.0;

struct Arm {
    name: &'static str,
    ca_out: f64,
    extra: Option<MobileBuffer>,
    clamp: bool,
    stochastic: bool,
    half: bool,
}

fn voltage_trace(dt: f64) -> Result<Vec<f64>, Box<dyn Error>> {
    let mut neuron = HodgkinHuxley::with_temperature(Parameters::default(), REST_V, CELSIUS)?;
    let steps = (DURATION_S / dt).round() as usize;
    let mut v = Vec::with_capacity(steps + 1);
    v.push(REST_V);
    for k in 0..steps {
        let t0 = k as f64 * dt;
        let on = PULSES_S
            .iter()
            .any(|s| t0 + 1e-12 >= *s && t0 + 1e-12 < s + PULSE_WIDTH_S);
        neuron.step(dt, if on { PULSE_A_M2 } else { 0.0 })?;
        v.push(neuron.state().voltage_v);
    }
    Ok(v)
}

struct Outcome {
    q1: f64,
    q2: f64,
    peak_sensor: f64,
    peak_open: f64,
    failure: String,
}

fn run(
    p: &TerminalParameters,
    v: &[f64],
    dt: f64,
    trace: Option<&Path>,
) -> Result<Outcome, Box<dyn Error>> {
    let mut t = PresynapticTerminal::new(p.clone(), v[0])?;
    let mut out = match trace {
        Some(path) => {
            let mut f = BufWriter::new(File::create(path)?);
            writeln!(f, "time_s,v,m,ca_res,ca_sensor,x0,x1,x2,x3,x4,x5,empty,released,entered,extruded,i_single,release_rate,open")?;
            Some(f)
        }
        None => None,
    };
    let mut write = |k: usize, t: &PresynapticTerminal| -> std::io::Result<()> {
        if let Some(f) = out.as_mut() {
            let r = t.report();
            let x = t.sensor_states();
            writeln!(
                f,
                "{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{}",
                k as f64 * dt, v[k], r.open_probability.sqrt(), r.residual_ca_mol_m3, r.sensor_ca_mol_m3,
                x[0], x[1], x[2], x[3], x[4], x[5], t.empty_sites(), r.released_sites,
                r.entered_mol, r.extruded_mol, r.single_channel_a, r.release_rate_s,
                t.open_cluster_channels()
            )?;
        }
        Ok(())
    };
    write(0, &t)?;
    let (i1, i2) = (
        (PULSES_S[0] / dt).round() as usize,
        (PULSES_S[1] / dt).round() as usize,
    );
    let (mut r1, mut r2, mut peak_sensor, mut peak_open) = (0.0, 0.0, 0.0f64, 0.0f64);
    let mut failure = String::from("none");
    for k in 0..v.len() - 1 {
        if let Err(e) = t.step(dt, v[k], v[k + 1]) {
            failure = e.to_string();
            break;
        }
        write(k + 1, &t)?;
        let r = t.report();
        if k + 1 == i1 {
            r1 = r.released_sites;
        }
        if k + 1 == i2 {
            r2 = r.released_sites;
        }
        if (i1..i2).contains(&(k + 1)) {
            peak_sensor = peak_sensor.max(r.sensor_ca_mol_m3);
            peak_open = peak_open.max(t.open_cluster_channels());
        }
    }
    let end = t.report().released_sites;
    Ok(Outcome {
        q1: r2 - r1,
        q2: end - r2,
        peak_sensor,
        peak_open,
        failure,
    })
}

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = std::env::args().collect();
    let usage = "usage: presynaptic_stochastic <output-dir> [seeds] [traced]";
    let root = Path::new(args.get(1).ok_or(usage)?);
    let seeds: u64 = args.get(2).map_or(Ok(200), |s| s.parse())?;
    let traced: u64 = args.get(3).map_or(Ok(3), |s| s.parse())?;
    create_dir_all(root)?;
    let dt = 1e-6;
    let (v_full, v_half) = (voltage_trace(dt)?, voltage_trace(dt / 2.0)?);
    let arm = |name, ca_out, extra, clamp, stochastic, half| Arm {
        name,
        ca_out,
        extra,
        clamp,
        stochastic,
        half,
    };
    let arms = [
        arm("ca050", 0.5, None, false, true, false),
        arm("ca075", 0.75, None, false, true, false),
        arm("ca100", 1.0, None, false, true, false),
        arm("ca150", 1.5, None, false, true, false),
        arm("ca200", 2.0, None, false, true, false),
        arm(
            "egta10",
            2.0,
            Some(MobileBuffer::egta(10.0)),
            false,
            true,
            false,
        ),
        arm(
            "bapta10",
            2.0,
            Some(MobileBuffer::bapta(10.0)),
            false,
            true,
            false,
        ),
        arm("clamp100", 1.0, None, true, true, false),
        arm("ca200_half", 2.0, None, false, true, true),
        arm("mf_ca200", 2.0, None, false, false, false),
        arm(
            "mf_egta10",
            2.0,
            Some(MobileBuffer::egta(10.0)),
            false,
            false,
            false,
        ),
        arm("mf_ca200_half", 2.0, None, false, false, true),
    ];
    let mut meta = BufWriter::new(File::create(root.join("metadata.csv"))?);
    writeln!(meta, "arm,neuron_celsius,dt_s,seeds,traced,temperature_k,ca_out,ca_rest,p_channel,cluster_channels,bouton_channels,coupling_m,diffusion_m2_s,buffers,volume_m3,fixed_ratio,extrusion_s,refill_s,kon,koff,b,f,l_plus,clamp,stochastic,pulses_s,pulse_width_s,pulse_a_m2")?;
    let mut summary = BufWriter::new(File::create(root.join("summary.csv"))?);
    writeln!(summary, "arm,seed,Q1,Q2,peak_sensor,peak_open,failure")?;
    for a in &arms {
        let (v, step) = if a.half {
            (&v_half, dt / 2.0)
        } else {
            (&v_full, dt)
        };
        let n = if a.stochastic { seeds } else { 1 };
        let mut base = TerminalParameters::calyx_p14_study_e(a.ca_out, 0);
        if let Some(b) = a.extra {
            base.mobile_buffers.push(b);
        }
        base.clamp_residual = a.clamp;
        if !a.stochastic {
            base.stochastic_seed = None;
        }
        let buffers: Vec<String> = base
            .mobile_buffers
            .iter()
            .map(|b| format!("{}:{}:{}", b.total_mol_m3, b.kon_m3_mol_s, b.koff_s))
            .collect();
        let p = &base;
        writeln!(
            meta,
            "{},{},{:e},{},{},{},{:e},{:e},{:e},{},{},{:e},{:e},{},{:e},{},{:e},{},{},{},{},{},{},{},{},{},{},{}",
            a.name, CELSIUS, step, n, if a.stochastic { traced.min(n) } else { 1 },
            p.temperature_k, p.ca_out_mol_m3, p.ca_rest_mol_m3, p.channel_permeability_m3_s,
            p.cluster_channels, p.bouton_channels, p.coupling_distance_m, p.ca_diffusion_m2_s,
            buffers.join("|"), p.bouton_volume_m3, p.fixed_binding_ratio, p.extrusion_s,
            p.refill_s, p.sensor.kon_m3_mol_s, p.sensor.koff_s, p.sensor.b, p.sensor.f,
            p.sensor.l_plus_s, u8::from(p.clamp_residual), u8::from(a.stochastic),
            PULSES_S.map(|x| x.to_string()).join("|"), PULSE_WIDTH_S, PULSE_A_M2
        )?;
        for seed in 0..n {
            let mut p = base.clone();
            if a.stochastic {
                p.stochastic_seed = Some(seed);
            }
            let path = root.join(format!("{}_s{seed}.csv", a.name));
            let keep = !a.stochastic || seed < traced;
            let o = run(&p, v, step, keep.then_some(path.as_path()))?;
            writeln!(
                summary,
                "{},{seed},{:.17e},{:.17e},{:.17e},{},{}",
                a.name, o.q1, o.q2, o.peak_sensor, o.peak_open, o.failure
            )?;
        }
        println!("{}: {n} runs", a.name);
    }
    Ok(())
}
