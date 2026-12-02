//! Registered v0.25 study F: one factor at a time from the study E calyx set.
//! Factors: corrected single-channel current (0.35 pA at the time of maximal
//! Ca2+ current), ATP 0.27 mM with 10 mM EGTA, and a 3 x 6 channel grid with
//! 35 nm spacing and the sensor 19 nm outside the cluster (Nakamura et al. 2015).
use neurogenesis_atomic_core::{
    membrane::{HodgkinHuxley, Parameters},
    presynaptic::{
        calcium_gate_rates, ghk_single_channel_a, grid_distances_m, MobileBuffer,
        PresynapticTerminal, TerminalParameters, FARADAY,
    },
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
const TARGET_PEAK_A: f64 = -0.35e-12;

fn voltage_trace(dt: f64) -> Result<Vec<f64>, Box<dyn Error>> {
    let mut neuron = HodgkinHuxley::with_temperature(Parameters::default(), REST_V, CELSIUS)?;
    let steps = (DURATION_S / dt).round() as usize;
    let mut v = vec![REST_V];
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

/// Voltage at the maximal mean-field cluster Ca2+ current of the first spike,
/// integrating m with the same linear-voltage RK4 used by the terminal.
fn voltage_at_peak_current(v: &[f64], dt: f64, p: &TerminalParameters) -> f64 {
    let (a, b) = calcium_gate_rates(v[0]);
    let mut m = a / (a + b);
    let dm = |m: f64, v: f64| {
        let (a, b) = calcium_gate_rates(v);
        a * (1.0 - m) - b * m
    };
    let end = (PULSES_S[1] / dt).round() as usize;
    let (mut best, mut v_best) = (0.0f64, v[0]);
    for k in 0..end {
        let (v0, v1) = (v[k], v[k + 1]);
        let vm = 0.5 * (v0 + v1);
        let k1 = dm(m, v0);
        let k2 = dm(m + dt / 2.0 * k1, vm);
        let k3 = dm(m + dt / 2.0 * k2, vm);
        let k4 = dm(m + dt * k3, v1);
        m += dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        let i = -ghk_single_channel_a(
            p.channel_permeability_m3_s,
            v1,
            p.ca_rest_mol_m3,
            p.ca_out_mol_m3,
            p.temperature_k,
        ) * m
            * m;
        if i > best {
            best = i;
            v_best = v1;
        }
    }
    v_best
}

struct Arm {
    name: &'static str,
    ca_out: f64,
    buffer: Option<MobileBuffer>,
    atp_egta: bool,
    current: bool,
    geometry: bool,
    half: bool,
}

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = std::env::args().collect();
    let usage = "usage: presynaptic_factors <output-dir> [seeds] [traced]";
    let root = Path::new(args.get(1).ok_or(usage)?);
    let seeds: u64 = args.get(2).map_or(Ok(200), |s| s.parse())?;
    let traced: u64 = args.get(3).map_or(Ok(3), |s| s.parse())?;
    create_dir_all(root)?;
    let dt = 1e-6;
    let (v_full, v_half) = (voltage_trace(dt)?, voltage_trace(dt / 2.0)?);
    let reference = TerminalParameters::calyx_p14(2.0, 0);
    let v_star = voltage_at_peak_current(&v_full, dt, &reference);
    let unit = ghk_single_channel_a(
        1.0,
        v_star,
        reference.ca_rest_mol_m3,
        2.0,
        reference.temperature_k,
    );
    let corrected_p = TARGET_PEAK_A / unit;
    let grid = grid_distances_m(3, 6, 35e-9, 2, 19e-9)?;
    let egta = Some(MobileBuffer::egta(10.0));
    let arm = |name, ca_out, buffer, atp_egta, current, geometry, half| Arm {
        name,
        ca_out,
        buffer,
        atp_egta,
        current,
        geometry,
        half,
    };
    let arms = [
        arm("base_ctl", 2.0, None, false, false, false, false),
        arm("base_egta", 2.0, egta, false, false, false, false),
        arm("cur_ctl", 2.0, None, false, true, false, false),
        arm("cur_egta", 2.0, egta, false, true, false, false),
        arm("atp_egta", 2.0, egta, true, false, false, false),
        arm("geo_ctl", 2.0, None, false, false, true, false),
        arm("geo_egta", 2.0, egta, false, false, true, false),
        arm("all_ctl", 2.0, None, false, true, true, false),
        arm("all_egta", 2.0, egta, true, true, true, false),
        arm(
            "all_bapta",
            2.0,
            Some(MobileBuffer::bapta(10.0)),
            false,
            true,
            true,
            false,
        ),
        arm("all_ca050", 0.5, None, false, true, true, false),
        arm("all_ca075", 0.75, None, false, true, true, false),
        arm("all_ca100", 1.0, None, false, true, true, false),
        arm("all_ctl_half", 2.0, None, false, true, true, true),
    ];
    let mut meta = BufWriter::new(File::create(root.join("metadata.csv"))?);
    writeln!(meta, "arm,neuron_celsius,dt_s,seeds,traced,v_star,temperature_k,ca_out,ca_rest,p_channel,cluster_channels,bouton_channels,coupling_m,distances,diffusion_m2_s,buffers,volume_m3,fixed_ratio,extrusion_s,refill_s,kon,koff,b,f,l_plus,clamp,stochastic,pulses_s")?;
    let mut summary = BufWriter::new(File::create(root.join("summary.csv"))?);
    writeln!(summary, "arm,seed,Q1,Q2,peak_sensor,peak_open,failure")?;
    for a in &arms {
        let (v, step) = if a.half {
            (&v_half, dt / 2.0)
        } else {
            (&v_full, dt)
        };
        let mut base = TerminalParameters::calyx_p14(a.ca_out, 0);
        if a.atp_egta {
            base.mobile_buffers[0].total_mol_m3 = 0.27;
        }
        if let Some(b) = a.buffer {
            base.mobile_buffers.push(b);
        }
        if a.current {
            base.channel_permeability_m3_s = corrected_p;
        }
        if a.geometry {
            base.cluster_distances_m = Some(grid.clone());
        }
        let p = &base;
        let buffers: Vec<String> = p
            .mobile_buffers
            .iter()
            .map(|b| format!("{}:{}:{}", b.total_mol_m3, b.kon_m3_mol_s, b.koff_s))
            .collect();
        let distances = p.cluster_distances_m.as_ref().map_or(String::new(), |d| {
            d.iter()
                .map(|x| format!("{x:e}"))
                .collect::<Vec<_>>()
                .join("|")
        });
        writeln!(
            meta,
            "{},{},{:e},{},{},{:e},{},{:e},{:e},{:e},{},{},{:e},{},{:e},{},{:e},{},{:e},{},{},{},{},{},{},{},1,{}",
            a.name, CELSIUS, step, seeds, traced.min(seeds), v_star, p.temperature_k, p.ca_out_mol_m3,
            p.ca_rest_mol_m3, p.channel_permeability_m3_s, p.cluster_channels, p.bouton_channels,
            p.coupling_distance_m, distances, p.ca_diffusion_m2_s, buffers.join("|"), p.bouton_volume_m3,
            p.fixed_binding_ratio, p.extrusion_s, p.refill_s, p.sensor.kon_m3_mol_s, p.sensor.koff_s,
            p.sensor.b, p.sensor.f, p.sensor.l_plus_s, u8::from(p.clamp_residual),
            PULSES_S.map(|x| x.to_string()).join("|")
        )?;
        for seed in 0..seeds {
            let mut p = base.clone();
            p.stochastic_seed = Some(seed);
            let keep = seed < traced;
            let path = root.join(format!("{}_s{seed}.csv", a.name));
            let o = run(&p, v, step, keep.then_some(path.as_path()))?;
            writeln!(
                summary,
                "{},{seed},{:.17e},{:.17e},{:.17e},{},{}",
                a.name, o.0, o.1, o.2, o.3, o.4
            )?;
        }
        println!("{}: {seeds} runs", a.name);
    }
    println!(
        "v_star = {v_star:e} V, corrected permeability = {corrected_p:e} m3/s (F = {FARADAY:e})"
    );
    Ok(())
}

type Outcome = (f64, f64, f64, f64, String);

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
            writeln!(f, "time_s,v,m,ca_res,ca_sensor,x0,x1,x2,x3,x4,x5,empty,released,entered,extruded,open")?;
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
                "{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{}",
                k as f64 * dt, v[k], r.open_probability.sqrt(), r.residual_ca_mol_m3, r.sensor_ca_mol_m3,
                x[0], x[1], x[2], x[3], x[4], x[5], t.empty_sites(), r.released_sites,
                r.entered_mol, r.extruded_mol, t.open_cluster_channels()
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
    Ok((r2 - r1, end - r2, peak_sensor, peak_open, failure))
}
