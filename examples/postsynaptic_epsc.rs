//! Registered v0.27 study H: evoked EPSC at the rat MNTB soma (-70 mV, 25 deg C)
//! driven by the corrected calyx terminal (16 stochastic channels, seeds 0-199)
//! through 554 independent postsynaptic densities with AMPA and NMDA receptors.
//! Registration: docs/science-superpowers/preregistrations/v0.27-postsynaptic-epsc.md
use neurogenesis_atomic_core::{
    membrane::{HodgkinHuxley, Parameters},
    postsynaptic::{
        convolve_release, decay_tau_80_20, mg_block_jahr_stevens, quantal_response, AmpaRates,
        CalciumShell, GlutamateTransient, NmdaRates, POSTSYNAPTIC_TEMPERATURE_K,
    },
    presynaptic::{PresynapticTerminal, SplitMix64, TerminalParameters},
};
use std::{
    error::Error,
    fs::{create_dir_all, File},
    io::{BufWriter, Write},
    path::Path,
};

const DURATION_S: f64 = 0.030;
const PULSE_S: f64 = 0.002;
const PULSE_WIDTH_S: f64 = 0.001;
const PULSE_A_M2: f64 = 0.2;
const REST_V: f64 = -0.065;
/// Neuron and receptors at the working temperature (25 deg C).
const CELSIUS: f64 = POSTSYNAPTIC_TEMPERATURE_K - 273.15;
const HOLD_V: f64 = -0.070;
const REVERSAL_V: f64 = 0.0;
const SITES: f64 = 554.0;
const QUANTAL_PEAK_A: f64 = -33e-12;
const NMDA_PEAK_A: f64 = -0.4e-9;
const MG_MOL_M3: f64 = 1.0;
const NMDA_Q10: f64 = 2.0;
const AMPA_Q10: f64 = 2.4;
const BOOT_REPS: usize = 200;
const BOOT_WINDOW_S: f64 = 0.008;

fn voltage_trace(dt: f64) -> Result<Vec<f64>, Box<dyn Error>> {
    let mut neuron = HodgkinHuxley::with_temperature(Parameters::default(), REST_V, CELSIUS)?;
    let steps = (DURATION_S / dt).round() as usize;
    let mut v = vec![REST_V];
    for k in 0..steps {
        let t0 = k as f64 * dt;
        let on = t0 + 1e-12 >= PULSE_S && t0 + 1e-12 < PULSE_S + PULSE_WIDTH_S;
        neuron.step(dt, if on { PULSE_A_M2 } else { 0.0 })?;
        v.push(neuron.state().voltage_v);
    }
    Ok(v)
}

/// Terminal configuration: per-seed released traces (or one mean-field trace).
struct Release {
    name: &'static str,
    dt: f64,
    v: Vec<f64>,
    params: TerminalParameters,
    seeds: usize,
    /// Per-seed released traces truncated to the bootstrap window.
    kept: Vec<Vec<f64>>,
    mean: Vec<f64>,
}

fn release(
    root: &Path,
    name: &'static str,
    dt: f64,
    seeds: std::ops::Range<u64>,
    traced: u64,
    stochastic: bool,
    keep: usize,
) -> Result<Release, Box<dyn Error>> {
    let v = voltage_trace(dt)?;
    let mut params = TerminalParameters::calyx_p14_corrected_for_spike(2.0, 0, &v, dt, v.len());
    if !stochastic {
        params.stochastic_seed = None;
    }
    // Streaming sum in seed order (same operation order as summing stored
    // traces), so memory does not grow with the number of seeds.
    let mut sum = vec![0.0; v.len()];
    let mut kept = Vec::new();
    let (first_seed, count) = (seeds.start, seeds.end - seeds.start);
    for seed in seeds {
        let mut p = params.clone();
        if stochastic {
            p.stochastic_seed = Some(seed);
        }
        let path = root.join(format!("{name}_s{seed}.csv"));
        let trace = run(
            &p,
            &v,
            dt,
            (seed - first_seed < traced).then_some(path.as_path()),
        )?;
        for (a, x) in sum.iter_mut().zip(&trace) {
            *a += x;
        }
        if keep > 0 {
            kept.push(trace[..keep].to_vec());
        }
    }
    let n = count as f64;
    let mean = sum.iter().map(|a| a / n).collect();
    Ok(Release {
        name,
        dt,
        v,
        params,
        seeds: count as usize,
        kept,
        mean,
    })
}

fn run(
    p: &TerminalParameters,
    v: &[f64],
    dt: f64,
    trace: Option<&Path>,
) -> Result<Vec<f64>, Box<dyn Error>> {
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
    let mut released = vec![t.report().released_sites];
    for k in 0..v.len() - 1 {
        t.step(dt, v[k], v[k + 1])?;
        write(k + 1, &t)?;
        released.push(t.report().released_sites);
    }
    Ok(released)
}

#[derive(Clone, Copy)]
struct Arm {
    name: &'static str,
    release: usize,
    glutamate: GlutamateTransient,
    ampa: AmpaRates,
    nmda: NmdaRates,
    nmda_on: bool,
    mg_mol_m3: f64,
}

struct Outcome {
    i_ampa: Vec<f64>,
    i_nmda: Vec<f64>,
    ca: Vec<f64>,
}

fn currents(
    arm: &Arm,
    rel: &Release,
    kernels: &(Vec<f64>, Vec<f64>),
    g_ampa: f64,
    g_nmda: f64,
) -> Result<Outcome, Box<dyn Error>> {
    let drive = HOLD_V - REVERSAL_V;
    let a = convolve_release(&rel.mean, &kernels.0, SITES)?;
    let n = convolve_release(&rel.mean, &kernels.1, SITES)?;
    let block = mg_block_jahr_stevens(HOLD_V, arm.mg_mol_m3);
    let i_ampa: Vec<f64> = a.iter().map(|x| g_ampa * x * drive).collect();
    let i_nmda: Vec<f64> = if arm.nmda_on {
        n.iter().map(|x| g_nmda * x * block * drive).collect()
    } else {
        vec![0.0; n.len()]
    };
    let shell = CalciumShell::mntb_soma_hypothesis();
    let mut ca = vec![shell.rest_mol_m3];
    for k in 0..i_ampa.len() - 1 {
        let ica = shell.ampa_ca_fraction * i_ampa[k] + shell.nmda_ca_fraction * i_nmda[k];
        ca.push(shell.step(ca[k], ica, rel.dt)?);
    }
    Ok(Outcome { i_ampa, i_nmda, ca })
}

fn peak(x: &[f64]) -> f64 {
    x.iter().cloned().fold(0.0, f64::min)
}

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = std::env::args().collect();
    let usage = "usage: postsynaptic_epsc <output-dir> [seeds] [traced] [first-seed]";
    let root = Path::new(args.get(1).ok_or(usage)?);
    let seeds: u64 = args.get(2).map_or(Ok(200), |s| s.parse())?;
    let traced: u64 = args.get(3).map_or(Ok(3), |s| s.parse())?;
    let first: u64 = args.get(4).map_or(Ok(0), |s| s.parse())?;
    create_dir_all(root)?;
    let keep = ((PULSE_S + BOOT_WINDOW_S) / 1e-6).round() as usize + 1;
    let releases = [
        release(
            root,
            "stoch",
            1e-6,
            first..first + seeds,
            traced,
            true,
            keep,
        )?,
        release(root, "mean_field", 1e-6, 0..1, 1, false, 0)?,
        release(root, "half", 5e-7, first..first + seeds, 0, true, 0)?,
    ];
    let mut meta = BufWriter::new(File::create(root.join("terminal.csv"))?);
    writeln!(meta, "config,neuron_celsius,dt_s,first_seed,seeds,traced,temperature_k,ca_out,ca_rest,p_channel,cluster_channels,bouton_channels,coupling_m,distances,diffusion_m2_s,buffers,volume_m3,fixed_ratio,extrusion_s,refill_s,kon,koff,b,f,l_plus,clamp,stochastic,pulses_s")?;
    for r in &releases {
        let p = &r.params;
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
            "{},{},{:e},{},{},{},{},{:e},{:e},{:e},{},{},{:e},{},{:e},{},{:e},{},{:e},{},{},{},{},{},{},{},{},{}|{}",
            r.name, CELSIUS, r.dt, if r.name == "mean_field" { 0 } else { first }, r.seeds,
            if r.name == "half" { 0 } else { traced.min(r.seeds as u64) },
            p.temperature_k, p.ca_out_mol_m3, p.ca_rest_mol_m3, p.channel_permeability_m3_s,
            p.cluster_channels, p.bouton_channels, p.coupling_distance_m, distances, p.ca_diffusion_m2_s,
            buffers.join("|"), p.bouton_volume_m3, p.fixed_binding_ratio, p.extrusion_s, p.refill_s,
            p.sensor.kon_m3_mol_s, p.sensor.koff_s, p.sensor.b, p.sensor.f, p.sensor.l_plus_s,
            u8::from(p.clamp_residual), u8::from(p.stochastic_seed.is_some()), PULSE_S, DURATION_S
        )?;
        let mut f = BufWriter::new(File::create(root.join(format!("release_{}.csv", r.name)))?);
        writeln!(f, "time_s,v,mean_released")?;
        for (k, (v, m)) in r.v.iter().zip(&r.mean).enumerate() {
            writeln!(f, "{:.17e},{:.17e},{:.17e}", k as f64 * r.dt, v, m)?;
        }
    }

    let kufel = GlutamateTransient::kufel_wojcik_2018();
    let ampa25 = AmpaRates::postlethwaite_2007_25c();
    let nmda25 = NmdaRates::vargas_caballero_robinson_34c().at_celsius(CELSIUS, NMDA_Q10);
    let arm = |name, release, glutamate, ampa, nmda, nmda_on, mg_mol_m3| Arm {
        name,
        release,
        glutamate,
        ampa,
        nmda,
        nmda_on,
        mg_mol_m3,
    };
    let arms = [
        arm("ampa", 0, kufel, ampa25, nmda25, false, MG_MOL_M3),
        arm("full", 0, kufel, ampa25, nmda25, true, MG_MOL_M3),
        arm("no_mg", 0, kufel, ampa25, nmda25, true, 0.0),
        arm(
            "clements",
            0,
            GlutamateTransient::clements_1992(),
            ampa25,
            nmda25,
            false,
            MG_MOL_M3,
        ),
        arm("mean_field", 1, kufel, ampa25, nmda25, false, MG_MOL_M3),
        arm(
            "warm35",
            0,
            kufel,
            ampa25.at_celsius(35.0, AMPA_Q10),
            NmdaRates::vargas_caballero_robinson_34c().at_celsius(35.0, NMDA_Q10),
            false,
            MG_MOL_M3,
        ),
        arm("half", 2, kufel, ampa25, nmda25, false, MG_MOL_M3),
    ];
    let kernels: Vec<(Vec<f64>, Vec<f64>)> = arms
        .iter()
        .map(|a| {
            let dt = releases[a.release].dt;
            quantal_response(
                a.ampa,
                a.nmda,
                &a.glutamate,
                dt,
                releases[a.release].v.len() - 1,
            )
        })
        .collect::<Result<_, _>>()?;
    // Declared calibrations on the primary configuration.
    let drive = HOLD_V - REVERSAL_V;
    let g_ampa = QUANTAL_PEAK_A / (drive * kernels[0].0.iter().cloned().fold(0.0, f64::max));
    let nmda_evoked = convolve_release(&releases[0].mean, &kernels[2].1, SITES)?;
    let g_nmda = NMDA_PEAK_A / (drive * nmda_evoked.iter().cloned().fold(0.0, f64::max));

    let mut info = BufWriter::new(File::create(root.join("arms.csv"))?);
    writeln!(info, "arm,release,dt_s,hold_v,reversal_v,sites,g_ampa_s,g_nmda_s,mg_mol_m3,nmda_on,glu_peak_mol_m3,glu_rate_s,ampa_kb,ampa_ku,ampa_ko,ampa_kc,ampa_kd,ampa_kr,nmda_kb1,nmda_ku1,nmda_kb2,nmda_ku2,nmda_ko,nmda_kc,nmda_kd,nmda_kr,postsynaptic_temperature_k")?;
    let mut summary = BufWriter::new(File::create(root.join("summary.csv"))?);
    writeln!(
        summary,
        "arm,peak_a,tau_s,ampa_peak_a,nmda_peak_a,quantal_peak_a,quantal_tau_s,ca_peak_mol_m3"
    )?;
    for (a, k) in arms.iter().zip(&kernels) {
        let rel = &releases[a.release];
        let (r, n) = (a.ampa, a.nmda);
        writeln!(
            info,
            "{},{},{:e},{},{},{},{:.17e},{:.17e},{},{},{},{:.17e},{:e},{:e},{:e},{:e},{:e},{:e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{}",
            a.name, rel.name, rel.dt, HOLD_V, REVERSAL_V, SITES, g_ampa, g_nmda, a.mg_mol_m3,
            u8::from(a.nmda_on), a.glutamate.peak_mol_m3, a.glutamate.decay_rate_s,
            r.binding_m3_mol_s, r.unbinding_s, r.opening_s, r.closing_s, r.desensitization_s, r.recovery_s,
            n.bind1_m3_mol_s, n.unbind1_s, n.bind2_m3_mol_s, n.unbind2_s, n.opening_s, n.closing_s,
            n.desensitization_s, n.recovery_s, POSTSYNAPTIC_TEMPERATURE_K
        )?;
        let o = currents(a, rel, k, g_ampa, g_nmda)?;
        let total: Vec<f64> = o.i_ampa.iter().zip(&o.i_nmda).map(|(x, y)| x + y).collect();
        let quantal: Vec<f64> = k.0.iter().map(|x| g_ampa * x * drive).collect();
        let mut f = BufWriter::new(File::create(root.join(format!("epsc_{}.csv", a.name)))?);
        writeln!(
            f,
            "time_s,ampa_open_q,nmda_open_q,i_ampa,i_nmda,i_total,ca_mol_m3"
        )?;
        for i in 0..total.len() {
            writeln!(
                f,
                "{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
                i as f64 * rel.dt,
                k.0[i],
                k.1[i],
                o.i_ampa[i],
                o.i_nmda[i],
                total[i],
                o.ca[i]
            )?;
        }
        let tau = decay_tau_80_20(&total, rel.dt).unwrap_or(f64::NAN);
        let q_tau = decay_tau_80_20(&quantal, rel.dt).unwrap_or(f64::NAN);
        writeln!(
            summary,
            "{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
            a.name,
            peak(&total),
            tau,
            peak(&o.i_ampa),
            peak(&o.i_nmda),
            peak(&quantal),
            q_tau,
            o.ca.iter().cloned().fold(0.0, f64::max)
        )?;
        println!("{}: peak {:.4e} A, tau {:.4e} s", a.name, peak(&total), tau);
    }

    // Descriptive bootstrap of the primary arm over seeds (window: spike + 8 ms).
    let rel = &releases[0];
    let end = ((PULSE_S + BOOT_WINDOW_S) / rel.dt).round() as usize;
    let mut rng = SplitMix64::new(7);
    let mut boot = BufWriter::new(File::create(root.join("bootstrap.csv"))?);
    writeln!(boot, "rep,peak_a,tau_s")?;
    let n = rel.seeds;
    for rep in 0..BOOT_REPS {
        let mut mean = vec![0.0; end + 1];
        for _ in 0..n {
            let s = &rel.kept[(rng.next_u64() % n as u64) as usize];
            for (m, x) in mean.iter_mut().zip(s) {
                *m += x / n as f64;
            }
        }
        let a = convolve_release(&mean, &kernels[0].0, SITES)?;
        let i: Vec<f64> = a.iter().map(|x| g_ampa * x * drive).collect();
        let tau = decay_tau_80_20(&i, rel.dt).unwrap_or(f64::NAN);
        writeln!(boot, "{rep},{:.17e},{:.17e}", peak(&i), tau)?;
    }
    println!("g_ampa = {g_ampa:e} S per density, g_nmda = {g_nmda:e} S per density");
    Ok(())
}
