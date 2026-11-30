//! Run with: cargo run --example multiscale -- output/multiscale
use neurogenesis_atomic_core::{
    atom::AtomicState,
    catalog::BIOLOGICAL_ELEMENTS,
    chemistry::{Inventory, Reaction, Species, Term},
    circuit::{Circuit, Connection},
    electrochemistry::{ghk_voltage_v, IonGradient},
    electronic::Configuration,
    membrane::{HodgkinHuxley, Parameters},
    plasticity::{PairStdp, StdpParameters},
    screening,
    synapse::ExponentialSynapse,
};
use std::{
    collections::BTreeMap,
    error::Error,
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};

fn circuit_experiment(
    root: &Path,
    name: &str,
    reversal_v: f64,
) -> Result<[Vec<f64>; 2], Box<dyn Error>> {
    let neurons = (0..2)
        .map(|_| HodgkinHuxley::new(Parameters::default(), -0.065))
        .collect::<Result<Vec<_>, _>>()?;
    let edge = Connection {
        source: 0,
        target: 1,
        weight_s_m2: 5.0,
        delay_steps: 100,
        synapse: ExponentialSynapse::new(0.002, reversal_v)?,
    };
    let mut circuit = Circuit::new(neurons, vec![edge], 1e-5)?;
    let mut trace = BufWriter::new(File::create(root.join(format!("circuit_{name}.csv")))?);
    writeln!(trace, "time_s,source_v,target_v,source_spike,target_spike")?;
    let mut spikes = [Vec::new(), Vec::new()];
    for i in 0..3000 {
        let report = circuit.step(&[if (500..600).contains(&i) { 0.1 } else { 0.0 }, 0.0])?;
        for &neuron in &report.spikes {
            spikes[neuron].push(report.time_s);
        }
        writeln!(
            trace,
            "{:.12},{:.12},{:.12},{},{}",
            report.time_s,
            circuit.neurons()[0].state().voltage_v,
            circuit.neurons()[1].state().voltage_v,
            u8::from(report.spikes.contains(&0)),
            u8::from(report.spikes.contains(&1))
        )?;
    }
    trace.flush()?;
    Ok(spikes)
}

fn main() -> Result<(), Box<dyn Error>> {
    let folder = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "output/multiscale".into());
    let root = Path::new(&folder);
    fs::create_dir_all(root)?;
    let mut atoms = BufWriter::new(File::create(root.join("atoms.csv"))?);
    writeln!(
        atoms,
        "symbol,Z,configuration,outer_effective_charge,reference_first_ionization_ev"
    )?;
    for element in BIOLOGICAL_ELEMENTS {
        // Zero neutrons is a composition placeholder here, not an isotope claim.
        let atom = AtomicState::new(element.atomic_number, 0, element.atomic_number)?;
        let config = Configuration::for_atom(atom)?;
        let charge = screening::slater(atom, config.electron_count() - 1)?.effective_nuclear_charge;
        writeln!(
            atoms,
            "{},{},{},{:.8},{:.4}",
            element.symbol,
            element.atomic_number,
            config.notation(),
            charge,
            element.first_ionization_ev
        )?;
    }
    atoms.flush()?;

    let h2 = Species::new("H2", &[(1, 0, 2)], 0)?;
    let o2 = Species::new("O2", &[(8, 8, 2)], 0)?;
    let water = Species::new("H2O", &[(1, 0, 2), (8, 8, 1)], 0)?;
    let reaction = Reaction::new(
        vec![
            Term {
                species: h2.clone(),
                coefficient: 2,
            },
            Term {
                species: o2.clone(),
                coefficient: 1,
            },
        ],
        vec![Term {
            species: water.clone(),
            coefficient: 2,
        }],
    )?;
    let mut inventory: Inventory = BTreeMap::from([(h2, 10), (o2, 4)]);
    reaction.fire(&mut inventory, 3)?;
    println!(
        "Prescribed balanced water events: {} H2O units (no kinetics simulated)",
        inventory[&water]
    );

    let mut ions = BufWriter::new(File::create(root.join("ions.csv"))?);
    writeln!(
        ions,
        "ion,charge_e,inside_mol_m3,outside_mol_m3,temperature_k,nernst_v"
    )?;
    for (name, z, neutrons, electrons, inside, outside) in [
        ("Na+", 11, 12, 10, 15.0, 145.0),
        ("K+", 19, 20, 18, 140.0, 5.0),
        ("Cl-", 17, 18, 18, 10.0, 120.0),
        ("Ca2+", 20, 20, 18, 0.0001, 2.0),
    ] {
        let gradient =
            IonGradient::from_atom(AtomicState::new(z, neutrons, electrons)?, inside, outside)?;
        writeln!(
            ions,
            "{},{},{},{},310.15,{:.12}",
            name,
            gradient.valence(),
            inside,
            outside,
            gradient.nernst_v(310.15)?
        )?;
    }
    ions.flush()?;
    let ghk = ghk_voltage_v(
        &[
            (IonGradient::new(1, 140.0, 5.0)?, 1.0),
            (IonGradient::new(1, 15.0, 145.0)?, 0.04),
            (IonGradient::new(-1, 10.0, 120.0)?, 0.45),
        ],
        310.15,
    )?;
    println!(
        "Illustrative ideal monovalent GHK voltage: {:.3} mV",
        ghk * 1000.0
    );

    // Separate squid-axon experiment at 6.3 C; the above 37 C concentrations
    // are not silently combined with the squid channel-rate parameterization.
    let mut cell = HodgkinHuxley::new(Parameters::default(), -0.065)?;
    let mut trace = BufWriter::new(File::create(root.join("membrane.csv"))?);
    writeln!(
        trace,
        "time_s,voltage_v,m,h,n,injected_a_m2,sodium_a_m2,potassium_a_m2,leak_a_m2"
    )?;
    for i in 0..=4000 {
        let injected = if i > 0 && (500..600).contains(&(i - 1)) {
            0.1
        } else {
            0.0
        };
        if i > 0 {
            cell.step(1e-5, injected)?;
        }
        let s = cell.state();
        let currents = cell.currents();
        writeln!(
            trace,
            "{:.12},{:.12},{:.12},{:.12},{:.12},{:.12},{:.12},{:.12},{:.12}",
            cell.time_s(),
            s.voltage_v,
            s.m,
            s.h,
            s.n,
            injected,
            currents.sodium_a_m2,
            currents.potassium_a_m2,
            currents.leak_a_m2
        )?;
    }
    trace.flush()?;
    let excitatory = circuit_experiment(root, "excitatory", 0.0)?;
    let inhibitory = circuit_experiment(root, "inhibitory", -0.075)?;
    println!(
        "Excitatory circuit spikes (source,target): ({},{})",
        excitatory[0].len(),
        excitatory[1].len()
    );
    println!(
        "Inhibitory circuit spikes (source,target): ({},{})",
        inhibitory[0].len(),
        inhibitory[1].len()
    );

    let mut stdp = BufWriter::new(File::create(root.join("stdp.csv"))?);
    writeln!(
        stdp,
        "post_minus_pre_s,initial_weight_s_m2,final_weight_s_m2"
    )?;
    for index in -25..=25 {
        let lag = f64::from(index) * 0.002;
        // Chosen demonstration parameters, not a fit to biological recordings.
        let p = StdpParameters {
            pre_trace_decay_s: 0.020,
            post_trace_decay_s: 0.020,
            potentiation_s_m2: 0.05,
            depression_s_m2: 0.06,
            minimum_s_m2: 0.0,
            maximum_s_m2: 1.0,
        };
        let mut rule = PairStdp::new(0.5, p)?;
        if lag == 0.0 {
            rule.record(0.0, true, true)?;
        } else {
            rule.record(0.0, lag > 0.0, lag < 0.0)?;
            rule.record(lag.abs(), lag < 0.0, lag > 0.0)?;
        }
        writeln!(stdp, "{:.6},0.5,{:.12}", lag, rule.weight_s_m2())?;
    }
    stdp.flush()?;
    println!(
        "Version {}: CSV experiments saved in {}",
        env!("CARGO_PKG_VERSION"),
        root.display()
    );
    Ok(())
}
