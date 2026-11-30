//! Deterministic small HH circuits with delayed exponential synaptic events.
//! First-order coupling between RK4 membrane steps; not a brain-region model.
use crate::{membrane::HodgkinHuxley, synapse::ExponentialSynapse};
use std::collections::BTreeMap;

#[derive(Debug, Clone)]
pub struct Connection {
    pub source: usize,
    pub target: usize,
    pub weight_s_m2: f64,
    pub delay_steps: u32,
    pub synapse: ExponentialSynapse,
}

#[derive(Debug, Clone)]
pub struct Circuit {
    neurons: Vec<HodgkinHuxley>,
    connections: Vec<Connection>,
    pending: BTreeMap<u64, Vec<usize>>,
    dt_s: f64,
    step_index: u64,
}

#[derive(Debug, Clone)]
pub struct StepReport {
    pub time_s: f64,
    /// Upward crossings of 0 V, recorded at the end of the numerical step.
    pub spikes: Vec<usize>,
}

impl Circuit {
    pub fn new(
        neurons: Vec<HodgkinHuxley>,
        connections: Vec<Connection>,
        dt_s: f64,
    ) -> Result<Self, &'static str> {
        if neurons.is_empty()
            || !dt_s.is_finite()
            || dt_s <= 0.0
            || dt_s > 1e-5
            || neurons.iter().any(|n| n.time_s() != 0.0)
        {
            return Err("circuit needs unadvanced neurons and timestep <=10 us");
        }
        if connections.iter().any(|c| {
            c.source >= neurons.len()
                || c.target >= neurons.len()
                || !c.weight_s_m2.is_finite()
                || c.weight_s_m2 < 0.0
                || c.delay_steps == 0
        }) {
            return Err("invalid connection indices, weight or delay");
        }
        Ok(Self {
            neurons,
            connections,
            pending: BTreeMap::new(),
            dt_s,
            step_index: 0,
        })
    }
    pub fn neurons(&self) -> &[HodgkinHuxley] {
        &self.neurons
    }
    pub fn time_s(&self) -> f64 {
        self.step_index as f64 * self.dt_s
    }
    pub fn step(&mut self, injected_a_m2: &[f64]) -> Result<StepReport, &'static str> {
        if injected_a_m2.len() != self.neurons.len() || injected_a_m2.iter().any(|x| !x.is_finite())
        {
            return Err("one finite injected current per neuron required");
        }
        // Commit the full coupled step only if all neurons and events succeed.
        let mut next = self.clone();
        if let Some(events) = next.pending.remove(&next.step_index) {
            for edge_index in events {
                let edge = &mut next.connections[edge_index];
                edge.synapse.receive(edge.weight_s_m2)?;
            }
        }
        let previous: Vec<_> = next.neurons.iter().map(|n| n.state().voltage_v).collect();
        let mut currents = injected_a_m2.to_vec();
        for edge in &next.connections {
            currents[edge.target] -= edge.synapse.outward_current_a_m2(previous[edge.target])?;
        }
        for (neuron, current) in next.neurons.iter_mut().zip(currents) {
            neuron.step(next.dt_s, current)?;
        }
        for edge in &mut next.connections {
            edge.synapse.decay(next.dt_s)?;
        }
        next.step_index = next
            .step_index
            .checked_add(1)
            .ok_or("circuit clock overflow")?;
        let spikes: Vec<_> = next
            .neurons
            .iter()
            .enumerate()
            .filter_map(|(i, n)| {
                if previous[i] < 0.0 && n.state().voltage_v >= 0.0 {
                    Some(i)
                } else {
                    None
                }
            })
            .collect();
        for (edge_index, edge) in next.connections.iter().enumerate() {
            if spikes.contains(&edge.source) {
                let delivery = next
                    .step_index
                    .checked_add(u64::from(edge.delay_steps))
                    .ok_or("event clock overflow")?;
                next.pending.entry(delivery).or_default().push(edge_index);
            }
        }
        let report = StepReport {
            time_s: next.time_s(),
            spikes,
        };
        *self = next;
        Ok(report)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::membrane::Parameters;
    fn pair(reversal: f64, weight: f64, dt_s: f64) -> Circuit {
        let cells = (0..2)
            .map(|_| HodgkinHuxley::new(Parameters::default(), -0.065).unwrap())
            .collect();
        let edge = Connection {
            source: 0,
            target: 1,
            weight_s_m2: weight,
            delay_steps: (0.001 / dt_s).round() as u32,
            synapse: ExponentialSynapse::new(0.002, reversal).unwrap(),
        };
        Circuit::new(cells, vec![edge], dt_s).unwrap()
    }
    fn trial(reversal: f64, weight: f64, dt: f64) -> [Vec<f64>; 2] {
        let mut circuit = pair(reversal, weight, dt);
        let mut spikes = [Vec::new(), Vec::new()];
        let start = (0.005 / dt).round() as usize;
        let end = (0.006 / dt).round() as usize;
        for i in 0..(0.030 / dt).round() as usize {
            let report = circuit
                .step(&[if (start..end).contains(&i) { 0.1 } else { 0.0 }, 0.0])
                .unwrap();
            for source in report.spikes {
                spikes[source].push(report.time_s);
            }
        }
        spikes
    }
    #[test]
    fn excitation_transmits_after_the_presynaptic_spike_and_delay() {
        let spikes = trial(0.0, 5.0, 1e-5);
        assert_eq!(spikes[0].len(), 1);
        assert_eq!(spikes[1].len(), 1);
        assert!(spikes[1][0] > spikes[0][0] + 0.001);
        let fine = trial(0.0, 5.0, 5e-6);
        assert!((fine[1][0] - spikes[1][0]).abs() < 5e-5);
    }
    #[test]
    fn disconnected_and_inhibitory_targets_do_not_fire() {
        assert!(trial(0.0, 0.0, 1e-5)[1].is_empty());
        assert!(trial(-0.075, 5.0, 1e-5)[1].is_empty());
    }
    #[test]
    fn invalid_coupled_step_rolls_back_every_neuron_and_clock() {
        let mut circuit = pair(0.0, 5.0, 1e-5);
        let before: Vec<_> = circuit.neurons().iter().map(|n| n.state()).collect();
        assert!(circuit.step(&[0.0, 1e300]).is_err());
        assert_eq!(
            before,
            circuit
                .neurons()
                .iter()
                .map(|n| n.state())
                .collect::<Vec<_>>()
        );
        assert_eq!(circuit.time_s(), 0.0);
        assert!(circuit.step(&[0.0]).is_err());
    }
    #[test]
    fn invalid_edges_are_rejected() {
        let base = pair(0.0, 5.0, 1e-5);
        let mut edges = base.connections.clone();
        edges[0].delay_steps = 0;
        assert!(Circuit::new(base.neurons.clone(), edges, 1e-5).is_err());
        let mut edges = base.connections.clone();
        edges[0].target = 2;
        assert!(Circuit::new(base.neurons, edges, 1e-5).is_err());
    }
}
