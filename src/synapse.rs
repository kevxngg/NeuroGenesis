//! Exponential conductance synapse, an effective event model (not vesicle chemistry).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExponentialSynapse {
    decay_s: f64,
    reversal_v: f64,
    conductance_s_m2: f64,
}

impl ExponentialSynapse {
    pub fn new(decay_s: f64, reversal_v: f64) -> Result<Self, &'static str> {
        if !decay_s.is_finite()
            || decay_s <= 0.0
            || !reversal_v.is_finite()
            || reversal_v.abs() > 0.2
        {
            return Err("invalid synaptic decay or reversal potential");
        }
        Ok(Self {
            decay_s,
            reversal_v,
            conductance_s_m2: 0.0,
        })
    }
    pub fn conductance_s_m2(self) -> f64 {
        self.conductance_s_m2
    }
    pub fn receive(&mut self, weight_s_m2: f64) -> Result<(), &'static str> {
        let next = self.conductance_s_m2 + weight_s_m2;
        if !weight_s_m2.is_finite() || weight_s_m2 < 0.0 || !next.is_finite() {
            return Err("invalid synaptic event conductance");
        }
        self.conductance_s_m2 = next;
        Ok(())
    }
    pub fn decay(&mut self, dt_s: f64) -> Result<(), &'static str> {
        if !dt_s.is_finite() || dt_s <= 0.0 {
            return Err("invalid synaptic timestep");
        }
        self.conductance_s_m2 *= (-dt_s / self.decay_s).exp();
        Ok(())
    }
    /// Positive current is outward. Excitation/inhibition follows reversal
    /// potential and postsynaptic voltage, not a hardcoded transmitter label.
    pub fn outward_current_a_m2(self, voltage_v: f64) -> Result<f64, &'static str> {
        let current = self.conductance_s_m2 * (voltage_v - self.reversal_v);
        if voltage_v.is_finite() && current.is_finite() {
            Ok(current)
        } else {
            Err("nonfinite synaptic current")
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn events_sum_and_decay_has_the_exact_semigroup_property() {
        let mut full = ExponentialSynapse::new(0.002, 0.0).unwrap();
        full.receive(2.0).unwrap();
        full.receive(3.0).unwrap();
        let mut split = full;
        full.decay(0.002).unwrap();
        split.decay(0.001).unwrap();
        split.decay(0.001).unwrap();
        assert!((full.conductance_s_m2() - 5.0 / std::f64::consts::E).abs() < 1e-12);
        assert!((full.conductance_s_m2() - split.conductance_s_m2()).abs() < 1e-12);
    }
    #[test]
    fn current_sign_is_set_by_driving_force() {
        let mut excitatory = ExponentialSynapse::new(0.002, 0.0).unwrap();
        excitatory.receive(1.0).unwrap();
        assert!(excitatory.outward_current_a_m2(-0.065).unwrap() < 0.0);
        let mut inhibitory = ExponentialSynapse::new(0.005, -0.075).unwrap();
        inhibitory.receive(1.0).unwrap();
        assert!(inhibitory.outward_current_a_m2(-0.065).unwrap() > 0.0);
        assert!(inhibitory.outward_current_a_m2(-0.080).unwrap() < 0.0);
        assert_eq!(inhibitory.outward_current_a_m2(-0.075).unwrap(), 0.0);
    }
    #[test]
    fn invalid_events_are_transactional() {
        let mut synapse = ExponentialSynapse::new(0.002, 0.0).unwrap();
        let before = synapse;
        assert!(synapse.receive(-1.0).is_err());
        assert!(synapse.receive(f64::INFINITY).is_err());
        assert!(synapse.decay(-1.0).is_err());
        assert_eq!(synapse, before);
    }
}
