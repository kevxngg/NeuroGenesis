//! Additive all-to-all pair STDP with exponential traces and hard weight bounds.
//! A phenomenological learning rule; not NMDA/calcium/protein biochemistry.

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StdpParameters {
    pub pre_trace_decay_s: f64,
    pub post_trace_decay_s: f64,
    pub potentiation_s_m2: f64,
    pub depression_s_m2: f64,
    pub minimum_s_m2: f64,
    pub maximum_s_m2: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PairStdp {
    weight_s_m2: f64,
    pre_trace: f64,
    post_trace: f64,
    last_event_s: Option<f64>,
    parameters: StdpParameters,
}

impl PairStdp {
    pub fn new(weight_s_m2: f64, parameters: StdpParameters) -> Result<Self, &'static str> {
        let p = parameters;
        if ![p.pre_trace_decay_s, p.post_trace_decay_s]
            .iter()
            .all(|x| x.is_finite() && *x > 0.0)
            || ![
                p.potentiation_s_m2,
                p.depression_s_m2,
                p.minimum_s_m2,
                p.maximum_s_m2,
            ]
            .iter()
            .all(|x| x.is_finite() && *x >= 0.0)
            || !weight_s_m2.is_finite()
            || p.minimum_s_m2 > p.maximum_s_m2
            || !(p.minimum_s_m2..=p.maximum_s_m2).contains(&weight_s_m2)
        {
            return Err("invalid STDP parameters or initial weight");
        }
        Ok(Self {
            weight_s_m2,
            pre_trace: 0.0,
            post_trace: 0.0,
            last_event_s: None,
            parameters,
        })
    }
    pub fn weight_s_m2(self) -> f64 {
        self.weight_s_m2
    }

    /// Record presynaptic arrival and/or postsynaptic firing. Strictly increasing
    /// times; simultaneous pre/post must be one call. Zero-lag pairs contribute
    /// zero, while both spikes still interact with earlier event traces.
    pub fn record(&mut self, time_s: f64, pre: bool, post: bool) -> Result<(), &'static str> {
        if !time_s.is_finite()
            || time_s < 0.0
            || (!pre && !post)
            || self.last_event_s.is_some_and(|last| time_s <= last)
        {
            return Err("events need increasing finite nonnegative times and at least one spike");
        }
        let dt = self.last_event_s.map_or(0.0, |last| time_s - last);
        let p = self.parameters;
        let pre_trace = self.pre_trace * (-dt / p.pre_trace_decay_s).exp();
        let post_trace = self.post_trace * (-dt / p.post_trace_decay_s).exp();
        let delta = if post {
            p.potentiation_s_m2 * pre_trace
        } else {
            0.0
        } - if pre {
            p.depression_s_m2 * post_trace
        } else {
            0.0
        };
        let candidate = self.weight_s_m2 + delta;
        if !candidate.is_finite() || !(pre_trace + post_trace + 2.0).is_finite() {
            return Err("STDP overflow");
        }
        self.weight_s_m2 = candidate.clamp(p.minimum_s_m2, p.maximum_s_m2);
        self.pre_trace = pre_trace + if pre { 1.0 } else { 0.0 };
        self.post_trace = post_trace + if post { 1.0 } else { 0.0 };
        self.last_event_s = Some(time_s);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn parameters() -> StdpParameters {
        StdpParameters {
            pre_trace_decay_s: 0.020,
            post_trace_decay_s: 0.020,
            potentiation_s_m2: 0.1,
            depression_s_m2: 0.12,
            minimum_s_m2: 0.0,
            maximum_s_m2: 1.0,
        }
    }
    #[test]
    fn spike_order_controls_potentiation_or_depression() {
        let mut causal = PairStdp::new(0.5, parameters()).unwrap();
        causal.record(0.0, true, false).unwrap();
        causal.record(0.010, false, true).unwrap();
        assert!((causal.weight_s_m2() - (0.5 + 0.1 * (-0.5f64).exp())).abs() < 1e-12);
        let mut reversed = PairStdp::new(0.5, parameters()).unwrap();
        reversed.record(0.0, false, true).unwrap();
        reversed.record(0.010, true, false).unwrap();
        assert!((reversed.weight_s_m2() - (0.5 - 0.12 * (-0.5f64).exp())).abs() < 1e-12);
    }
    #[test]
    fn multiple_earlier_spikes_all_contribute() {
        let mut rule = PairStdp::new(0.5, parameters()).unwrap();
        rule.record(0.0, true, false).unwrap();
        rule.record(0.010, true, false).unwrap();
        rule.record(0.020, false, true).unwrap();
        let expected = 0.5 + 0.1 * ((-1.0f64).exp() + (-0.5f64).exp());
        assert!((rule.weight_s_m2() - expected).abs() < 1e-12);
    }
    #[test]
    fn simultaneous_spikes_add_no_zero_lag_pair_and_bounds_hold() {
        let mut rule = PairStdp::new(0.5, parameters()).unwrap();
        rule.record(0.0, true, true).unwrap();
        assert_eq!(rule.weight_s_m2(), 0.5);
        let mut upper = PairStdp::new(0.99, parameters()).unwrap();
        upper.record(0.0, true, false).unwrap();
        upper.record(0.001, false, true).unwrap();
        assert_eq!(upper.weight_s_m2(), 1.0);
        let mut lower = PairStdp::new(0.01, parameters()).unwrap();
        lower.record(0.0, false, true).unwrap();
        lower.record(0.001, true, false).unwrap();
        assert_eq!(lower.weight_s_m2(), 0.0);
    }
    #[test]
    fn large_separation_leaves_weight_unchanged_and_bad_events_roll_back() {
        let mut rule = PairStdp::new(0.5, parameters()).unwrap();
        rule.record(0.0, true, false).unwrap();
        rule.record(100.0, false, true).unwrap();
        assert_eq!(rule.weight_s_m2(), 0.5);
        let before = rule;
        assert!(rule.record(100.0, true, false).is_err());
        assert!(rule.record(f64::NAN, true, false).is_err());
        assert!(rule.record(101.0, false, false).is_err());
        assert_eq!(rule, before);
    }
}
