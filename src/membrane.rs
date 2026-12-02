//! Single-compartment Hodgkin-Huxley squid-axon membrane, fixed 6.3 deg C.
//! SI interface: seconds, volts, A/m2, S/m2, F/m2. No morphology or metabolism.

#[derive(Debug, Clone, Copy)]
pub struct Parameters {
    pub capacitance_f_m2: f64,
    pub sodium_s_m2: f64,
    pub potassium_s_m2: f64,
    pub leak_s_m2: f64,
    pub sodium_reversal_v: f64,
    pub potassium_reversal_v: f64,
    pub leak_reversal_v: f64,
}

impl Default for Parameters {
    fn default() -> Self {
        Self {
            capacitance_f_m2: 0.01,
            sodium_s_m2: 1200.0,
            potassium_s_m2: 360.0,
            leak_s_m2: 3.0,
            sodium_reversal_v: 0.050,
            potassium_reversal_v: -0.077,
            leak_reversal_v: -0.0543,
        }
    }
}

impl Parameters {
    pub(crate) fn validate(self) -> Result<(), &'static str> {
        if !self.capacitance_f_m2.is_finite()
            || self.capacitance_f_m2 <= 0.0
            || ![self.sodium_s_m2, self.potassium_s_m2, self.leak_s_m2]
                .iter()
                .all(|g| g.is_finite() && *g >= 0.0)
            || ![
                self.sodium_reversal_v,
                self.potassium_reversal_v,
                self.leak_reversal_v,
            ]
            .iter()
            .all(|e| e.is_finite() && e.abs() <= 0.2)
        {
            return Err("invalid membrane parameters");
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct State {
    pub voltage_v: f64,
    pub m: f64,
    pub h: f64,
    pub n: f64,
}

impl State {
    fn array(self) -> [f64; 4] {
        [self.voltage_v, self.m, self.h, self.n]
    }
    pub(crate) fn from_array(x: [f64; 4]) -> Self {
        Self {
            voltage_v: x[0],
            m: x[1],
            h: x[2],
            n: x[3],
        }
    }
    pub(crate) fn validate(self) -> Result<(), &'static str> {
        if !self.voltage_v.is_finite()
            || self.voltage_v.abs() > 0.2
            || ![self.m, self.h, self.n]
                .iter()
                .all(|x| x.is_finite() && (0.0..=1.0).contains(x))
        {
            return Err("membrane state outside numerical domain");
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Currents {
    pub sodium_a_m2: f64,
    pub potassium_a_m2: f64,
    pub leak_a_m2: f64,
}

/// x/(exp(x/y)-1), with the removable singularity treated analytically.
fn vtrap(x: f64, y: f64) -> f64 {
    let ratio = x / y;
    if ratio.abs() < 1e-6 {
        y * (1.0 - ratio / 2.0 + ratio * ratio / 12.0)
    } else {
        x / ratio.exp_m1()
    }
}

/// (alpha,beta) in inverse seconds for m,h,n; voltage converted to mV here only.
fn rates(voltage_v: f64) -> [(f64, f64); 3] {
    let v = voltage_v * 1000.0;
    [
        (
            0.1 * vtrap(-(v + 40.0), 10.0),
            4.0 * (-(v + 65.0) / 18.0).exp(),
        ),
        (
            0.07 * (-(v + 65.0) / 20.0).exp(),
            1.0 / (1.0 + (-(v + 35.0) / 10.0).exp()),
        ),
        (
            0.01 * vtrap(-(v + 55.0), 10.0),
            0.125 * (-(v + 65.0) / 80.0).exp(),
        ),
    ]
    .map(|(a, b)| (a * 1000.0, b * 1000.0))
}

pub(crate) fn ionic_currents(p: Parameters, s: State) -> Currents {
    Currents {
        sodium_a_m2: p.sodium_s_m2 * s.m.powi(3) * s.h * (s.voltage_v - p.sodium_reversal_v),
        potassium_a_m2: p.potassium_s_m2 * s.n.powi(4) * (s.voltage_v - p.potassium_reversal_v),
        leak_a_m2: p.leak_s_m2 * (s.voltage_v - p.leak_reversal_v),
    }
}

/// Shared HH equations for fixed-gradient and fully coupled experiments.
pub(crate) fn membrane_derivative(
    p: Parameters,
    s: State,
    injected: f64,
) -> Result<[f64; 4], &'static str> {
    scaled_membrane_derivative(p, s, injected, 1.0)
}

/// HH equations with every gating rate multiplied by `rate_factor` (Q10 scaling).
fn scaled_membrane_derivative(
    p: Parameters,
    s: State,
    injected: f64,
    rate_factor: f64,
) -> Result<[f64; 4], &'static str> {
    s.validate()?;
    let current = ionic_currents(p, s);
    let gates = rates(s.voltage_v).map(|(a, b)| (a * rate_factor, b * rate_factor));
    let result = [
        (injected - current.sodium_a_m2 - current.potassium_a_m2 - current.leak_a_m2)
            / p.capacitance_f_m2,
        gates[0].0 * (1.0 - s.m) - gates[0].1 * s.m,
        gates[1].0 * (1.0 - s.h) - gates[1].1 * s.h,
        gates[2].0 * (1.0 - s.n) - gates[2].1 * s.n,
    ];
    if result.iter().all(|x| x.is_finite()) {
        Ok(result)
    } else {
        Err("nonfinite derivative")
    }
}

#[derive(Debug, Clone)]
pub struct HodgkinHuxley {
    parameters: Parameters,
    state: State,
    time_s: f64,
    rate_factor: f64,
}

/// Temperature of the original squid-axon rate equations (deg C).
pub const REFERENCE_TEMPERATURE_C: f64 = 6.3;
/// Hodgkin & Huxley (1952) temperature coefficient of the gating rates.
pub const GATING_Q10: f64 = 3.0;

impl HodgkinHuxley {
    /// Initialize gates at equilibrium for the supplied voltage, not necessarily
    /// the zero-current voltage equilibrium for arbitrary custom parameters.
    pub fn new(parameters: Parameters, voltage_v: f64) -> Result<Self, &'static str> {
        parameters.validate()?;
        if !voltage_v.is_finite() || voltage_v.abs() > 0.2 {
            return Err("invalid initial voltage");
        }
        let equilibrium = rates(voltage_v).map(|(a, b)| a / (a + b));
        let state = State {
            voltage_v,
            m: equilibrium[0],
            h: equilibrium[1],
            n: equilibrium[2],
        };
        state.validate()?;
        Ok(Self {
            parameters,
            state,
            time_s: 0.0,
            rate_factor: 1.0,
        })
    }

    /// Same neuron with gating rates scaled by Q10 = 3 from 6.3 deg C. Steady
    /// gates do not depend on the factor, so the initial state is unchanged.
    /// Conductances and capacitance are not temperature corrected.
    pub fn with_temperature(
        parameters: Parameters,
        voltage_v: f64,
        temperature_c: f64,
    ) -> Result<Self, &'static str> {
        if !temperature_c.is_finite() || !(0.0..=40.0).contains(&temperature_c) {
            return Err("temperature must be within 0-40 deg C");
        }
        let mut cell = Self::new(parameters, voltage_v)?;
        if temperature_c != REFERENCE_TEMPERATURE_C {
            cell.rate_factor = GATING_Q10.powf((temperature_c - REFERENCE_TEMPERATURE_C) / 10.0);
        }
        Ok(cell)
    }
    pub fn rate_factor(&self) -> f64 {
        self.rate_factor
    }
    pub fn state(&self) -> State {
        self.state
    }
    pub fn time_s(&self) -> f64 {
        self.time_s
    }
    pub fn currents(&self) -> Currents {
        self.currents_at(self.state)
    }

    fn currents_at(&self, s: State) -> Currents {
        ionic_currents(self.parameters, s)
    }
    fn derivative(&self, x: [f64; 4], injected_a_m2: f64) -> Result<[f64; 4], &'static str> {
        scaled_membrane_derivative(
            self.parameters,
            State::from_array(x),
            injected_a_m2,
            self.rate_factor,
        )
    }
    /// RK4 with constant injected current over the step. Positive injection
    /// depolarizes; positive ionic current is outward. No voltage reset is used.
    pub fn step(&mut self, dt_s: f64, injected_a_m2: f64) -> Result<(), &'static str> {
        if !dt_s.is_finite()
            || dt_s <= 0.0
            || dt_s > 1e-5
            || !injected_a_m2.is_finite()
            || !(self.time_s + dt_s).is_finite()
            || self.time_s + dt_s <= self.time_s
        {
            return Err("invalid HH timestep (must be <=10 us) or injected current");
        }
        let x = self.state.array();
        let add = |k: [f64; 4], scale: f64| std::array::from_fn(|i| x[i] + k[i] * scale);
        let k1 = self.derivative(x, injected_a_m2)?;
        let k2 = self.derivative(add(k1, dt_s / 2.0), injected_a_m2)?;
        let k3 = self.derivative(add(k2, dt_s / 2.0), injected_a_m2)?;
        let k4 = self.derivative(add(k3, dt_s), injected_a_m2)?;
        let result = State::from_array(std::array::from_fn(|i| {
            x[i] + dt_s / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
        }));
        result.validate()?;
        self.state = result;
        self.time_s += dt_s;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn neuron() -> HodgkinHuxley {
        HodgkinHuxley::new(Parameters::default(), -0.065).unwrap()
    }
    fn run(dt: f64, sodium: f64) -> (Vec<f64>, f64) {
        let p = Parameters {
            sodium_s_m2: sodium,
            ..Parameters::default()
        };
        let mut cell = HodgkinHuxley::new(p, -0.065).unwrap();
        let mut samples = Vec::new();
        let mut maximum = -1.0f64;
        let steps = (0.030 / dt).round() as usize;
        let start = (0.005 / dt).round() as usize;
        let end = (0.006 / dt).round() as usize;
        for i in 0..steps {
            cell.step(dt, if (start..end).contains(&i) { 0.1 } else { 0.0 })
                .unwrap();
            maximum = maximum.max(cell.state().voltage_v);
            samples.push(cell.state().voltage_v);
        }
        (samples, maximum)
    }
    #[test]
    fn gates_match_standard_rest_values_and_stay_near_rest_without_input() {
        let mut cell = neuron();
        let s = cell.state();
        assert!((s.m - 0.0529325).abs() < 1e-6);
        assert!((s.h - 0.596121).abs() < 1e-6);
        assert!((s.n - 0.317677).abs() < 1e-6);
        for _ in 0..3000 {
            cell.step(1e-5, 0.0).unwrap();
        }
        assert!((cell.state().voltage_v + 0.065).abs() < 0.0001);
    }
    #[test]
    fn finite_rate_limits_at_singular_voltages() {
        assert!((rates(-0.040)[0].0 - 1000.0).abs() < 1e-9);
        assert!((rates(-0.055)[2].0 - 100.0).abs() < 1e-9);
    }
    #[test]
    fn pulse_produces_spike_then_afterhyperpolarization_and_recovery() {
        let (trace, peak) = run(1e-5, 1200.0);
        assert!(peak > 0.020 && peak < 0.050);
        assert!(trace[800..2000].iter().copied().fold(1.0, f64::min) < -0.070);
        assert!((trace.last().unwrap() + 0.065).abs() < 0.001);
    }
    #[test]
    fn sodium_channel_block_prevents_the_regenerative_spike() {
        let (_, peak) = run(1e-5, 0.0);
        assert!(peak < -0.040);
    }
    #[test]
    fn timestep_halving_converges_for_the_same_stimulus() {
        let (coarse, _) = run(1e-5, 1200.0);
        let (fine, _) = run(5e-6, 1200.0);
        let maximum_difference = coarse
            .iter()
            .enumerate()
            .map(|(i, v)| (v - fine[2 * i + 1]).abs())
            .fold(0.0, f64::max);
        assert!(
            maximum_difference < 1e-5,
            "max voltage difference: {maximum_difference}"
        );
    }
    #[test]
    fn failures_leave_voltage_gates_and_time_unchanged() {
        let mut cell = neuron();
        let before = cell.state();
        for (dt, current) in [(-1.0, 0.0), (1e-3, 0.0), (1e-5, f64::NAN), (1e-5, 1e300)] {
            assert!(cell.step(dt, current).is_err());
            assert_eq!(cell.state(), before);
            assert_eq!(cell.time_s(), 0.0);
        }
        assert!(HodgkinHuxley::new(
            Parameters {
                capacitance_f_m2: 0.0,
                ..Parameters::default()
            },
            -0.065
        )
        .is_err());
    }
}
