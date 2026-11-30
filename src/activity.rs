//! Finite electrode protocols and observations, never concentration resets.
use crate::coupled::FARADAY_C_MOL;

/// Non-overlapping rectangular pulses, indexed by integration intervals.
/// Use dt chosen before construction; step i applies on [i*dt,(i+1)*dt).
#[derive(Debug, Clone, Copy)]
pub struct PulseTrain {
    start: usize,
    width: usize,
    period: usize,
    count: usize,
    amplitude_a_m2: f64,
    end: usize,
}
impl PulseTrain {
    pub fn new(
        start: usize,
        width: usize,
        period: usize,
        count: usize,
        amplitude_a_m2: f64,
    ) -> Result<Self, &'static str> {
        if width == 0 || period < width || count == 0 || !amplitude_a_m2.is_finite() {
            return Err("finite amplitude, positive non-overlapping pulses required");
        }
        let end = (count - 1)
            .checked_mul(period)
            .and_then(|offset| start.checked_add(offset))
            .and_then(|last| last.checked_add(width))
            .ok_or("pulse index overflow")?;
        Ok(Self {
            start,
            width,
            period,
            count,
            amplitude_a_m2,
            end,
        })
    }
    pub fn current_at(self, step: usize) -> f64 {
        if step < self.start || step >= self.end {
            return 0.0;
        }
        let elapsed = step - self.start;
        if elapsed / self.period < self.count && elapsed % self.period < self.width {
            self.amplitude_a_m2
        } else {
            0.0
        }
    }
    pub fn end_step(self) -> usize {
        self.end
    }
}

/// Absolute deviation recovery relative to a time-matched resting trajectory.
/// Negative fractions mean worsening. Crossing is explicit; no clipping.
#[derive(Debug, Clone, Copy)]
pub struct Recovery {
    pub fraction: Option<f64>,
    pub crossed_baseline: bool,
}
impl Recovery {
    pub fn new(
        stop_deviation: f64,
        end_deviation: f64,
        resolution: f64,
    ) -> Result<Self, &'static str> {
        if ![stop_deviation, end_deviation, resolution]
            .iter()
            .all(|x| x.is_finite())
            || resolution < 0.0
        {
            return Err("finite deviations and nonnegative resolution required");
        }
        let fraction = if stop_deviation.abs() > resolution {
            let fraction = 1.0 - end_deviation.abs() / stop_deviation.abs();
            if !fraction.is_finite() {
                return Err("recovery ratio overflow");
            }
            Some(fraction)
        } else {
            None
        };
        Ok(Self {
            fraction,
            crossed_baseline: stop_deviation != 0.0
                && end_deviation != 0.0
                && stop_deviation.is_sign_negative() != end_deviation.is_sign_negative(),
        })
    }
}

/// Reversible electrochemical work to export 3 Na and import 2 K, per mol cycles.
/// Ideal solutions at the Nernst potentials' temperature; Vm=inside-outside.
/// Diagnostic only: existing forward saturation pump has no affinity gate.
/// Does not include ATP chemistry or claim whole-cell energy conservation.
pub fn pump_transport_work_j_mol(ena_v: f64, ek_v: f64, vm_v: f64) -> Result<f64, &'static str> {
    let work = FARADAY_C_MOL * (3.0 * ena_v - 2.0 * ek_v - vm_v);
    if [ena_v, ek_v, vm_v, work].iter().all(|x| x.is_finite()) {
        Ok(work)
    } else {
        Err("nonfinite ion transport work")
    }
}
