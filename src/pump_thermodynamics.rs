//! Conditional thermodynamics and basal inverse calculation, not a fitted Post-Albers scheme.
pub use crate::constants::GAS_CONSTANT_J_MOL_K as R;
use crate::{
    coupled::{
        CoupledParameters, Geometry, InitialConditions, FARADAY_C_MOL, HH_SQUID_TEMPERATURE_K,
    },
    electrochemistry::IonGradient,
    membrane::{HodgkinHuxley, Parameters},
    metabolism::MolarPools,
};
const STANDARD: f64 = 1000.0; // 1 mol/L in mol/m3, never 1 mM.

#[derive(Debug, Clone, Copy)]
pub struct ReversiblePump {
    pub capacity_mol_m2_s: f64,
    /// Conditional transformed standard at reference H; Mg binding is unresolved.
    pub standard_hydrolysis_j_mol: f64,
    pub reference_h_mol_m3: f64,
    pub sodium_scale_mol_m3: f64,
    pub potassium_scale_mol_m3: f64,
    pub atp_scale_mol_m3: f64,
}
#[derive(Debug, Clone, Copy)]
pub struct PumpState {
    pub forward_mol_m2_s: f64,
    pub reverse_mol_m2_s: f64,
    pub net_mol_m2_s: f64,
    /// Undefined at a zero directional substrate product (no finite log ratio).
    pub affinity_j_mol: Option<f64>,
}
impl ReversiblePump {
    /// Demonstration assumptions, NOT a measured 6.3 C parameter profile.
    pub fn conditional_reference() -> Self {
        Self {
            capacity_mol_m2_s: 1e-6,
            standard_hydrolysis_j_mol: -30500.0,
            reference_h_mol_m3: 1e-4,
            sodium_scale_mol_m3: 10.0,
            potassium_scale_mol_m3: 2.0,
            atp_scale_mol_m3: 0.001,
        }
    }
    pub fn validate(self) -> Result<(), &'static str> {
        if !self.capacity_mol_m2_s.is_finite()
            || self.capacity_mol_m2_s < 0.0
            || !self.standard_hydrolysis_j_mol.is_finite()
            || ![
                self.reference_h_mol_m3,
                self.sodium_scale_mol_m3,
                self.potassium_scale_mol_m3,
                self.atp_scale_mol_m3,
            ]
            .iter()
            .all(|x| x.is_finite() && *x > 0.0)
        {
            return Err("invalid conditional pump parameters");
        }
        Ok(())
    }
    pub fn measure(
        self,
        p: MolarPools,
        g: Geometry,
        vm: f64,
        t: f64,
    ) -> Result<PumpState, &'static str> {
        self.validate()?;
        p.validate()?;
        if ![g.inside_volume_m3, g.outside_volume_m3, t]
            .iter()
            .all(|v| v.is_finite() && *v > 0.0)
            || !vm.is_finite()
            || vm.abs() > 0.2
        {
            return Err("invalid pump geometry/voltage/temperature");
        }
        let concentration = |a: f64, v: f64| -> Result<f64, &'static str> {
            let c = a / v;
            if !c.is_finite() || (a > 0.0 && c == 0.0) {
                Err("unresolvable pump concentration")
            } else {
                Ok(c)
            }
        };
        let ln = |x: f64| if x == 0.0 { f64::NEG_INFINITY } else { x.ln() };
        let lc = |a: f64, v: f64| -> Result<f64, &'static str> {
            Ok(ln(concentration(a, v)?) - STANDARD.ln())
        };
        let vi = g.inside_volume_m3;
        let vo = g.outside_volume_m3;
        let norm = 3.0 * (self.sodium_scale_mol_m3.ln() - STANDARD.ln())
            + 2.0 * (self.potassium_scale_mol_m3.ln() - STANDARD.ln())
            + self.atp_scale_mol_m3.ln()
            - STANDARD.ln();
        let rt = R * t;
        if !rt.is_finite() || rt <= 0.0 {
            return Err("unresolvable thermal energy");
        }
        let bias = (self.standard_hydrolysis_j_mol - FARADAY_C_MOL * vm) / rt;
        if !bias.is_finite() || !norm.is_finite() {
            return Err("pump thermodynamic overflow");
        }
        let forward = 3.0 * lc(p.sodium_inside, vi)?
            + 2.0 * lc(p.potassium_outside, vo)?
            + lc(p.atp, vi)?
            + ln(concentration(p.water, vi)?)
            - 55000.0_f64.ln()
            - norm;
        let reverse = 3.0 * lc(p.sodium_outside, vo)?
            + 2.0 * lc(p.potassium_inside, vi)?
            + lc(p.adp, vi)?
            + lc(p.phosphate, vi)?
            + ln(concentration(p.protons, vi)?)
            - self.reference_h_mol_m3.ln()
            + bias
            - norm;
        // Preserve the previous forward substrate saturations in the irreversible
        // limit. The same positive denominator serves both one-way fluxes, so
        // their ratio is still exp(affinity/RT). Backflow is bounded by capacity.
        let softplus = |x: f64| {
            if x > 0.0 {
                x + (-x).exp().ln_1p()
            } else {
                x.exp().ln_1p()
            }
        };
        let ln_na = lc(p.sodium_inside, vi)? + STANDARD.ln() - self.sodium_scale_mol_m3.ln();
        let ln_k = lc(p.potassium_outside, vo)? + STANDARD.ln() - self.potassium_scale_mol_m3.ln();
        let ln_atp = lc(p.atp, vi)? + STANDARD.ln() - self.atp_scale_mol_m3.ln();
        let ln_water = ln(concentration(p.water, vi)?);
        // water/(water+1 mol/m3) is inherited from the legacy water half constant.
        let log_df =
            3.0 * softplus(ln_na) + 2.0 * softplus(ln_k) + softplus(ln_atp) + softplus(ln_water)
                - 55000.0_f64.ln();
        let shift = log_df.max(reverse);
        let v = (reverse - shift).exp();
        let denominator = (log_df - shift).exp() + v;
        let log_capacity = ln(self.capacity_mol_m2_s);
        let f = (log_capacity + (forward - shift) - denominator.ln()).exp();
        let b = (log_capacity + (reverse - shift) - denominator.ln()).exp();
        // Avoid cancelling large capacity-scaled directional fluxes at stall,
        // and avoid underflowing an intermediate before multiplying capacity.
        let net = if forward == reverse {
            0.0
        } else {
            let difference = (forward - reverse).abs();
            let fraction = -(-difference).exp_m1();
            let magnitude = (log_capacity + (forward.max(reverse) - shift) - denominator.ln()
                + fraction.ln())
            .exp();
            if forward > reverse {
                magnitude
            } else {
                -magnitude
            }
        };
        let affinity = if forward.is_finite() && reverse.is_finite() {
            let a = rt * (forward - reverse);
            if !a.is_finite() {
                return Err("pump affinity overflow");
            }
            Some(a)
        } else {
            None
        };
        if ![f, b, net].iter().all(|x| x.is_finite()) {
            return Err("pump rate overflow");
        }
        Ok(PumpState {
            forward_mol_m2_s: f,
            reverse_mol_m2_s: b,
            net_mol_m2_s: net,
            affinity_j_mol: affinity,
        })
    }
}

#[derive(Debug, Clone, Copy)]
pub struct PumpModel {
    pub kinetics: ReversiblePump,
    pub sodium_background_s_m2: f64,
    pub potassium_background_s_m2: f64,
}
impl PumpModel {
    pub fn validate(self) -> Result<(), &'static str> {
        self.kinetics.validate()?;
        if ![self.sodium_background_s_m2, self.potassium_background_s_m2]
            .iter()
            .all(|x| x.is_finite() && *x >= 0.0)
        {
            return Err("invalid passive background conductance");
        }
        Ok(())
    }
}
#[derive(Debug, Clone, Copy)]
pub struct BasalFit {
    pub initial: InitialConditions,
    pub model: PumpModel,
    pub pump_current_a_m2: f64,
}

/// Which chloride inventory is changed so that the initial ECl equals Vm.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ChlorideClosure {
    /// v0.17 behaviour: raise extracellular Cl. With the activity fixture this
    /// leaves about 180 mM more permeant anions than cations outside.
    Extracellular,
    /// Lower intracellular Cl and keep the extracellular composition unchanged;
    /// the intracellular deficit is attributed to impermeant anions.
    Intracellular,
}

/// Conditional species-wise closure; potassium background is a free family parameter.
/// This solves constraints, not observed kinetic data. No runtime resetting occurs.
/// Kept for v0.17 reproducibility: equivalent to `ChlorideClosure::Extracellular`.
pub fn calibrate_basal(
    p: CoupledParameters,
    g: Geometry,
    initial: InitialConditions,
    kinetics: ReversiblePump,
    potassium_background_s_m2: f64,
) -> Result<BasalFit, &'static str> {
    calibrate_basal_with(
        p,
        g,
        initial,
        kinetics,
        potassium_background_s_m2,
        ChlorideClosure::Extracellular,
    )
}

/// Same Na/K closure as `calibrate_basal`, with an explicit chloride choice.
pub fn calibrate_basal_with(
    p: CoupledParameters,
    g: Geometry,
    mut initial: InitialConditions,
    mut kinetics: ReversiblePump,
    potassium_background_s_m2: f64,
    chloride: ChlorideClosure,
) -> Result<BasalFit, &'static str> {
    initial.pools.validate()?;
    kinetics.validate()?;
    if ![g.inside_volume_m3, g.outside_volume_m3, g.area_m2]
        .iter()
        .all(|x| x.is_finite() && *x > 0.0)
        || !potassium_background_s_m2.is_finite()
        || potassium_background_s_m2 < 0.0
        || !initial.chloride_inside_mol.is_finite()
        || initial.chloride_inside_mol <= 0.0
    {
        return Err("invalid basal reference");
    }
    let ena = IonGradient::new(
        1,
        initial.pools.sodium_inside / g.inside_volume_m3,
        initial.pools.sodium_outside / g.outside_volume_m3,
    )?
    .nernst_v(HH_SQUID_TEMPERATURE_K)?;
    let ek = IonGradient::new(
        1,
        initial.pools.potassium_inside / g.inside_volume_m3,
        initial.pools.potassium_outside / g.outside_volume_m3,
    )?
    .nernst_v(HH_SQUID_TEMPERATURE_K)?;
    let vm = initial.voltage_v;
    let hh = HodgkinHuxley::new(
        Parameters {
            capacitance_f_m2: p.capacitance_f_m2,
            sodium_s_m2: p.sodium_s_m2,
            potassium_s_m2: p.potassium_s_m2,
            leak_s_m2: p.chloride_s_m2,
            sodium_reversal_v: ena,
            potassium_reversal_v: ek,
            leak_reversal_v: vm,
        },
        vm,
    )?;
    let current = (hh.currents().potassium_a_m2 + potassium_background_s_m2 * (vm - ek)) / 2.0;
    let sodium_background = (-3.0 * current - hh.currents().sodium_a_m2) / (vm - ena);
    if !current.is_finite()
        || current <= 0.0
        || !sodium_background.is_finite()
        || sodium_background < 0.0
    {
        return Err("basal closure requires infeasible pump/leak");
    }
    kinetics.capacity_mol_m2_s = 1.0;
    let rate = kinetics
        .measure(initial.pools, g, vm, HH_SQUID_TEMPERATURE_K)?
        .net_mol_m2_s;
    if rate <= 0.0 {
        return Err("ATP chemical affinity cannot support basal outward pumping");
    }
    kinetics.capacity_mol_m2_s = current / FARADAY_C_MOL / rate;
    if !kinetics.capacity_mol_m2_s.is_finite() || kinetics.capacity_mol_m2_s <= 0.0 {
        return Err("unresolvable fitted pump capacity");
    }
    // Derive chloride equilibrium as initial boundary condition, not a time-dependent clamp.
    // For Cl- (z=-1), ECl=Vm requires [Cl]o/[Cl]i = exp(-F Vm/RT).
    let ratio = (-FARADAY_C_MOL * vm / (R * HH_SQUID_TEMPERATURE_K)).exp();
    match chloride {
        ChlorideClosure::Extracellular => {
            initial.chloride_outside_mol =
                initial.chloride_inside_mol * g.outside_volume_m3 / g.inside_volume_m3 * ratio;
        }
        ChlorideClosure::Intracellular => {
            initial.chloride_inside_mol =
                initial.chloride_outside_mol * g.inside_volume_m3 / g.outside_volume_m3 / ratio;
        }
    }
    if ![initial.chloride_outside_mol, initial.chloride_inside_mol]
        .iter()
        .all(|x| x.is_finite() && *x > 0.0)
    {
        return Err("unresolvable basal chloride reference");
    }
    let model = PumpModel {
        kinetics,
        sodium_background_s_m2: sodium_background,
        potassium_background_s_m2,
    };
    model.validate()?;
    Ok(BasalFit {
        initial,
        model,
        pump_current_a_m2: current,
    })
}
