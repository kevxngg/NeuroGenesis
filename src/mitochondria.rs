//! Reduced chemiosmosis with a finite intermembrane proton pool.
//! Legacy mode shares matrix/cytosol metabolites; mitochondrial_transport separates them.
use crate::{
    bioenergetics::ProtonBuffer,
    coupled::{FARADAY_C_MOL, HH_SQUID_TEMPERATURE_K},
    metabolism::MolarPools,
    respiration_thermodynamics::RespiratoryPotentials,
    synthase_kinetics::SynthaseKinetics,
    synthase_thermodynamics::ReversibleSynthase,
};

use crate::constants::GAS_CONSTANT_J_MOL_K as R;

#[derive(Debug, Clone, Copy)]
pub struct Mitochondria {
    /// Optional constitutive control; mode0 preserves v0.20 arithmetic.
    pub synthase_kinetics: SynthaseKinetics,
    pub intermembrane_volume_m3: f64,
    pub initial_protons_mol: f64,
    pub buffer: ProtonBuffer,
    /// Total inner-membrane capacitance, F; psi = potential IMS minus matrix.
    pub capacitance_f: f64,
    pub initial_psi_v: f64,
    /// Effective motor plus unresolved transport cost. Default 4 H+/ATP.
    pub protons_per_atp: f64,
    pub synthase_max_mol_s: f64,
    pub leak_mol_s_v: f64,
    /// Effective fixed phosphorylation load, not a measured chemical standard.
    pub phosphorylation_j_mol: f64,
    pub nad_redox_j_mol: f64,
    pub fad_redox_j_mol: f64,
    /// Optional v0.20 mode: matrix phosphorylation potential replaces the fixed
    /// load and the synthase may run backwards. None keeps the legacy gate.
    pub reversible_synthase: Option<ReversibleSynthase>,
    /// Optional v0.22 mode: NADH (and optionally GPS quinol) respiration gated by
    /// real redox potentials of matrix NAD, O2 and H+; None keeps fixed energies.
    pub respiratory_potentials: Option<RespiratoryPotentials>,
}
impl Default for Mitochondria {
    fn default() -> Self {
        Self {
            synthase_kinetics: SynthaseKinetics::MassAction,
            intermembrane_volume_m3: 1e-16,
            initial_protons_mol: 1e-20,
            buffer: ProtonBuffer {
                total_mol: 2e-15,
                ..ProtonBuffer::default()
            },
            capacitance_f: 1e-11,
            initial_psi_v: 0.0,
            protons_per_atp: 4.0,
            synthase_max_mol_s: 5e-15,
            leak_mol_s_v: 1e-16,
            phosphorylation_j_mol: 50000.0,
            nad_redox_j_mol: 220000.0,
            fad_redox_j_mol: 140000.0,
            reversible_synthase: None,
            respiratory_potentials: None,
        }
    }
}
#[derive(Debug, Clone, Copy)]
pub struct MitochondrialSnapshot {
    pub protons_mol: f64,
    pub bound_protons_mol: f64,
    /// Net IMS proton change (free + buffered). With optional outer transport,
    /// inner-membrane H transfer = this value - outer.proton_extent_mol.
    /// This must not be used as the electrical charge of the inner capacitor.
    pub transferred_protons_mol: f64,
    pub transferred_charge_mol: f64,
    pub psi_v: f64,
    pub proton_motive_force_v: f64,
    pub atp_mol: f64,
    pub synthase_mol_s: f64,
    /// Signed passive proton return IMS -> matrix.
    pub leak_mol_s: f64,
    pub leak_extent_mol: f64,
    pub nad_drive: f64,
    pub fad_drive: f64,
    /// Gate of glycerol-phosphate quinol oxidation; equals fad_drive unless the
    /// optional real Q/QH2 gate is selected.
    pub quinol_drive: f64,
}
impl Mitochondria {
    pub fn validate(self) -> Result<(), &'static str> {
        if self.synthase_kinetics != SynthaseKinetics::MassAction
            && self.reversible_synthase.is_none()
        {
            return Err("kinetic controls require explicit matrix thermodynamics");
        }
        if self.synthase_kinetics == SynthaseKinetics::LegacyFixedDiagnostic
            && self.phosphorylation_j_mol != 50000.0
        {
            return Err("fixed diagnostic requires the documented 50 kJ/mol load");
        }
        self.buffer.validate()?;
        if let Some(model) = self.reversible_synthase {
            model.validate()?;
        }
        if let Some(model) = self.respiratory_potentials {
            model.validate()?;
        }
        if ![
            self.intermembrane_volume_m3,
            self.initial_protons_mol,
            self.capacitance_f,
            self.protons_per_atp,
            self.phosphorylation_j_mol,
            self.nad_redox_j_mol,
            self.fad_redox_j_mol,
        ]
        .iter()
        .all(|v| v.is_finite() && *v > 0.0)
            || ![self.synthase_max_mol_s, self.leak_mol_s_v]
                .iter()
                .all(|v| v.is_finite() && *v >= 0.0)
            || !self.initial_psi_v.is_finite()
        {
            return Err("invalid mitochondrial parameters");
        }
        Ok(())
    }
    pub fn transfer(self, n: f64, f: f64, synthesis: f64, leak: f64) -> f64 {
        10.0 * n + 6.0 * f - self.protons_per_atp * synthesis - leak
    }
    pub fn measure(
        self,
        p: MolarPools,
        volume: f64,
        e: [f64; 4],
    ) -> Result<MitochondrialSnapshot, &'static str> {
        if self.reversible_synthase.is_some() {
            // Shared cytosol/matrix pools cannot supply a matrix phosphorylation
            // potential, and n=4 there includes unresolved transport cost.
            return Err("reversible synthase requires explicit matrix transport");
        }
        if self.respiratory_potentials.is_some() {
            // Real NAD redox potentials need the separate matrix NAD/NADH pools.
            return Err("respiratory potentials require explicit matrix transport");
        }
        let [n, f, s, l] = e;
        let z = self.transfer(n, f, s, l);
        self.measure_transfers(p, volume, e, z, z)
    }
    /// Distinguish proton movement from charge when ANT and PiC are explicit.
    pub(crate) fn measure_transfers(
        self,
        p: MolarPools,
        volume: f64,
        e: [f64; 4],
        z: f64,
        charge: f64,
    ) -> Result<MitochondrialSnapshot, &'static str> {
        self.validate()?;
        p.validate()?;
        if !volume.is_finite()
            || volume <= 0.0
            || p.protons <= 0.0
            || e.iter().any(|v| !v.is_finite())
            || e[..2].iter().any(|v| *v < 0.0)
            || (self.reversible_synthase.is_none() && e[2] < 0.0)
        {
            return Err("invalid chemiosmotic state");
        }
        let [_, _, s, l] = e;
        let (h, bound) = self.buffer.equilibrate(
            self.initial_protons_mol + z,
            self.initial_protons_mol,
            self.intermembrane_volume_m3,
        )?;
        if h <= 0.0 {
            return Err("intermembrane protons depleted");
        }
        let psi = self.initial_psi_v + FARADAY_C_MOL * charge / self.capacitance_f;
        let pmf = psi
            + R * HH_SQUID_TEMPERATURE_K / FARADAY_C_MOL
                * ((h / self.intermembrane_volume_m3).ln() - (p.protons / volume).ln());
        // Forward-only affinity gates; no ATP production below effective load.
        let drive = |energy: f64| {
            if energy <= 0.0 {
                0.0
            } else {
                -(-energy / (R * HH_SQUID_TEMPERATURE_K)).exp_m1()
            }
        };
        let sat = |amount: f64, half: f64| amount / (amount + half * volume);
        let synth = match self.reversible_synthase {
            Some(model) => {
                self.synthase_kinetics
                    .rate(
                        model,
                        self.synthase_max_mol_s,
                        self.protons_per_atp,
                        p,
                        volume,
                        h / self.intermembrane_volume_m3,
                        psi,
                        HH_SQUID_TEMPERATURE_K,
                    )?
                    .net_mol_s
            }
            None => {
                self.synthase_max_mol_s * sat(p.adp, 0.1) * sat(p.phosphate, 0.1) * h
                    / (h + 1e-6 * self.intermembrane_volume_m3)
                    * sat(p.protons, 1e-6)
                    * drive(self.protons_per_atp * FARADAY_C_MOL * pmf - self.phosphorylation_j_mol)
            }
        };
        let donor = if pmf >= 0.0 {
            h / self.intermembrane_volume_m3
        } else {
            p.protons / volume
        };
        let leak = self.leak_mol_s_v * pmf * donor / (donor + 1e-6);
        let result = MitochondrialSnapshot {
            protons_mol: h,
            bound_protons_mol: bound,
            transferred_protons_mol: z,
            transferred_charge_mol: charge,
            psi_v: psi,
            proton_motive_force_v: pmf,
            atp_mol: s,
            synthase_mol_s: synth,
            leak_mol_s: leak,
            leak_extent_mol: l,
            nad_drive: drive(self.nad_redox_j_mol - 10.0 * FARADAY_C_MOL * pmf),
            fad_drive: drive(self.fad_redox_j_mol - 6.0 * FARADAY_C_MOL * pmf),
            quinol_drive: drive(self.fad_redox_j_mol - 6.0 * FARADAY_C_MOL * pmf),
        };
        if ![
            z,
            h,
            bound,
            psi,
            pmf,
            synth,
            leak,
            result.nad_drive,
            result.fad_drive,
        ]
        .iter()
        .all(|v| v.is_finite())
        {
            return Err("chemiosmotic overflow");
        }
        Ok(result)
    }
}
