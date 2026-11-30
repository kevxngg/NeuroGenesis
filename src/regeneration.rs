//! Reversible adenylate kinase: 2 ADP3- <=> ATP4- + AMP2-.
//! Redistributes existing adenylate phosphate bonds; not oxidative metabolism.
use crate::{
    chemistry::{Reaction, Species, Term},
    metabolism::MolarPools,
};

/// Mass-action kinetics. k_forward is m3/(mol s); K = [ATP][AMP]/[ADP]^2.
/// Zero coefficient disables the pathway. Values must be calibrated for any
/// physiological use; the experiments use explicitly synthetic parameters.
#[derive(Debug, Clone, Copy)]
pub struct AdenylateKinase {
    pub forward_m3_mol_s: f64,
    pub equilibrium_ratio: f64,
}

impl Default for AdenylateKinase {
    fn default() -> Self {
        Self {
            forward_m3_mol_s: 0.0,
            equilibrium_ratio: 1.0,
        }
    }
}

impl AdenylateKinase {
    pub fn validate(self) -> Result<(), &'static str> {
        if !self.forward_m3_mol_s.is_finite()
            || self.forward_m3_mol_s < 0.0
            || !self.equilibrium_ratio.is_finite()
            || self.equilibrium_ratio <= 0.0
        {
            return Err("invalid adenylate kinase coefficient or equilibrium ratio");
        }
        Ok(())
    }
    /// Positive net mol/s makes ATP+AMP; negative net rate makes 2 ADP.
    pub fn net_rate_mol_s(
        self,
        pools: MolarPools,
        amp_mol: f64,
        volume_m3: f64,
    ) -> Result<f64, &'static str> {
        self.validate()?;
        pools.validate()?;
        if !amp_mol.is_finite() || amp_mol < 0.0 || !volume_m3.is_finite() || volume_m3 <= 0.0 {
            return Err("invalid AMP amount or kinase compartment volume");
        }
        if self.forward_m3_mol_s == 0.0 {
            return Ok(0.0);
        }
        let adp = pools.adp / volume_m3;
        let atp = pools.atp / volume_m3;
        let amp = amp_mol / volume_m3;
        let rate =
            self.forward_m3_mol_s * (adp * adp - atp * amp / self.equilibrium_ratio) * volume_m3;
        if rate.is_finite() {
            Ok(rate)
        } else {
            Err("adenylate kinase rate overflow")
        }
    }
}

/// This stoichiometry conserves adenine, every isotope and charge. Keep the
/// explicit chemical reaction available for checking the continuous extension.
pub fn balanced_reaction() -> Result<Reaction, &'static str> {
    let atp = Species::new(
        "ATP4-",
        &[(6, 6, 10), (1, 0, 12), (7, 7, 5), (8, 8, 13), (15, 16, 3)],
        -4,
    )?;
    let adp = Species::new(
        "ADP3-",
        &[(6, 6, 10), (1, 0, 12), (7, 7, 5), (8, 8, 10), (15, 16, 2)],
        -3,
    )?;
    let amp = Species::new(
        "AMP2-",
        &[(6, 6, 10), (1, 0, 12), (7, 7, 5), (8, 8, 7), (15, 16, 1)],
        -2,
    )?;
    Reaction::new(
        vec![Term {
            species: adp,
            coefficient: 2,
        }],
        vec![
            Term {
                species: atp,
                coefficient: 1,
            },
            Term {
                species: amp,
                coefficient: 1,
            },
        ],
    )
}

/// (ATP + 0.5 ADP)/(ATP+ADP+AMP), dimensionless. Kinase alone preserves
/// this quantity; it can raise ATP without creating adenylate energy charge.
pub fn energy_charge(pools: MolarPools, amp_mol: f64) -> Result<f64, &'static str> {
    pools.validate()?;
    let total = pools.atp + pools.adp + amp_mol;
    if !amp_mol.is_finite() || amp_mol < 0.0 || !total.is_finite() || total <= 0.0 {
        return Err("energy charge needs a positive finite adenylate pool");
    }
    Ok((pools.atp + 0.5 * pools.adp) / total)
}
