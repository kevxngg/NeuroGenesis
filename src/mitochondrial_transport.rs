//! Finite matrix metabolites, reversible ANT and electroneutral phosphate import.
//! Pi is tracked as HPO4(2-); PiC transfers Pi plus TWO H+ equivalents.
use crate::constants::GAS_CONSTANT_J_MOL_K as R;
use crate::{
    bioenergetics::ProtonBuffer,
    coupled::{FARADAY_C_MOL, HH_SQUID_TEMPERATURE_K},
    metabolism::MolarPools,
    mitochondria::Mitochondria,
};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MatrixPools {
    pub atp: f64,
    pub adp: f64,
    pub phosphate: f64,
    pub water: f64,
    pub protons: f64,
}
impl MatrixPools {
    pub fn as_molar(self) -> MolarPools {
        MolarPools {
            sodium_inside: 0.0,
            sodium_outside: 0.0,
            potassium_inside: 0.0,
            potassium_outside: 0.0,
            atp: self.atp,
            adp: self.adp,
            phosphate: self.phosphate,
            water: self.water,
            protons: self.protons,
        }
    }
    pub fn validate(self) -> Result<(), &'static str> {
        self.as_molar().validate()
    }
}

#[derive(Debug, Clone, Copy)]
pub struct MitochondrialTransport {
    pub mitochondria: Mitochondria,
    pub matrix_volume_m3: f64,
    pub initial: MatrixPools,
    pub matrix_buffer: ProtonBuffer,
    pub ant_max_mol_s: f64,
    pub phosphate_max_mol_s: f64,
    pub nucleotide_scale_mol_m3: f64,
    pub phosphate_scale_mol_m3: f64,
    pub proton_scale_mol_m3: f64,
}
impl Default for MitochondrialTransport {
    fn default() -> Self {
        let v = 2e-16;
        Self {
            mitochondria: Mitochondria {
                protons_per_atp: 8.0 / 3.0,
                ..Mitochondria::default()
            },
            matrix_volume_m3: v,
            initial: MatrixPools {
                atp: 0.0,
                adp: 0.2 * v,
                phosphate: 0.1 * v,
                water: 55000.0 * v,
                protons: 1e-4 * v,
            },
            matrix_buffer: ProtonBuffer {
                total_mol: 20.0 * v,
                ..ProtonBuffer::default()
            },
            ant_max_mol_s: 1e-14,
            phosphate_max_mol_s: 1e-14,
            nucleotide_scale_mol_m3: 0.1,
            phosphate_scale_mol_m3: 0.1,
            proton_scale_mol_m3: 1e-4,
        }
    }
}
#[derive(Debug, Clone, Copy)]
pub struct TransportSnapshot {
    pub matrix: MatrixPools,
    pub matrix_bound_protons_mol: f64,
    /// Positive ANT exports matrix ATP and imports cytosolic ADP.
    pub ant_extent_mol: f64,
    /// Positive PiC imports cytosolic Pi with two IMS proton equivalents.
    pub phosphate_extent_mol: f64,
    pub ant_mol_s: f64,
    pub phosphate_mol_s: f64,
}
impl MitochondrialTransport {
    pub fn validate(self) -> Result<(), &'static str> {
        self.mitochondria.validate()?;
        self.initial.validate()?;
        self.matrix_buffer.validate()?;
        if ![
            self.matrix_volume_m3,
            self.nucleotide_scale_mol_m3,
            self.phosphate_scale_mol_m3,
            self.proton_scale_mol_m3,
        ]
        .iter()
        .all(|v| v.is_finite() && *v > 0.0)
            || ![self.ant_max_mol_s, self.phosphate_max_mol_s]
                .iter()
                .all(|v| v.is_finite() && *v >= 0.0)
            || self.initial.protons <= 0.0
        {
            return Err("invalid mitochondrial transport parameters");
        }
        Ok(())
    }
    /// TCA, NAD oxidation, FAD oxidation, synthesis, leak, ANT, PiC extents (mol).
    pub fn matrix_at(self, e: [f64; 7]) -> Result<(MatrixPools, f64), &'static str> {
        self.matrix_at_redox(e, 0.0, 0.0)
    }
    pub(crate) fn matrix_at_redox(
        self,
        e: [f64; 7],
        mas: f64,
        qox: f64,
    ) -> Result<(MatrixPools, f64), &'static str> {
        self.matrix_at_reactions(e, mas, mas, qox)
    }
    pub(crate) fn matrix_at_reactions(
        self,
        e: [f64; 7],
        mdh2: f64,
        mas: f64,
        qox: f64,
    ) -> Result<(MatrixPools, f64), &'static str> {
        self.validate()?;
        if !mdh2.is_finite() || !mas.is_finite() || !qox.is_finite() || qox < 0.0 {
            return Err("invalid shuttle matrix extents");
        }
        // Synthase extent e[3] is signed only in the reversible mode.
        if e.iter().any(|v| !v.is_finite())
            || e[..3].iter().any(|v| *v < 0.0)
            || (self.mitochondria.reversible_synthase.is_none() && e[3] < 0.0)
        {
            return Err("invalid mitochondrial reaction extents");
        }
        let [t, n, f, s, l, a, p] = e;
        let z = self.mitochondria.transfer(n, f, s, l) - 2.0 * p - mas + 6.0 * qox;
        let mut m = self.initial;
        m.atp += t + s - a;
        m.adp += a - t - s;
        m.phosphate += p - t - s;
        m.water += -2.0 * t + n + f + s + qox;
        let raw_h = m.protons + 2.0 * t - n - s + mdh2 - z;
        let (free, bound) =
            self.matrix_buffer
                .equilibrate(raw_h, self.initial.protons, self.matrix_volume_m3)?;
        m.protons = free;
        m.validate()?;
        Ok((m, bound))
    }
    /// Reversible saturating mass-action law, evaluated with log-sum-exp.
    /// Forward/reverse ratio follows the transport electrochemical affinity.
    pub fn rates(
        self,
        c: MolarPools,
        m: MatrixPools,
        cytosol_volume: f64,
        ims_h_concentration: f64,
        psi: f64,
    ) -> Result<[f64; 2], &'static str> {
        self.validate()?;
        c.validate()?;
        m.validate()?;
        if !cytosol_volume.is_finite()
            || cytosol_volume <= 0.0
            || !ims_h_concentration.is_finite()
            || ims_h_concentration < 0.0
            || !psi.is_finite()
        {
            return Err("invalid transport compartment input");
        }
        let log_c = |amount: f64, volume: f64, scale: f64| -> Result<f64, &'static str> {
            let concentration = amount / volume;
            if !concentration.is_finite() {
                return Err("transport concentration overflow");
            }
            Ok(concentration.ln() - scale.ln())
        };
        let vm = self.matrix_volume_m3;
        let k = self.nucleotide_scale_mol_m3;
        let electrical = FARADAY_C_MOL * psi / (R * HH_SQUID_TEMPERATURE_K);
        if !electrical.is_finite() {
            return Err("transport potential overflow");
        }
        let forward = log_c(m.atp, vm, k)? + log_c(c.adp, cytosol_volume, k)?;
        let reverse = log_c(c.atp, cytosol_volume, k)? + log_c(m.adp, vm, k)?;
        let exchange = |lf: f64, lr: f64, wf: f64, wr: f64| {
            let scale = 0.0_f64.max(lf).max(lr);
            let f = (lf - scale).exp();
            let r = (lr - scale).exp();
            (wf * f - wr * r) / ((-scale).exp() + f + r)
        };
        // Bounded voltage factors preserve wf/wr=exp(F*psi/RT), without
        // exponentially accelerating turnover at extreme voltage.
        let sigmoid = |v: f64| {
            if v >= 0.0 {
                1.0 / (1.0 + (-v).exp())
            } else {
                let e = v.exp();
                e / (1.0 + e)
            }
        };
        let ant = self.ant_max_mol_s
            * exchange(forward, reverse, sigmoid(electrical), sigmoid(-electrical));
        let kh = self.proton_scale_mol_m3;
        let h_ims = ims_h_concentration.ln() - kh.ln();
        let h_matrix = log_c(m.protons, vm, kh)?;
        let pi = self.phosphate_max_mol_s
            * exchange(
                log_c(c.phosphate, cytosol_volume, self.phosphate_scale_mol_m3)? + 2.0 * h_ims,
                log_c(m.phosphate, vm, self.phosphate_scale_mol_m3)? + 2.0 * h_matrix,
                1.0,
                1.0,
            );
        if ![ant, pi].iter().all(|v| v.is_finite()) {
            return Err("transport rate overflow");
        }
        Ok([ant, pi])
    }
}
