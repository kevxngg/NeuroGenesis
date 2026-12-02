//! Respiratory gates from real redox potentials (v0.22, optional).
//!
//! Lumped NADH oxidation (complexes I+III+IV), 10 H+ pumped matrix -> IMS:
//!   NADH + H+_m + 1/2 O2 -> NAD+ + H2O
//!   dG = dG0' + RT ln( [NAD+] a_w / ([NADH] ([H+]_m/H_ref) a_O2^(1/2)) )
//!   dG0' = -2F (E0'(O2/H2O) - E0'(NAD+/NADH))
//!   A = -dG - 10 F pmf
//! Glycerol-phosphate quinol oxidation (complexes III+IV), 6 H+ pumped:
//!   QH2 + 1/2 O2 -> Q + H2O   (no net free proton)
//!   dG = -2F (E0'(O2/H2O) - E0'(Q/QH2)) + RT ln( [Q] a_w / ([QH2] a_O2^(1/2)) )
//!   A = -dG - 6 F pmf
//! E0' at pH 7 from Thauer, Jungermann & Decker 1977 (Bacteriol Rev 41:100,
//! Table 5): NAD/NADH -320 mV, ubiquinone ox/red +113 mV, O2/H2O +818 mV with
//! O2 as gas (consistent with IUPAC-IUBMB 2010, O2(g)/H2O 0.81 V). Dissolved O2
//! is converted to an equivalent partial pressure with Henry's law
//! (Sander 2023 compilation; Rettich et al. 2000: Hcp = 1.3e-5 mol m^-3 Pa^-1 at
//! 298.15 K, d ln H/d(1/T) = 1500 K): a_O2 = ([O2]/Hcp(T)) / p0.
//! The gates are forward-only: drive = 1 - exp(-A/RT) for A > 0, otherwise 0
//! (complex IV does not run backwards); flux never opposes its affinity.
//! Potentials are 25 C values used at the model temperature without enthalpy
//! correction; no Mg/activity coefficients; FADH2 keeps its fixed gate because
//! flavoprotein potentials can differ from free flavin by up to 200 mV (Thauer).
use crate::coupled::FARADAY_C_MOL;

use crate::constants::GAS_CONSTANT_J_MOL_K as R;
const WATER: f64 = 55000.0;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RespiratoryPotentials {
    pub nad_e0_v: f64,
    pub o2_e0_v: f64,
    pub ubiquinone_e0_v: f64,
    /// pH reference of the transformed potentials, mol/m3 (pH 7).
    pub reference_h_mol_m3: f64,
    /// O2 Henry solubility at 298.15 K, mol m^-3 Pa^-1, and d ln H/d(1/T), K.
    pub o2_henry_298_mol_m3_pa: f64,
    pub o2_henry_temperature_k: f64,
    /// Gas standard state of the O2/H2O potential, Pa (1 atm).
    pub standard_pressure_pa: f64,
    /// Also gate glycerol-phosphate quinol oxidation by real Q/QH2 potentials.
    pub real_quinol_gate: bool,
}

impl RespiratoryPotentials {
    pub fn thauer_reference() -> Self {
        Self {
            nad_e0_v: -0.320,
            o2_e0_v: 0.818,
            ubiquinone_e0_v: 0.113,
            reference_h_mol_m3: 1e-4,
            o2_henry_298_mol_m3_pa: 1.3e-5,
            o2_henry_temperature_k: 1500.0,
            standard_pressure_pa: 101325.0,
            real_quinol_gate: false,
        }
    }

    pub fn validate(self) -> Result<(), &'static str> {
        if ![self.nad_e0_v, self.o2_e0_v, self.ubiquinone_e0_v]
            .iter()
            .all(|v| v.is_finite())
            || ![
                self.reference_h_mol_m3,
                self.o2_henry_298_mol_m3_pa,
                self.standard_pressure_pa,
            ]
            .iter()
            .all(|v| v.is_finite() && *v > 0.0)
            || !self.o2_henry_temperature_k.is_finite()
        {
            return Err("invalid respiratory potentials");
        }
        Ok(())
    }

    pub fn nadh_standard_j_mol(self) -> f64 {
        -2.0 * FARADAY_C_MOL * (self.o2_e0_v - self.nad_e0_v)
    }

    pub fn quinol_standard_j_mol(self) -> f64 {
        -2.0 * FARADAY_C_MOL * (self.o2_e0_v - self.ubiquinone_e0_v)
    }

    pub fn o2_henry_mol_m3_pa(self, temperature_k: f64) -> f64 {
        self.o2_henry_298_mol_m3_pa
            * (self.o2_henry_temperature_k * (1.0 / temperature_k - 1.0 / 298.15)).exp()
    }

    /// ln a_O2 for a dissolved concentration (mol/m3); -inf at zero.
    fn ln_o2_activity(self, o2_mol_m3: f64, temperature_k: f64) -> f64 {
        if o2_mol_m3 == 0.0 {
            f64::NEG_INFINITY
        } else {
            (o2_mol_m3 / (self.o2_henry_mol_m3_pa(temperature_k) * self.standard_pressure_pa)).ln()
        }
    }

    /// Synthesis-direction affinity of lumped NADH respiration, J/mol.
    /// None for invalid inputs; +/-inf when a reactant or product is absent.
    #[allow(clippy::too_many_arguments)]
    pub fn nadh_affinity_j_mol(
        self,
        nad_mol_m3: f64,
        nadh_mol_m3: f64,
        o2_mol_m3: f64,
        matrix_h_mol_m3: f64,
        water_mol_m3: f64,
        pmf_v: f64,
        temperature_k: f64,
    ) -> Option<f64> {
        if self.validate().is_err()
            || ![
                nad_mol_m3,
                nadh_mol_m3,
                o2_mol_m3,
                matrix_h_mol_m3,
                water_mol_m3,
            ]
            .iter()
            .all(|v| v.is_finite() && *v >= 0.0)
            || !pmf_v.is_finite()
            || !temperature_k.is_finite()
            || temperature_k <= 0.0
        {
            return None;
        }
        // Forward reactants absent -> no driving force in the forward direction.
        if nadh_mol_m3 == 0.0 || o2_mol_m3 == 0.0 || matrix_h_mol_m3 == 0.0 {
            return Some(f64::NEG_INFINITY);
        }
        if nad_mol_m3 == 0.0 || water_mol_m3 == 0.0 {
            return Some(f64::INFINITY);
        }
        let rt = R * temperature_k;
        // Difference of logarithms: the NAD+/NADH ratio itself cannot underflow.
        let ln_q =
            nad_mol_m3.ln() - nadh_mol_m3.ln() - (matrix_h_mol_m3 / self.reference_h_mol_m3).ln()
                + (water_mol_m3 / WATER).ln()
                - 0.5 * self.ln_o2_activity(o2_mol_m3, temperature_k);
        let a = -(self.nadh_standard_j_mol() + rt * ln_q) - 10.0 * FARADAY_C_MOL * pmf_v;
        a.is_finite().then_some(a)
    }

    /// Affinity of glycerol-phosphate quinol oxidation by O2, J/mol.
    pub fn quinol_affinity_j_mol(
        self,
        q_mol_m3: f64,
        qh2_mol_m3: f64,
        o2_mol_m3: f64,
        water_mol_m3: f64,
        pmf_v: f64,
        temperature_k: f64,
    ) -> Option<f64> {
        if self.validate().is_err()
            || ![q_mol_m3, qh2_mol_m3, o2_mol_m3, water_mol_m3]
                .iter()
                .all(|v| v.is_finite() && *v >= 0.0)
            || !pmf_v.is_finite()
            || !temperature_k.is_finite()
            || temperature_k <= 0.0
        {
            return None;
        }
        if qh2_mol_m3 == 0.0 || o2_mol_m3 == 0.0 {
            return Some(f64::NEG_INFINITY);
        }
        if q_mol_m3 == 0.0 || water_mol_m3 == 0.0 {
            return Some(f64::INFINITY);
        }
        let rt = R * temperature_k;
        let ln_q = q_mol_m3.ln() - qh2_mol_m3.ln() + (water_mol_m3 / WATER).ln()
            - 0.5 * self.ln_o2_activity(o2_mol_m3, temperature_k);
        let a = -(self.quinol_standard_j_mol() + rt * ln_q) - 6.0 * FARADAY_C_MOL * pmf_v;
        a.is_finite().then_some(a)
    }

    /// Forward-only gate in [0, 1]; zero at or beyond static head (A <= 0).
    pub fn drive(self, affinity_j_mol: Option<f64>, temperature_k: f64) -> f64 {
        match affinity_j_mol {
            Some(a) if a > 0.0 => -(-a / (R * temperature_k)).exp_m1(),
            _ => 0.0,
        }
    }
}
