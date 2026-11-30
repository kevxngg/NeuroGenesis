//! Partial assay profiles, not calibrated neuronal physiology.
//! Optional MDH2 uses porcine heart; GOT1/2 use human recombinant assays.
//! MDH1/GPD1 use human liver.
//! MDH1 affinities/direction ratio: Crow 1983. GPD1: Mydy 2019/Cristobal 2024.
use crate::shuttle_enzymes::ShuttleEnzymes;

/// Reversible ordered Bi Bi kinetics (SBML Level 1 v2, ordbbr).
/// A=NADH, B=OAA or carbonyl DHAP, P=malate or G3P, Q=NAD.
/// All binding constants mol/m3. Rates normalized to forward capacity.
#[derive(Debug, Clone, Copy)]
pub struct OrderedBiBi {
    pub ka: f64,
    pub kb: f64,
    pub kp: f64,
    pub kq: f64,
    pub kia: f64,
    pub kib: f64,
    pub kip: f64,
    pub kiq: f64,
    pub reverse_forward_capacity_ratio: f64,
    pub reference_h_mol_m3: f64,
}
impl OrderedBiBi {
    pub fn validate(self) -> Result<(), &'static str> {
        if [
            self.ka,
            self.kb,
            self.kp,
            self.kq,
            self.kia,
            self.kib,
            self.kip,
            self.kiq,
            self.reverse_forward_capacity_ratio,
            self.reference_h_mol_m3,
        ]
        .iter()
        .all(|v| v.is_finite() && *v > 0.0)
        {
            Ok(())
        } else {
            Err("invalid ordered assay parameters")
        }
    }
    /// Haldane product/substrate equilibrium ratio at the reference pH.
    pub fn equilibrium_ratio(self) -> Result<f64, &'static str> {
        self.validate()?;
        let k = ((self.kiq.ln() + self.kp.ln())
            - (self.reverse_forward_capacity_ratio.ln() + self.kia.ln() + self.kb.ln()))
        .exp();
        if k.is_finite() && k > 0.0 {
            Ok(k)
        } else {
            Err("assay equilibrium overflow")
        }
    }
    /// pH extension A_effective=A*H/H_ref is an assumption away from the assay.
    /// Log-sum-exp avoids overflowing concentration products and includes zeros.
    pub fn fraction(self, concentrations: [f64; 4], h: f64) -> Result<f64, &'static str> {
        self.validate()?;
        if concentrations.iter().any(|v| !v.is_finite() || *v < 0.0) || !h.is_finite() || h < 0.0 {
            return Err("invalid assay concentrations");
        }
        let [a, b, p, q] = concentrations.map(f64::ln);
        let a = a + h.ln() - self.reference_h_mol_m3.ln();
        let (ka, kb, kp, kq, kia, kib, kip, kiq) = (
            self.ka.ln(),
            self.kb.ln(),
            self.kp.ln(),
            self.kq.ln(),
            self.kia.ln(),
            self.kib.ln(),
            self.kip.ln(),
            self.kiq.ln(),
        );
        let forward = a + b - kia - kb;
        let reverse = p + q - kiq - kp;
        let terms = [
            0.0,
            a - kia,
            ka + b - kia - kb,
            forward,
            forward + p - kip,
            kq + p - kiq - kp,
            kq + a + p - kia - kiq - kp,
            q - kiq,
            ka + b + q - kia - kb - kiq,
            reverse,
            b + reverse - kib,
        ];
        let scale = terms.into_iter().fold(0.0_f64, f64::max);
        let denominator = terms.into_iter().map(|t| (t - scale).exp()).sum::<f64>();
        let rate = ((forward - scale).exp()
            - self.reverse_forward_capacity_ratio * (reverse - scale).exp())
            / denominator;
        if rate.is_finite() {
            Ok(rate)
        } else {
            Err("ordered assay rate overflow")
        }
    }
}
#[derive(Debug, Clone, Copy)]
pub struct EnzymeCalibration {
    /// Also supplies an inverse shape proxy for MDH2, not MDH2 measurements.
    pub mdh1: OrderedBiBi,
    /// None retains the v0.12 inverse-MDH1 control. Some uses porcine-heart MDH.
    pub mdh2: Option<crate::mdh2::Mdh2>,
    pub gpd1: OrderedBiBi,
    pub got1: Option<crate::got::Got>,
    pub got2: Option<crate::got::Got>,
    pub gpd1_forward_turnover_per_s: f64,
    pub dhap_reactive_fraction: f64,
}
impl EnzymeCalibration {
    pub fn human_liver() -> Self {
        // Crow Table III average values, uM -> mol/m3 (multiply by 0.001).
        let mdh1 = OrderedBiBi {
            ka: 0.0168,
            kb: 0.051,
            kp: 0.770,
            kq: 0.042,
            kia: 0.0036,
            kib: 0.068,
            kip: 10.700,
            kiq: 0.500,
            reverse_forward_capacity_ratio: 11.2 / 102.0,
            reference_h_mol_m3: 1000.0 * 10.0_f64.powf(-7.4),
        };
        // GPD1 assays at 0.2 mM NADH (forward), 2 mM NAD (reverse).
        // Ka=Kia assumes rapid cofactor binding; Kib/Kip remain unconstrained.
        let ka = 0.0067;
        let kia = 0.0067;
        let kq = 0.210;
        let kiq = 0.190;
        let forward = 240.0 * (0.2 + ka) / 0.2;
        let reverse = 16.9 * (2.0 + kq) / 2.0;
        let kp = 0.190 * (2.0 + kq) / (2.0 + kiq);
        let gpd1 = OrderedBiBi {
            ka,
            kb: 0.052,
            kp,
            kq,
            kia,
            kib: 0.1,
            kip: 0.1,
            kiq,
            reverse_forward_capacity_ratio: reverse / forward,
            reference_h_mol_m3: 1000.0 * 10.0_f64.powf(-7.5),
        };
        Self {
            mdh1,
            mdh2: None,
            got1: None,
            got2: None,
            gpd1,
            gpd1_forward_turnover_per_s: forward,
            dhap_reactive_fraction: 0.55,
        }
    }
    /// Mixed-species assay profile; active-site abundance is still synthetic.
    pub fn with_mitochondrial_mdh2(mut self) -> Self {
        self.mdh2 = Some(crate::mdh2::Mdh2::default());
        self
    }
    /// Human assay constraints with explicitly unmeasured reverse/co-substrate closure.
    pub fn with_human_got(mut self) -> Self {
        self.got1 = Some(crate::got::Got::human_got1());
        self.got2 = Some(crate::got::Got::human_got2());
        self
    }
    /// Qiu 2024: human GOT2 reverse apparent Km(Glu)=8.91 mM at OAA=0.2 mM.
    /// Preserve the existing OAA-Km hypothesis. Reverse capacity remains conditional.
    pub fn with_got2_reverse_assay(mut self) -> Result<Self, &'static str> {
        let got = self.got2.unwrap_or_else(crate::got::Got::human_got2);
        self.got2 = Some(got.with_reverse_glutamate_assay(8.91, 0.2, got.kp)?);
        Ok(self)
    }
    pub fn validate(self) -> Result<(), &'static str> {
        self.mdh1.validate()?;
        if let Some(got) = self.got1 {
            got.validate()?;
        }
        if let Some(got) = self.got2 {
            got.validate()?;
        }
        if let Some(mdh2) = self.mdh2 {
            mdh2.validate()?;
        }
        self.gpd1.validate()?;
        if !self.gpd1_forward_turnover_per_s.is_finite()
            || self.gpd1_forward_turnover_per_s <= 0.0
            || !self.dhap_reactive_fraction.is_finite()
            || !(0.0..=1.0).contains(&self.dhap_reactive_fraction)
            || self.dhap_reactive_fraction == 0.0
        {
            return Err("invalid partial calibration");
        }
        Ok(())
    }
    /// Preserve abundance; assign assay-derived/conditional reference turnovers.
    pub fn apply(self, mut model: ShuttleEnzymes) -> Result<ShuttleEnzymes, &'static str> {
        self.validate()?;
        model.proteins[6].turnover_per_s = self.gpd1_forward_turnover_per_s;
        if let Some(mdh2) = self.mdh2 {
            model.proteins[2].turnover_per_s = mdh2.reference_turnover()?;
        }
        if let Some(got) = self.got1 {
            model.proteins[5].turnover_per_s = got.forward_per_s;
        }
        if let Some(got) = self.got2 {
            model.proteins[3].turnover_per_s = got.reverse_per_s;
        }
        model.calibration = Some(self);
        model.validate()?;
        Ok(model)
    }
}
