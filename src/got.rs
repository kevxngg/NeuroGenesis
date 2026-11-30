//! Partial human GOT1/GOT2 assay constraints and an explicit reversible closure.
//! A=Asp, B=AKG, P=OAA, Q=Glu; rates in s^-1 and concentrations mol/m3 (=mM).
//! Minimal ping-pong law without abortive/product cross-inhibition complexes.
#[derive(Debug, Clone, Copy)]
pub struct Got {
    pub ka: f64,
    pub kb: f64,
    pub kp: f64,
    pub kq: f64,
    pub forward_per_s: f64,
    pub reverse_per_s: f64,
}
impl Got {
    /// GOT1: Molecules 2022 Table 1, finite AKG 0.25 / OAA 0.2 mM.
    /// AKG Km=0.1 is an unmeasured closure; equilibrium 0.147 is borrowed.
    pub fn human_got1() -> Self {
        let kb = 0.1;
        let forward = 63.0 * 2.1 * (0.25 + kb) / 0.25;
        let ka = 2.1 * (0.25 + kb) / 0.25;
        let kp = 0.147 * kb * 27.0 / 63.0;
        Self {
            ka,
            kb,
            kp,
            kq: 8.5 * (0.2 + kp) / 0.2,
            forward_per_s: forward,
            reverse_per_s: 27.0 * 8.5 * (0.2 + kp) / 0.2,
        }
    }
    /// GOT2: Mellis 2021 Fig.1B, finite AKG 20 mM.
    /// Reverse affinities OAA 0.01 / Glu 10 are synthetic assumptions, not measured.
    pub fn human_got2() -> Self {
        let kb = 0.1;
        let kp = 0.01;
        let kq = 10.0;
        let ka = 0.41 * (20.0 + kb) / 20.0;
        let forward = 46.46 * (20.0 + kb) / 20.0;
        Self {
            ka,
            kb,
            kp,
            kq,
            forward_per_s: forward,
            reverse_per_s: forward * kp * kq / (0.147 * ka * kb),
        }
    }
    pub fn validate(self) -> Result<(), &'static str> {
        if [
            self.ka,
            self.kb,
            self.kp,
            self.kq,
            self.forward_per_s,
            self.reverse_per_s,
        ]
        .iter()
        .all(|x| x.is_finite() && *x > 0.0)
        {
            Ok(())
        } else {
            Err("invalid GOT kinetic parameters")
        }
    }
    /// Haldane ratio [OAA][Glu]/([Asp][AKG]) for this reduced closure.
    pub fn equilibrium(self) -> Result<f64, &'static str> {
        self.validate()?;
        let k = (self.forward_per_s.ln() + self.kp.ln() + self.kq.ln()
            - self.reverse_per_s.ln()
            - self.ka.ln()
            - self.kb.ln())
        .exp();
        if k.is_finite() && k > 0.0 {
            Ok(k)
        } else {
            Err("GOT equilibrium overflow")
        }
    }
    /// Preserve the forward assay and equilibrium while varying unmeasured reverse shape.
    /// This constructs conditional hypotheses; it is not an experimental error interval.
    pub fn with_reverse_affinities(mut self, kp: f64, kq: f64) -> Result<Self, &'static str> {
        let eq = self.equilibrium()?;
        self.kp = kp;
        self.kq = kq;
        self.reverse_per_s = self.forward_per_s * kp * kq / (eq * self.ka * self.kb);
        self.validate()?;
        Ok(self)
    }
    /// Constrain the reverse glutamate Km at finite OAA, preserving forward kinetics
    /// and Haldane equilibrium. OAA Km remains a hypothesis, not an identified value.
    pub fn with_reverse_glutamate_assay(
        self,
        apparent_glutamate_km: f64,
        assay_oaa: f64,
        assumed_oaa_km: f64,
    ) -> Result<Self, &'static str> {
        if [apparent_glutamate_km, assay_oaa, assumed_oaa_km]
            .iter()
            .any(|x| !x.is_finite() || *x <= 0.0)
        {
            return Err("invalid reverse GOT assay constraint");
        }
        let kq = apparent_glutamate_km * (assay_oaa + assumed_oaa_km) / assay_oaa;
        self.with_reverse_affinities(assumed_oaa_km, kq)
    }
    /// Reversible ping-pong turnover; bound PLP/PMP intermediates are eliminated.
    /// No direct proton term: the canonical transamination conserves net H and charge.
    pub fn turnover(self, pools: [f64; 4]) -> Result<f64, &'static str> {
        self.validate()?;
        if pools.iter().any(|x| !x.is_finite() || *x < 0.0) {
            return Err("invalid GOT substrates");
        }
        let [a, b, p, q] = std::array::from_fn::<_, 4, _>(|i| {
            pools[i].ln() - [self.ka, self.kb, self.kp, self.kq][i].ln()
        });
        let terms = [a, b, a + b, p, q, p + q];
        let scale = terms.into_iter().fold(f64::NEG_INFINITY, f64::max);
        if scale == f64::NEG_INFINITY {
            return Ok(0.0);
        }
        let denominator = terms.into_iter().map(|x| (x - scale).exp()).sum::<f64>();
        let rate = (self.forward_per_s * (a + b - scale).exp()
            - self.reverse_per_s * (p + q - scale).exp())
            / denominator;
        if rate.is_finite() {
            Ok(rate)
        } else {
            Err("GOT turnover overflow")
        }
    }
}
