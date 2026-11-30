//! Porcine-heart mitochondrial MDH: Dasika et al. 2015, Table 1/Eqs. 8-21.
//! Literature parameter estimates, not a human neuronal calibration or raw-data fit.
#[derive(Debug, Clone, Copy)]
pub struct Mdh2 {
    /// Published Table 1 means, in original mM^-1 min^-1 or min^-1 units.
    pub k1: f64,
    pub km1: f64,
    pub k2: f64,
    pub km2: f64,
    pub k3: f64,
    pub k4: f64,
    pub km4: [f64; 3],
    pub pk0: [f64; 2],
    pub pkq: [f64; 2],
}
impl Default for Mdh2 {
    fn default() -> Self {
        Self {
            k1: 1.8e6,
            km1: 2.8e6,
            k2: 4.7e5,
            km2: 2.6e4,
            k3: 1.9e4,
            k4: 1.3e5,
            km4: [7.5e5, 1.1, 1e7],
            pk0: [7.32, 5.71],
            pkq: [9.1, 3.049],
        }
    }
}
impl Mdh2 {
    pub fn validate(self) -> Result<(), &'static str> {
        if [self.k1, self.km1, self.k2, self.km2, self.k3, self.k4]
            .into_iter()
            .chain(self.km4)
            .any(|x| !x.is_finite() || x <= 0.0)
            || self
                .pk0
                .into_iter()
                .chain(self.pkq)
                .any(|x| !x.is_finite() || !(0.0..=14.0).contains(&x))
        {
            Err("invalid mitochondrial MDH parameters")
        } else {
            Ok(())
        }
    }
    /// Source chemical equilibrium expressed using H in mol/m3.
    /// Species-basis NADH*OAA/(NAD*Mal), before malate/OAA binding polynomials.
    pub fn species_equilibrium(h_mol_m3: f64) -> Result<f64, &'static str> {
        if !h_mol_m3.is_finite() || h_mol_m3 <= 0.0 {
            return Err("invalid MDH2 proton concentration");
        }
        let k = 8.3e-10 / h_mol_m3;
        if k.is_finite() && k > 0.0 {
            Ok(k)
        } else {
            Err("MDH2 equilibrium overflow")
        }
    }
    /// Apparent elementary constants [k1,k-1,k2,k-2,k3,k-3,k4,k-4].
    /// Association uses mol/m3 (=mM); time seconds. Fixed assay I=0.17 M.
    pub fn elementary(self, h_mol_m3: f64) -> Result<[f64; 8], &'static str> {
        self.validate()?;
        let eq = Self::species_equilibrium(h_mol_m3)?;
        let h = h_mol_m3 / 1000.0;
        let d0 = self.pk0.map(|p| 10.0_f64.powf(-p));
        let dq = self.pkq.map(|p| 10.0_f64.powf(-p));
        let a = h / d0[0];
        let b = h / d0[1];
        let c = h / dq[0];
        let d = h / dq[1];
        let p0 = 1.0 + a + a * b;
        let pq = 1.0 + c + c * d;
        // Ionic charge factors as printed in the source, z=1 and z=2.
        let gamma1 = 0.17_f64.sqrt() / (1.0 + 1.6 * 0.17_f64.sqrt());
        let gamma2 = 4.0 * gamma1;
        let ratio = self.km4[0] / self.k4;
        let k4b = self.km4[1] * dq[0] / d0[0] / ratio;
        let k4c = self.km4[2] * dq[0] / d0[0] * dq[1] / d0[1] / ratio;
        let k1 = self.k1 / p0 / 60.0;
        let km1 = self.km1 / 60.0;
        let k2 = self.k2 / 60.0;
        let km2 = self.km2 / 60.0;
        let k3 = self.k3 * gamma1 / 60.0;
        let k4 = (self.k4 + k4b * gamma1 * c + k4c * gamma2 * c * d) / pq / 60.0;
        let km4 =
            (self.km4[0] + self.km4[1] * gamma1 * c + self.km4[2] * gamma2 * c * d) / p0 / 60.0;
        // Haldane fixes the unreported reverse catalytic association constant.
        let km3 = k1 * k2 * k3 * k4 / (km1 * km2 * km4 * eq);
        let rates = [k1, km1, k2, km2, k3, km3, k4, km4];
        if rates.iter().all(|x| x.is_finite() && *x > 0.0) {
            Ok(rates)
        } else {
            Err("MDH2 elementary overflow")
        }
    }
    /// Forward saturation turnover at the reference pH 7.0, in s^-1 per active site.
    pub fn reference_turnover(self) -> Result<f64, &'static str> {
        let k = self.elementary(1e-4)?;
        Ok(k[4] * k[6] / (k[4] + k[6]))
    }
    /// Signed turnover NAD+Mal -> NADH+OAA+H, s^-1 per active site.
    /// Four enzyme states at quasi steady state; intermediates remain finite in cell.
    pub fn turnover(self, pools: [f64; 4], h: f64) -> Result<f64, &'static str> {
        if pools.iter().any(|x| !x.is_finite() || *x < 0.0) {
            return Err("invalid MDH2 substrates");
        }
        let [nad, mal, oaa, nadh] = pools;
        let k = self.elementary(h)?;
        let hm = h / 1000.0;
        let mal = mal / (1.0 + hm / 10.0_f64.powf(-4.715));
        let oaa = oaa / (1.0 + hm / 10.0_f64.powf(-3.9));
        let mut u = [k[0] * nad, k[2] * mal, k[4], k[6]];
        let mut w = [k[1], k[3], k[5] * oaa, k[7] * nadh];
        if u.iter().chain(w.iter()).any(|v| !v.is_finite()) {
            return Err("MDH2 association overflow");
        }
        let scale = u.into_iter().chain(w).fold(0.0_f64, f64::max);
        u = u.map(|x| x / scale);
        w = w.map(|x| x / scale);
        // Matrix-tree theorem: four spanning trees for each of four states.
        let denominator: f64 = (0..4)
            .map(|j| {
                let a = (j + 1) % 4;
                let b = (j + 2) % 4;
                let c = (j + 3) % 4;
                u[a] * u[b] * u[c] + w[j] * u[b] * u[c] + w[j] * w[a] * u[c] + w[j] * w[a] * w[b]
            })
            .sum();
        let rate =
            scale * (u.into_iter().product::<f64>() - w.into_iter().product::<f64>()) / denominator;
        if rate.is_finite() {
            Ok(rate)
        } else {
            Err("MDH2 steady state overflow")
        }
    }
}
