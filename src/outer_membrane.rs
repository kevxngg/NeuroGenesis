//! Passive H/K electrodiffusion with a zero-current outer-membrane closure.
//! A reduced two-ion pore model, NOT a molecular H/K antiporter or full VDAC.
//! See docs/superpowers/specs/2026-12-01-outer-membrane-design.md.

#[derive(Debug, Clone, Copy)]
pub struct OuterMembrane {
    /// Diffusive conductances in m³/s, not electrical conductances in siemens.
    pub proton_conductance_m3_s: f64,
    pub potassium_conductance_m3_s: f64,
    /// Explicit additional IMS K inventory; never drawn silently from cytosol.
    pub initial_potassium_mol: f64,
}

#[derive(Debug, Clone, Copy)]
pub struct OuterMembraneSnapshot {
    pub configuration: OuterMembrane,
    pub potassium_mol: f64,
    /// Positive: H cytosol -> IMS and equal K IMS -> cytosol.
    pub proton_extent_mol: f64,
    pub proton_mol_s: f64,
    /// F (V_cytosol - V_IMS)/RT, eliminated by zero outer current.
    pub dimensionless_potential: f64,
}

impl OuterMembrane {
    pub fn validate(self) -> Result<(), &'static str> {
        if ![
            self.proton_conductance_m3_s,
            self.potassium_conductance_m3_s,
        ]
        .iter()
        .all(|v| v.is_finite() && *v >= 0.0)
            || !self.initial_potassium_mol.is_finite()
            || self.initial_potassium_mol <= 0.0
        {
            return Err("invalid outer-membrane parameters");
        }
        Ok(())
    }

    /// Concentrations mol/m³. Returns (signed H mol/s, dimensionless potential).
    /// J_H = L_H (X_H+phi), J_K = L_K (X_K+phi), J_H+J_K=0.
    /// L_j=G_j logmean(c_c,j,c_i,j), X_j=ln(c_c,j/c_i,j).
    pub fn rate_mol_s(
        self,
        hc: f64,
        hi: f64,
        kc: f64,
        ki: f64,
    ) -> Result<(f64, f64), &'static str> {
        self.validate()?;
        if ![hc, hi, kc, ki].iter().all(|v| v.is_finite() && *v > 0.0) {
            return Err("outer-membrane concentrations must be finite and positive");
        }
        let log_ratio = |a: f64, b: f64| {
            let r = (a - b) / b;
            if r.abs() < 0.5 {
                r.ln_1p()
            } else if (a / b).is_finite() && a / b > 0.0 {
                (a / b).ln()
            } else {
                a.ln() - b.ln()
            }
        };
        let xh = log_ratio(hc, hi);
        let xk = log_ratio(kc, ki);
        let mean = |a: f64, b: f64, x: f64| if a == b { a } else { (a - b) / x };
        let lh = self.proton_conductance_m3_s * mean(hc, hi, xh);
        let lk = self.potassium_conductance_m3_s * mean(kc, ki, xk);
        if ![lh, lk].iter().all(|v| v.is_finite() && *v >= 0.0) {
            return Err("outer-membrane mobility overflow");
        }
        if lh == 0.0 || lk == 0.0 {
            // A sole conducting ion equilibrates electrically with zero flux.
            return Ok((
                0.0,
                if lh > 0.0 {
                    -xh
                } else if lk > 0.0 {
                    -xk
                } else {
                    0.0
                },
            ));
        }
        let small = lh.min(lk);
        let large = lh.max(lk);
        let mobility = small / (1.0 + small / large);
        let h_weight = lh / large;
        let k_weight = lk / large;
        let potential = -(h_weight * xh + k_weight * xk) / (h_weight + k_weight);
        let flux = mobility * (xh - xk);
        if flux.is_finite() && potential.is_finite() {
            Ok((flux, potential))
        } else {
            Err("outer-membrane flux overflow")
        }
    }
}
