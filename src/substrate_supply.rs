//! Lumped diffusive exchange of glucose and O2 with a fixed-concentration boundary.
//!
//! J = G (C_boundary - C_cell), positive into the cell, with G = D_eff A / L.
//! This is a one-compartment stand-in for capillary/perfusion delivery: it moves
//! only glucose and O2 down their own gradients (zero flux at equal concentration),
//! never resets a pool and adds no other species. Products (CO2, pyruvate, lactate)
//! are not exported. Membrane transporters are assumed not to be rate limiting.
//! Conductances are conditional derivations, not measurements on this cell.

/// Reference temperature of the cited diffusion coefficients, K.
pub const REFERENCE_TEMPERATURE_K: f64 = 298.15;
/// Free O2 diffusion coefficient in water at 25 C, m2/s (commonly reported value).
pub const OXYGEN_DIFFUSIVITY_25C_M2_S: f64 = 2.10e-9;
/// Free D-glucose diffusion coefficient in water at 25 C, m2/s (Longsworth 1953).
pub const GLUCOSE_DIFFUSIVITY_25C_M2_S: f64 = 6.73e-10;
/// Water viscosity at 25 C and at the model temperature 6.3 C, Pa s (IAPWS 2008).
pub const WATER_VISCOSITY_25C_PA_S: f64 = 0.8900e-3;
pub const WATER_VISCOSITY_MODEL_PA_S: f64 = 1.463e-3;
/// Mean distance from a neuronal soma centre to the nearest microvessel, m
/// (Tsai et al. 2009, murine cortex).
pub const CAPILLARY_DISTANCE_M: f64 = 15e-6;
/// Extracellular volume fraction and tortuosity (Sykova and Nicholson 2008).
pub const ECS_VOLUME_FRACTION: f64 = 0.2;
pub const ECS_TORTUOSITY: f64 = 1.6;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SubstrateSupply {
    pub glucose_boundary_mol_m3: f64,
    pub oxygen_boundary_mol_m3: f64,
    pub glucose_conductance_m3_s: f64,
    pub oxygen_conductance_m3_s: f64,
}

/// G = D A / L in m3/s for a lumped diffusion path.
pub fn lumped_conductance_m3_s(
    diffusivity_m2_s: f64,
    area_m2: f64,
    distance_m: f64,
) -> Result<f64, &'static str> {
    if ![diffusivity_m2_s, area_m2, distance_m]
        .iter()
        .all(|x| x.is_finite() && *x > 0.0)
    {
        return Err("diffusivity, area and distance must be positive and finite");
    }
    let g = diffusivity_m2_s * area_m2 / distance_m;
    if g.is_finite() && g > 0.0 {
        Ok(g)
    } else {
        Err("unresolvable lumped conductance")
    }
}

impl SubstrateSupply {
    /// Conditional reference: Stokes-Einstein scaling of the 25 C diffusivities to
    /// 279.45 K; O2 crosses tissue freely, glucose is confined to the ECS (alpha D /
    /// lambda^2). Boundaries equal the activity fixture's initial cell pools
    /// (1 mM glucose, within measured brain ECS values; 0.2 mM O2), so the net
    /// exchange starts at zero and only replaces what metabolism removes.
    pub fn conditional_reference(area_m2: f64) -> Result<Self, &'static str> {
        let scale = (crate::coupled::HH_SQUID_TEMPERATURE_K / REFERENCE_TEMPERATURE_K)
            * (WATER_VISCOSITY_25C_PA_S / WATER_VISCOSITY_MODEL_PA_S);
        let oxygen = lumped_conductance_m3_s(
            OXYGEN_DIFFUSIVITY_25C_M2_S * scale,
            area_m2,
            CAPILLARY_DISTANCE_M,
        )?;
        let glucose = lumped_conductance_m3_s(
            ECS_VOLUME_FRACTION * GLUCOSE_DIFFUSIVITY_25C_M2_S * scale
                / (ECS_TORTUOSITY * ECS_TORTUOSITY),
            area_m2,
            CAPILLARY_DISTANCE_M,
        )?;
        let s = Self {
            glucose_boundary_mol_m3: 1.0,
            oxygen_boundary_mol_m3: 0.2,
            glucose_conductance_m3_s: glucose,
            oxygen_conductance_m3_s: oxygen,
        };
        s.validate()?;
        Ok(s)
    }
    pub fn validate(self) -> Result<(), &'static str> {
        if [
            self.glucose_boundary_mol_m3,
            self.oxygen_boundary_mol_m3,
            self.glucose_conductance_m3_s,
            self.oxygen_conductance_m3_s,
        ]
        .iter()
        .all(|x| x.is_finite() && *x >= 0.0)
        {
            Ok(())
        } else {
            Err("invalid substrate supply parameters")
        }
    }
    /// Net [glucose, O2] import in mol/s for cell amounts (mol) in `volume_m3`.
    pub fn rates_mol_s(
        self,
        glucose_mol: f64,
        oxygen_mol: f64,
        volume_m3: f64,
    ) -> Result<[f64; 2], &'static str> {
        self.validate()?;
        if ![glucose_mol, oxygen_mol]
            .iter()
            .all(|x| x.is_finite() && *x >= 0.0)
            || !volume_m3.is_finite()
            || volume_m3 <= 0.0
        {
            return Err("invalid substrate supply state");
        }
        let rate = |g: f64, boundary: f64, amount: f64| g * (boundary - amount / volume_m3);
        let result = [
            rate(
                self.glucose_conductance_m3_s,
                self.glucose_boundary_mol_m3,
                glucose_mol,
            ),
            rate(
                self.oxygen_conductance_m3_s,
                self.oxygen_boundary_mol_m3,
                oxygen_mol,
            ),
        ];
        if result.iter().all(|x| x.is_finite()) {
            Ok(result)
        } else {
            Err("substrate supply overflow")
        }
    }
}
