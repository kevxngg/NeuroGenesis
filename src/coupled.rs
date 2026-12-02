//! Joint RK4 membrane/ion/ATP integration. Closed fixed-volume ion compartments;
//! electrode current is an explicit external charge source. HH rates at 6.3 C.
use crate::{
    bioenergetics::{Bioenergetics, FuelPools},
    electrochemistry::IonGradient,
    membrane::{self, Currents, HodgkinHuxley, Parameters, State},
    metabolism::{MolarPools, PumpKinetics, POTASSIUM_PER_CYCLE, SODIUM_PER_CYCLE},
    mitochondria::{Mitochondria, MitochondrialSnapshot},
    mitochondrial_transport::{MitochondrialTransport, TransportSnapshot},
    outer_membrane::{OuterMembrane, OuterMembraneSnapshot},
    pump_thermodynamics::PumpModel,
    redox_shuttles::{RedoxShuttles, ShuttleSnapshot},
    regeneration::AdenylateKinase,
    shuttle_enzymes::{EnzymeSnapshot, ShuttleEnzymes},
    substrate_supply::SubstrateSupply,
    synthase_kinetics::SynthaseKinetics,
};

pub use crate::constants::FARADAY_C_MOL;
/// Temperature of the squid-axon Hodgkin-Huxley equations (6.3 deg C), used by
/// the coupled metabolic chain (coupled, mitochondria, redox shuttles, shuttle
/// enzymes, substrate supply). It is NOT a physiological temperature: the
/// enzyme calibrations in data/*.json are at 310.15 K or 298.15 K and the
/// presynaptic terminal runs at 297.15 K. New modules must take the
/// temperature as a parameter and must not mix temperatures without a declared
/// Q10 or van 't Hoff correction. Kept fixed here so registered studies remain
/// reproducible.
pub const HH_SQUID_TEMPERATURE_K: f64 = 279.45;
/// At least 20 steps per isolated direct-gate relaxation time; not a full
/// Jacobian stability guarantee. The experiment still requires step refinement.
pub const DIRECT_GATE_RESOLUTION_LIMIT: f64 = 0.05;
/// [29..31] glucose/O2 imports; [31] signed outer H influx (K counterflux).
const STATE: usize = 32;

#[derive(Debug, Clone, Copy)]
pub struct Geometry {
    pub area_m2: f64,
    pub inside_volume_m3: f64,
    pub outside_volume_m3: f64,
}

#[derive(Debug, Clone, Copy)]
pub struct CoupledParameters {
    pub capacitance_f_m2: f64,
    pub sodium_s_m2: f64,
    pub potassium_s_m2: f64,
    /// All leak current is explicitly assigned to chloride in this extension.
    pub chloride_s_m2: f64,
    pub pump: PumpKinetics,
}

impl Default for CoupledParameters {
    fn default() -> Self {
        let p = Parameters::default();
        Self {
            capacitance_f_m2: p.capacitance_f_m2,
            sodium_s_m2: p.sodium_s_m2,
            potassium_s_m2: p.potassium_s_m2,
            chloride_s_m2: p.leak_s_m2,
            pump: PumpKinetics::default(),
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct InitialConditions {
    pub pools: MolarPools,
    pub chloride_inside_mol: f64,
    pub chloride_outside_mol: f64,
    pub voltage_v: f64,
}

#[derive(Debug, Clone, Copy)]
pub struct Snapshot {
    pub time_s: f64,
    pub membrane: State,
    pub pools: MolarPools,
    pub chloride_inside_mol: f64,
    pub chloride_outside_mol: f64,
    pub sodium_reversal_v: f64,
    pub potassium_reversal_v: f64,
    pub chloride_reversal_v: f64,
    pub currents: Currents,
    pub pump_a_m2: f64,
    pub cycles_mol: f64,
    pub amp_mol: f64,
    /// Signed net extent: positive converts 2 ADP to ATP+AMP.
    pub adenylate_extent_mol: f64,
    pub regeneration_mol_s: f64,
    pub mitochondria: Option<MitochondrialSnapshot>,
    pub transport: Option<TransportSnapshot>,
    pub shuttles: Option<ShuttleSnapshot>,
    pub enzymes: Option<EnzymeSnapshot>,
    pub fuels: FuelPools,
    pub metabolic_extents_mol: [f64; 5],
    pub pathway_rates_mol_s: [f64; 5],
    pub fuel_atp_produced_mol: f64,
    pub fuel_atp_production_mol_s: f64,
    pub buffer_bound_protons_mol: f64,
    pub sodium_channel_outward_mol: f64,
    pub potassium_channel_outward_mol: f64,
    pub chloride_channel_outward_mol: f64,
    /// Signed cumulative boundary imports and their current rates (zero when closed).
    pub glucose_import_mol: f64,
    pub oxygen_import_mol: f64,
    pub glucose_import_mol_s: f64,
    pub oxygen_import_mol_s: f64,
    pub outer_membrane: Option<OuterMembraneSnapshot>,
}

#[derive(Debug, Clone)]
pub struct CoupledNeuron {
    parameters: CoupledParameters,
    geometry: Geometry,
    initial: InitialConditions,
    regeneration: AdenylateKinase,
    initial_amp_mol: f64,
    bioenergetics: Bioenergetics,
    mitochondria: Option<Mitochondria>,
    transport: Option<MitochondrialTransport>,
    shuttles: Option<RedoxShuttles>,
    enzymes: Option<ShuttleEnzymes>,
    pump_model: Option<PumpModel>,
    supply: Option<SubstrateSupply>,
    outer_membrane: Option<OuterMembrane>,
    // V,m,h,n, Na/K/Cl fluxes, pump, AK, glycolysis, TCA, NAD/FAD respiration,
    // LDH, ATP synthase extent, signed proton leak, ANT/PiC, signed MAS, forward glycerol shuttle/Q oxidation extents.
    // Followed by eight signed MDH/GOT/GPD/OGC/AGC reaction extents, then signed
    // glucose and O2 import extents from an optional fixed-concentration boundary.
    x: [f64; STATE],
    time_s: f64,
    injected_charge_c: f64,
}

impl CoupledNeuron {
    pub fn new(
        parameters: CoupledParameters,
        geometry: Geometry,
        initial: InitialConditions,
    ) -> Result<Self, &'static str> {
        Self::new_with_regeneration(
            parameters,
            geometry,
            initial,
            AdenylateKinase::default(),
            0.0,
        )
    }

    /// Add reversible adenylate kinase in the same intracellular compartment.
    /// The original constructor leaves regeneration disabled for compatibility.
    pub fn new_with_regeneration(
        parameters: CoupledParameters,
        geometry: Geometry,
        initial: InitialConditions,
        regeneration: AdenylateKinase,
        initial_amp_mol: f64,
    ) -> Result<Self, &'static str> {
        Self::new_with_bioenergetics(
            parameters,
            geometry,
            initial,
            regeneration,
            initial_amp_mol,
            Bioenergetics::default(),
        )
    }

    /// Add reduced fuel pathways and finite proton buffering. Earlier
    /// constructors leave all fuel pathways disabled and preserve their controls.
    pub fn new_with_bioenergetics(
        parameters: CoupledParameters,
        geometry: Geometry,
        initial: InitialConditions,
        regeneration: AdenylateKinase,
        initial_amp_mol: f64,
        bioenergetics: Bioenergetics,
    ) -> Result<Self, &'static str> {
        Self::new_with_mitochondria(
            parameters,
            geometry,
            initial,
            regeneration,
            initial_amp_mol,
            bioenergetics,
            None,
        )
    }

    /// Explicit chemiosmosis replaces fixed oxidative ATP yields when enabled.
    pub fn new_with_mitochondria(
        parameters: CoupledParameters,
        geometry: Geometry,
        initial: InitialConditions,
        regeneration: AdenylateKinase,
        initial_amp_mol: f64,
        bioenergetics: Bioenergetics,
        mitochondria: Option<Mitochondria>,
    ) -> Result<Self, &'static str> {
        Self::build(
            parameters,
            geometry,
            initial,
            regeneration,
            initial_amp_mol,
            bioenergetics,
            mitochondria,
            None,
            None,
        )
    }

    /// Separate finite matrix ATP/ADP/Pi and reversible ANT/PiC transport.
    pub fn new_with_transport(
        parameters: CoupledParameters,
        geometry: Geometry,
        initial: InitialConditions,
        regeneration: AdenylateKinase,
        initial_amp_mol: f64,
        bioenergetics: Bioenergetics,
        transport: MitochondrialTransport,
    ) -> Result<Self, &'static str> {
        transport.validate()?;
        Self::build(
            parameters,
            geometry,
            initial,
            regeneration,
            initial_amp_mol,
            bioenergetics,
            Some(transport.mitochondria),
            Some(transport),
            None,
        )
    }
    /// Transfer reducing equivalents between finite NAD pools; NAD stays local.
    #[allow(clippy::too_many_arguments)]
    pub fn new_with_shuttles(
        parameters: CoupledParameters,
        geometry: Geometry,
        initial: InitialConditions,
        regeneration: AdenylateKinase,
        initial_amp_mol: f64,
        bioenergetics: Bioenergetics,
        transport: MitochondrialTransport,
        shuttles: RedoxShuttles,
    ) -> Result<Self, &'static str> {
        transport.validate()?;
        shuttles.validate()?;
        if bioenergetics.initial.nad != 0.0 || bioenergetics.initial.nadh != 0.0 {
            return Err("legacy NAD must be zero with separate cytosolic/matrix NAD pools");
        }
        Self::build(
            parameters,
            geometry,
            initial,
            regeneration,
            initial_amp_mol,
            bioenergetics,
            Some(transport.mitochondria),
            Some(transport),
            Some(shuttles),
        )
    }
    /// Finite intermediates and separate MDH/GOT/GPD enzyme/carrier reactions.
    #[allow(clippy::too_many_arguments)]
    pub fn new_with_enzymes(
        parameters: CoupledParameters,
        geometry: Geometry,
        initial: InitialConditions,
        regeneration: AdenylateKinase,
        initial_amp_mol: f64,
        bioenergetics: Bioenergetics,
        transport: MitochondrialTransport,
        enzymes: ShuttleEnzymes,
    ) -> Result<Self, &'static str> {
        enzymes.validate()?;
        let mut result = Self::new_with_shuttles(
            parameters,
            geometry,
            initial,
            regeneration,
            initial_amp_mol,
            bioenergetics,
            transport,
            enzymes.redox,
        )?;
        result.enzymes = Some(enzymes);
        result.measure_at(result.x)?;
        Ok(result)
    }
    #[allow(clippy::too_many_arguments)]
    fn build(
        parameters: CoupledParameters,
        geometry: Geometry,
        initial: InitialConditions,
        regeneration: AdenylateKinase,
        initial_amp_mol: f64,
        bioenergetics: Bioenergetics,
        mitochondria: Option<Mitochondria>,
        transport: Option<MitochondrialTransport>,
        shuttles: Option<RedoxShuttles>,
    ) -> Result<Self, &'static str> {
        bioenergetics.validate()?;
        if let Some(mito) = mitochondria {
            mito.validate()?;
            if bioenergetics.kinetics.nad_atp_yield != 0.0
                || bioenergetics.kinetics.fad_atp_yield != 0.0
            {
                return Err("explicit chemiosmosis requires zero fixed oxidative ATP yields");
            }
        }
        regeneration.validate()?;
        if !initial_amp_mol.is_finite() || initial_amp_mol < 0.0 {
            return Err("initial AMP must be finite and nonnegative");
        }
        if ![
            geometry.area_m2,
            geometry.inside_volume_m3,
            geometry.outside_volume_m3,
        ]
        .iter()
        .all(|v| v.is_finite() && *v > 0.0)
        {
            return Err("positive finite geometry required");
        }
        parameters.pump.validate()?;
        initial.pools.validate()?;
        let mut result = Self {
            parameters,
            geometry,
            initial,
            regeneration,
            initial_amp_mol,
            bioenergetics,
            mitochondria,
            transport,
            shuttles,
            enzymes: None,
            pump_model: None,
            supply: None,
            outer_membrane: None,
            x: std::array::from_fn(|index| if index == 0 { initial.voltage_v } else { 0.0 }),
            time_s: 0.0,
            injected_charge_c: 0.0,
        };
        let p = result.parameters_at(result.x)?;
        let gates = HodgkinHuxley::new(p, initial.voltage_v)?.state();
        result.x[1] = gates.m;
        result.x[2] = gates.h;
        result.x[3] = gates.n;
        result.measure_at(result.x)?;
        Ok(result)
    }

    fn pools_at(&self, x: [f64; STATE]) -> Result<(MolarPools, f64, f64, f64), &'static str> {
        if x.iter().any(|v| !v.is_finite())
            || (self.pump_model.is_none() && x[7] < 0.0)
            || x[9..14].iter().any(|v| *v < 0.0)
            || (x[14] < 0.0
                && self
                    .transport
                    .is_none_or(|t| t.mitochondria.reversible_synthase.is_none()))
            || x[19..21].iter().any(|v| *v < 0.0)
        {
            return Err("invalid integrated fluxes");
        }
        let initial = self.initial;
        let na = x[4] + f64::from(SODIUM_PER_CYCLE) * x[7];
        let k = x[5] - f64::from(POTASSIUM_PER_CYCLE) * x[7];
        let mut p = initial.pools;
        p.sodium_inside -= na;
        p.sodium_outside += na;
        p.potassium_inside -= k;
        p.potassium_outside += k;
        if self.outer_membrane.is_some() {
            p.potassium_inside += x[31];
            p.protons -= x[31];
        }
        if self.transport.is_some() {
            // Cytosolic glycolysis and pump; matrix ATP reaches this pool only via ANT.
            p.atp = (initial.pools.atp + x[8] + 2.0 * x[9] + x[16]) - x[7];
            p.adp = (initial.pools.adp + x[7]) - (2.0 * x[8] + 2.0 * x[9] + x[16]);
            p.phosphate = (initial.pools.phosphate + x[7]) - (2.0 * x[9] + x[17]);
            p.water += -x[7] + 2.0 * x[9];
            let (mdh1, gpd1) = if self.enzymes.is_some() {
                (x[21], x[27])
            } else {
                (x[18], x[19])
            };
            p.protons += x[7] + 2.0 * x[9] - x[13] - mdh1 - gpd1;
        } else {
            p.atp = (initial.pools.atp + x[8]) - x[7];
            p.water -= x[7];
            p.adp += x[7] - 2.0 * x[8];
            p.phosphate += x[7];
            p.protons += x[7];
            let [g, t, n, f, l] = [x[9], x[10], x[11], x[12], x[13]];
            let kinetics = self.bioenergetics.kinetics;
            let produced = kinetics.atp_from_extents([g, t, n, f, l]) + x[14];
            p.atp = (initial.pools.atp + x[8] + produced) - x[7];
            p.adp = (initial.pools.adp + x[7]) - (2.0 * x[8] + produced);
            p.phosphate = (initial.pools.phosphate + x[7]) - produced;
            p.water += 2.0 * g - 2.0 * t
                + (1.0 + kinetics.nad_atp_yield) * n
                + (1.0 + kinetics.fad_atp_yield) * f;
            p.protons += 2.0 * g + 2.0 * t
                - (1.0 + kinetics.nad_atp_yield) * n
                - kinetics.fad_atp_yield * f
                - l;
            if let Some(mito) = self.mitochondria {
                p.protons -= mito.transfer(n, f, x[14], x[15]) + x[14];
                p.water += x[14];
            }
        }
        let (free, bound) = self.bioenergetics.buffer.equilibrate(
            p.protons,
            initial.pools.protons,
            self.geometry.inside_volume_m3,
        )?;
        p.protons = free;
        p.validate()?;
        let amp = self.initial_amp_mol + x[8];
        if !amp.is_finite() || amp < 0.0 {
            return Err("AMP pool outside nonnegative domain");
        }
        let cl_inside = initial.chloride_inside_mol - x[6];
        let cl_outside = initial.chloride_outside_mol + x[6];
        if !cl_inside.is_finite()
            || !cl_outside.is_finite()
            || cl_inside <= 0.0
            || cl_outside <= 0.0
        {
            return Err("chloride pool outside positive domain");
        }
        Ok((p, cl_inside, cl_outside, bound))
    }

    fn parameters_at(&self, x: [f64; STATE]) -> Result<Parameters, &'static str> {
        let (p, cl_inside, cl_outside, _) = self.pools_at(x)?;
        let g = self.geometry;
        let reversal = |valence, inside: f64, outside: f64| {
            IonGradient::new(
                valence,
                inside / g.inside_volume_m3,
                outside / g.outside_volume_m3,
            )?
            .nernst_v(HH_SQUID_TEMPERATURE_K)
        };
        let parameters = Parameters {
            capacitance_f_m2: self.parameters.capacitance_f_m2,
            sodium_s_m2: self.parameters.sodium_s_m2,
            potassium_s_m2: self.parameters.potassium_s_m2,
            leak_s_m2: self.parameters.chloride_s_m2,
            sodium_reversal_v: reversal(1, p.sodium_inside, p.sodium_outside)?,
            potassium_reversal_v: reversal(1, p.potassium_inside, p.potassium_outside)?,
            leak_reversal_v: reversal(-1, cl_inside, cl_outside)?,
        };
        parameters.validate()?;
        Ok(parameters)
    }

    fn measure_at(&self, x: [f64; STATE]) -> Result<Snapshot, &'static str> {
        let parameters = self.parameters_at(x)?;
        let (pools, chloride_inside_mol, chloride_outside_mol, buffer_bound_protons_mol) =
            self.pools_at(x)?;
        let metabolic_extents_mol = [x[9], x[10], x[11], x[12], x[13]];
        let mut enzymes = if let Some(config) = self.enzymes {
            let extents: [f64; 8] = x[21..29]
                .try_into()
                .expect("x[21..29] always has exactly 8 elements");
            Some(EnzymeSnapshot {
                pools: config.initial.after(extents)?,
                extents_mol: extents,
                rates_mol_s: [0.0; 8],
            })
        } else {
            None
        };
        // Boundary imports add to the finite initial fuel pools; consumption is unchanged.
        let mut supplied = self.bioenergetics.initial;
        supplied.glucose += x[29];
        supplied.oxygen += x[30];
        let (fuels, mut shuttles) = if let Some(config) = self.enzymes {
            let (fuel, state) = config.redox.after_sources(
                supplied,
                metabolic_extents_mol,
                [x[21], x[27], x[23], x[28]],
                x[20],
            )?;
            (fuel, Some(state))
        } else if let Some(config) = self.shuttles {
            let (fuel, state) =
                config.after(supplied, metabolic_extents_mol, [x[18], x[19], x[20]])?;
            (fuel, Some(state))
        } else {
            (supplied.after(metabolic_extents_mol)?, None)
        };
        let mut cytosol_fuels = fuels;
        let mut matrix_fuels = fuels;
        if let Some(state) = shuttles {
            cytosol_fuels.nad = state.cytosol.nad;
            cytosol_fuels.nadh = state.cytosol.nadh;
            matrix_fuels.nad = state.matrix.nad;
            matrix_fuels.nadh = state.matrix.nadh;
        };

        let kinetics = self.bioenergetics.kinetics;
        let mut pathway_rates_mol_s =
            kinetics.rates(pools, cytosol_fuels, self.geometry.inside_volume_m3)?;
        let mut transport = None;
        let mitochondria = if let Some(config) = self.transport {
            let (mdh2, agc) = if self.enzymes.is_some() {
                (x[23], x[25])
            } else {
                (x[18], x[18])
            };
            let (matrix, bound) = config.matrix_at_reactions(
                [x[10], x[11], x[12], x[14], x[15], x[16], x[17]],
                mdh2,
                agc,
                x[20],
            )?;
            // Glycolysis/LDH remain cytosolic; TCA and respiration use matrix substrates/H+.
            let matrix_rates =
                kinetics.rates(matrix.as_molar(), matrix_fuels, config.matrix_volume_m3)?;
            pathway_rates_mol_s[1] = matrix_rates[1];
            pathway_rates_mol_s[2] = matrix_rates[2];
            pathway_rates_mol_s[3] = matrix_rates[3];
            let raw_transfer =
                config.mitochondria.transfer(x[11], x[12], x[14], x[15]) - agc + 6.0 * x[20];
            let mut mito = config.mitochondria.measure_transfers(
                matrix.as_molar(),
                config.matrix_volume_m3,
                [x[11], x[12], x[14], x[15]],
                raw_transfer - 2.0 * x[17] + x[31],
                raw_transfer - x[16],
            )?;
            if let Some(potentials) = config.mitochondria.respiratory_potentials {
                if shuttles.is_none() {
                    // Without redox shuttles there are no separate matrix NAD/NADH
                    // or Q pools; the cell-wide NAD must not be read as matrix NAD.
                    return Err("respiratory potentials require matrix redox shuttles");
                }
                // Real-potential gates from the same matrix NAD, H+, water and the
                // cell O2 pool (concentration in the cytosolic volume used by the
                // O2 boundary); evaluated at every RK4 stage like the fixed gates.
                let vm = config.matrix_volume_m3;
                let o2 = fuels.oxygen / self.geometry.inside_volume_m3;
                let pmf = mito.proton_motive_force_v;
                mito.nad_drive = potentials.drive(
                    potentials.nadh_affinity_j_mol(
                        matrix_fuels.nad / vm,
                        matrix_fuels.nadh / vm,
                        o2,
                        matrix.protons / vm,
                        matrix.water / vm,
                        pmf,
                        HH_SQUID_TEMPERATURE_K,
                    ),
                    HH_SQUID_TEMPERATURE_K,
                );
                if potentials.real_quinol_gate {
                    if let Some(state) = shuttles {
                        mito.quinol_drive = potentials.drive(
                            potentials.quinol_affinity_j_mol(
                                state.quinone_mol / vm,
                                state.quinol_mol / vm,
                                o2,
                                matrix.water / vm,
                                pmf,
                                HH_SQUID_TEMPERATURE_K,
                            ),
                            HH_SQUID_TEMPERATURE_K,
                        );
                    }
                }
            }
            let [ant, phosphate] = config.rates(
                pools,
                matrix,
                self.geometry.inside_volume_m3,
                mito.protons_mol / config.mitochondria.intermembrane_volume_m3,
                mito.psi_v,
            )?;
            if let (Some(redox), Some(state)) = (self.shuttles, shuttles.as_mut()) {
                let rates = redox.rates(
                    *state,
                    pools,
                    matrix.as_molar(),
                    [self.geometry.inside_volume_m3, config.matrix_volume_m3],
                    mito.protons_mol / config.mitochondria.intermembrane_volume_m3,
                    mito.psi_v,
                    fuels.oxygen,
                    mito.quinol_drive,
                )?;
                state.mas_mol_s = rates[0];
                state.glycerol_mol_s = rates[1];
                state.quinol_oxidation_mol_s = rates[2];
            }
            if let (Some(model), Some(state), Some(redox)) =
                (self.enzymes, enzymes.as_mut(), shuttles)
            {
                state.rates_mol_s = model.rates(
                    state.pools,
                    redox,
                    pools,
                    matrix.as_molar(),
                    [self.geometry.inside_volume_m3, config.matrix_volume_m3],
                    mito.protons_mol / config.mitochondria.intermembrane_volume_m3,
                    mito.psi_v,
                )?;
            }
            transport = Some(TransportSnapshot {
                matrix,
                matrix_bound_protons_mol: bound,
                ant_extent_mol: x[16],
                phosphate_extent_mol: x[17],
                ant_mol_s: ant,
                phosphate_mol_s: phosphate,
            });
            Some(mito)
        } else {
            self.mitochondria
                .map(|mito| {
                    mito.measure(
                        pools,
                        self.geometry.inside_volume_m3,
                        [x[11], x[12], x[14], x[15]],
                    )
                })
                .transpose()?
        };
        if let Some(mito) = mitochondria {
            pathway_rates_mol_s[2] *= mito.nad_drive;
            pathway_rates_mol_s[3] *= mito.fad_drive;
        }
        let fuel_atp_produced_mol = self
            .bioenergetics
            .kinetics
            .atp_from_extents(metabolic_extents_mol)
            + x[14];
        let fuel_atp_production_mol_s = self
            .bioenergetics
            .kinetics
            .atp_from_extents(pathway_rates_mol_s)
            + mitochondria.map_or(0.0, |m| m.synthase_mol_s);
        if !fuel_atp_produced_mol.is_finite() || !fuel_atp_production_mol_s.is_finite() {
            return Err("fuel ATP production overflow");
        }
        let membrane = State::from_array([x[0], x[1], x[2], x[3]]);
        membrane.validate()?;
        let flux = if let Some(model) = self.pump_model {
            model
                .kinetics
                .measure(
                    pools,
                    self.geometry,
                    membrane.voltage_v,
                    HH_SQUID_TEMPERATURE_K,
                )?
                .net_mol_m2_s
        } else {
            self.parameters.pump.flux_mol_m2_s(
                pools,
                self.geometry.inside_volume_m3,
                self.geometry.outside_volume_m3,
            )?
        };
        let mut currents = membrane::ionic_currents(parameters, membrane);
        if let Some(model) = self.pump_model {
            currents.sodium_a_m2 +=
                model.sodium_background_s_m2 * (membrane.voltage_v - parameters.sodium_reversal_v);
            currents.potassium_a_m2 += model.potassium_background_s_m2
                * (membrane.voltage_v - parameters.potassium_reversal_v);
        }
        let pump_a_m2 = FARADAY_C_MOL * flux;
        let amp_mol = self.initial_amp_mol + x[8];
        let regeneration_mol_s =
            self.regeneration
                .net_rate_mol_s(pools, amp_mol, self.geometry.inside_volume_m3)?;
        if ![
            currents.sodium_a_m2,
            currents.potassium_a_m2,
            currents.leak_a_m2,
            pump_a_m2,
        ]
        .iter()
        .all(|value| value.is_finite())
        {
            return Err("coupled current overflow");
        }
        let [glucose_import_mol_s, oxygen_import_mol_s] = match self.supply {
            Some(supply) => {
                supply.rates_mol_s(fuels.glucose, fuels.oxygen, self.geometry.inside_volume_m3)?
            }
            None => [0.0, 0.0],
        };
        let outer_membrane = if let Some(config) = self.outer_membrane {
            let m = mitochondria.ok_or("outer membrane requires mitochondrial transport")?;
            let volume = self
                .transport
                .ok_or("outer membrane requires mitochondrial transport")?
                .mitochondria
                .intermembrane_volume_m3;
            let potassium_mol = config.initial_potassium_mol - x[31];
            let (proton_mol_s, dimensionless_potential) = if config.proton_conductance_m3_s == 0.0
                && config.potassium_conductance_m3_s == 0.0
            {
                (0.0, 0.0)
            } else {
                config.rate_mol_s(
                    pools.protons / self.geometry.inside_volume_m3,
                    m.protons_mol / volume,
                    pools.potassium_inside / self.geometry.inside_volume_m3,
                    potassium_mol / volume,
                )?
            };
            Some(OuterMembraneSnapshot {
                configuration: config,
                potassium_mol,
                proton_extent_mol: x[31],
                proton_mol_s,
                dimensionless_potential,
            })
        } else {
            None
        };
        Ok(Snapshot {
            time_s: self.time_s,
            membrane,
            pools,
            chloride_inside_mol,
            chloride_outside_mol,
            sodium_reversal_v: parameters.sodium_reversal_v,
            potassium_reversal_v: parameters.potassium_reversal_v,
            chloride_reversal_v: parameters.leak_reversal_v,
            currents,
            pump_a_m2,
            cycles_mol: x[7],
            amp_mol,
            adenylate_extent_mol: x[8],
            regeneration_mol_s,
            fuels,
            mitochondria,
            transport,
            shuttles,
            enzymes,
            metabolic_extents_mol,
            pathway_rates_mol_s,
            fuel_atp_produced_mol,
            fuel_atp_production_mol_s,
            buffer_bound_protons_mol,
            sodium_channel_outward_mol: x[4],
            potassium_channel_outward_mol: x[5],
            chloride_channel_outward_mol: x[6],
            glucose_import_mol: x[29],
            oxygen_import_mol: x[30],
            glucose_import_mol_s,
            oxygen_import_mol_s,
            outer_membrane,
        })
    }

    fn derivative(
        &self,
        x: [f64; STATE],
        injected_a_m2: f64,
        dt_s: f64,
    ) -> Result<[f64; STATE], &'static str> {
        let observation = self.measure_at(x)?;
        if self.direct_gate_rate_bound(&observation)? * dt_s > DIRECT_GATE_RESOLUTION_LIMIT {
            return Err("unresolved affinity-gated synthase at RK stage");
        }
        let p = self.parameters_at(x)?;
        let mut hh = membrane::membrane_derivative(
            p,
            observation.membrane,
            injected_a_m2 - observation.pump_a_m2,
        )?;
        if self.pump_model.is_some() {
            hh[0] = (injected_a_m2
                - observation.pump_a_m2
                - observation.currents.sodium_a_m2
                - observation.currents.potassium_a_m2
                - observation.currents.leak_a_m2)
                / p.capacitance_f_m2;
        }
        let conversion = self.geometry.area_m2 / FARADAY_C_MOL;
        let result = [
            hh[0],
            hh[1],
            hh[2],
            hh[3],
            conversion * observation.currents.sodium_a_m2,
            conversion * observation.currents.potassium_a_m2,
            -conversion * observation.currents.leak_a_m2,
            conversion * observation.pump_a_m2,
            observation.regeneration_mol_s,
            observation.pathway_rates_mol_s[0],
            observation.pathway_rates_mol_s[1],
            observation.pathway_rates_mol_s[2],
            observation.pathway_rates_mol_s[3],
            observation.pathway_rates_mol_s[4],
            observation.mitochondria.map_or(0.0, |m| m.synthase_mol_s),
            observation.mitochondria.map_or(0.0, |m| m.leak_mol_s),
            observation.transport.map_or(0.0, |t| t.ant_mol_s),
            observation.transport.map_or(0.0, |t| t.phosphate_mol_s),
            observation.shuttles.map_or(0.0, |s| s.mas_mol_s),
            observation.shuttles.map_or(0.0, |s| s.glycerol_mol_s),
            observation
                .shuttles
                .map_or(0.0, |s| s.quinol_oxidation_mol_s),
            observation.enzymes.map_or(0.0, |e| e.rates_mol_s[0]),
            observation.enzymes.map_or(0.0, |e| e.rates_mol_s[1]),
            observation.enzymes.map_or(0.0, |e| e.rates_mol_s[2]),
            observation.enzymes.map_or(0.0, |e| e.rates_mol_s[3]),
            observation.enzymes.map_or(0.0, |e| e.rates_mol_s[4]),
            observation.enzymes.map_or(0.0, |e| e.rates_mol_s[5]),
            observation.enzymes.map_or(0.0, |e| e.rates_mol_s[6]),
            observation.enzymes.map_or(0.0, |e| e.rates_mol_s[7]),
            observation.glucose_import_mol_s,
            observation.oxygen_import_mol_s,
            observation.outer_membrane.map_or(0.0, |o| o.proton_mol_s),
        ];
        if result.iter().all(|v| v.is_finite()) {
            Ok(result)
        } else {
            Err("coupled derivative overflow")
        }
    }

    pub fn snapshot(&self) -> Snapshot {
        // Invariant: `self.x` is only replaced after `measure_at` succeeded on it
        // (constructor and transactional steps), so measuring it again cannot fail.
        self.measure_at(self.x)
            .expect("committed coupled state was validated")
    }
    /// Upper bound on |dJ/d(synthase extent)| at the current RK stage,
    /// including finite buffers and the inner capacitor, other extents frozen.
    fn direct_gate_rate_bound(&self, s: &Snapshot) -> Result<f64, &'static str> {
        let Some(t) = self.transport else {
            return Ok(0.0);
        };
        let mt = t.mitochondria;
        if mt.synthase_kinetics != SynthaseKinetics::LegacyPrefactorAffinityGate
            || mt.synthase_max_mol_s == 0.0
        {
            return Ok(0.0);
        }
        let m = s
            .transport
            .ok_or("synthase gate bound requires a transport snapshot")?
            .matrix;
        let ims = s
            .mitochondria
            .ok_or("synthase gate bound requires a mitochondrial snapshot")?;
        if m.adp == 0.0 || m.phosphate == 0.0 {
            return Ok(0.0);
        }
        let state = mt.synthase_kinetics.rate(
            mt.reversible_synthase
                .ok_or("synthase kinetics require a reversible synthase")?,
            mt.synthase_max_mol_s,
            mt.protons_per_atp,
            m.as_molar(),
            t.matrix_volume_m3,
            ims.protons_mol / mt.intermembrane_volume_m3,
            ims.psi_v,
            HH_SQUID_TEMPERATURE_K,
        )?;
        let Some(a) = state.affinity_j_mol else {
            return Ok(f64::INFINITY);
        };
        if a < 0.0 {
            return Ok(0.0);
        }
        let n = mt.protons_per_atp;
        let (vm, vi) = (t.matrix_volume_m3, mt.intermembrane_volume_m3);
        let (d, p, h, i) = (
            m.adp / vm,
            m.phosphate / vm,
            m.protons / vm,
            ims.protons_mol / vi,
        );
        let kh = crate::synthase_kinetics::LEGACY_PROTON_HALF_MOL_M3;
        let beta = |b: crate::bioenergetics::ProtonBuffer, c: f64, v: f64| {
            1.0 / (1.0
                + (b.total_mol / v) * b.dissociation_mol_m3 / (c + b.dissociation_mol_m3).powi(2))
        };
        let bm = beta(t.matrix_buffer, h, vm);
        let bi = beta(mt.buffer, i, vi);
        let pref = mt.synthase_max_mol_s
            * (d / (d + 0.1))
            * (p / (p + 0.1))
            * (h / (h + kh))
            * (i / (i + kh));
        let b = 1.0 / m.adp
            + 1.0 / m.phosphate
            + 1.0 / m.atp
            + 1.0 / m.water
            + (n - 1.0).powi(2) * bm / m.protons
            + n * n * bi / ims.protons_mol
            + n * n * FARADAY_C_MOL.powi(2)
                / (crate::constants::GAS_CONSTANT_J_MOL_K
                    * HH_SQUID_TEMPERATURE_K
                    * mt.capacitance_f);
        let pref_log_bound = 0.1 / (d * (d + 0.1) * vm)
            + 0.1 / (p * (p + 0.1) * vm)
            + (n - 1.0).abs() * bm * kh / (h * (h + kh) * vm)
            + n * bi * kh / (i * (i + kh) * vi);
        let e = (-a / (crate::constants::GAS_CONSTANT_J_MOL_K * HH_SQUID_TEMPERATURE_K)).exp();
        let bound = pref * (pref_log_bound * (1.0 - e) + e * b);
        if bound.is_nan() || bound < 0.0 {
            Err("invalid direct-gate resolution bound")
        } else {
            Ok(bound)
        }
    }
    /// Select a reversible pump and passive backgrounds before simulation only.
    /// Consumes self; failure cannot partially mutate a caller's committed cell.
    pub fn with_pump_model(mut self, model: PumpModel) -> Result<Self, &'static str> {
        if self.time_s != 0.0 {
            return Err("pump model must be selected before advancing");
        }
        model.validate()?;
        self.pump_model = Some(model);
        self.measure_at(self.x)?;
        Ok(self)
    }
    /// Open the cell to a fixed glucose/O2 boundary before simulation only.
    /// Consumes self; failure cannot partially mutate a caller's committed cell.
    pub fn with_substrate_supply(mut self, supply: SubstrateSupply) -> Result<Self, &'static str> {
        if self.time_s != 0.0 {
            return Err("substrate supply must be selected before advancing");
        }
        supply.validate()?;
        self.supply = Some(supply);
        self.measure_at(self.x)?;
        Ok(self)
    }
    pub fn injected_charge_c(&self) -> f64 {
        self.injected_charge_c
    }
    /// Explicit experimental change of constitutive law, preserving every state
    /// and signed history. Not neuronal self-regulation. Requires thermodynamics
    /// from the start; a later forward-only control cannot erase past hydrolysis.
    pub fn with_synthase_kinetics(
        mut self,
        kinetics: SynthaseKinetics,
    ) -> Result<Self, &'static str> {
        let carrier = self
            .transport
            .as_mut()
            .ok_or("kinetic controls require matrix transport")?;
        if carrier.mitochondria.reversible_synthase.is_none() {
            return Err("kinetic switching requires preexisting matrix thermodynamics");
        }
        carrier.mitochondria.synthase_kinetics = kinetics;
        carrier.validate()?;
        self.mitochondria = Some(carrier.mitochondria);
        self.measure_at(self.x)?;
        Ok(self)
    }

    /// Optional finite H/K exchange; no imposed pH or implicit counterion.
    /// Only available with separate matrix/IMS proton reserves, at time zero.
    pub fn with_outer_membrane(mut self, model: OuterMembrane) -> Result<Self, &'static str> {
        if self.time_s != 0.0 || self.transport.is_none() {
            return Err("outer membrane requires transport and selection before advancing");
        }
        model.validate()?;
        self.outer_membrane = Some(model);
        self.measure_at(self.x)?;
        Ok(self)
    }
    /// Capacitive charge change minus net charge delivered by channels, pump,
    /// and electrode. Initial background/absolute electroneutrality is not inferred.
    pub fn charge_balance_residual_c(&self) -> f64 {
        let outward = FARADAY_C_MOL * (self.x[4] + self.x[5] - self.x[6] + self.x[7]);
        self.parameters.capacitance_f_m2
            * self.geometry.area_m2
            * (self.x[0] - self.initial.voltage_v)
            - self.injected_charge_c
            + outward
    }

    /// Joint RK4, updating reversal potentials and pump flux at every stage.
    /// Rejects invalid stages without clamping concentrations or changing state.
    pub fn step(&mut self, dt_s: f64, injected_a_m2: f64) -> Result<(), &'static str> {
        if !dt_s.is_finite()
            || dt_s <= 0.0
            || dt_s > 1e-5
            || !injected_a_m2.is_finite()
            || !(self.time_s + dt_s).is_finite()
            || self.time_s + dt_s <= self.time_s
        {
            return Err("invalid coupled timestep (must be <=10 us) or injection");
        }
        let x = self.x;
        let add = |k: [f64; STATE], scale: f64| std::array::from_fn(|i| x[i] + k[i] * scale);
        let k1 = self.derivative(x, injected_a_m2, dt_s)?;
        let k2 = self.derivative(add(k1, dt_s / 2.0), injected_a_m2, dt_s)?;
        let k3 = self.derivative(add(k2, dt_s / 2.0), injected_a_m2, dt_s)?;
        let k4 = self.derivative(add(k3, dt_s), injected_a_m2, dt_s)?;
        let next = std::array::from_fn(|i| {
            x[i] + dt_s / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
        });
        self.measure_at(next)?;
        let charge = self.injected_charge_c + injected_a_m2 * self.geometry.area_m2 * dt_s;
        if !charge.is_finite() {
            return Err("injected charge overflow");
        }
        self.x = next;
        self.time_s += dt_s;
        self.injected_charge_c = charge;
        Ok(())
    }
}
