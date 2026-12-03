//! Existing v0.15 calibrated cell fixture, shared by experiments and integration checks.
use neurogenesis_atomic_core::constants::thermal_voltage_v;
use neurogenesis_atomic_core::{
    bioenergetics::{Bioenergetics, FuelKinetics, FuelPools, ProtonBuffer},
    coupled::{
        CoupledNeuron, CoupledParameters, Geometry, InitialConditions, HH_SQUID_TEMPERATURE_K,
    },
    enzyme_calibration::EnzymeCalibration,
    metabolism::{MolarPools, PumpKinetics},
    mitochondrial_transport::MitochondrialTransport,
    redox_shuttles::NadPool,
    regeneration::AdenylateKinase,
    shuttle_enzymes::ShuttleEnzymes,
};
pub const V: f64 = 1e-15;
pub const CONDITIONS: [&str; 5] = ["reference", "no_oxygen", "no_glucose", "no_pump", "no_atp"];

pub struct Setup {
    pub parameters: CoupledParameters,
    pub geometry: Geometry,
    pub initial: InitialConditions,
    pub bio: Bioenergetics,
    pub carrier: MitochondrialTransport,
    pub enzymes: ShuttleEnzymes,
}
impl Setup {
    pub fn build(&self) -> Result<CoupledNeuron, &'static str> {
        CoupledNeuron::new_with_enzymes(
            self.parameters,
            self.geometry,
            self.initial,
            AdenylateKinase::default(),
            0.0,
            self.bio,
            self.carrier,
            self.enzymes,
        )
    }
}

pub fn setup(condition: &str) -> Result<Setup, &'static str> {
    if !CONDITIONS.contains(&condition) {
        return Err("unknown activity condition");
    }
    let thermal = thermal_voltage_v(HH_SQUID_TEMPERATURE_K);
    let mut initial = InitialConditions {
        pools: MolarPools {
            sodium_inside: 50.0 * V,
            sodium_outside: 50.0 * (0.05 / thermal).exp() * V,
            potassium_inside: 400.0 * V,
            potassium_outside: 400.0 * (-0.077 / thermal).exp() * V,
            atp: 0.02 * V,
            adp: 2.0 * V,
            phosphate: 5.0 * V,
            water: 55000.0 * V,
            protons: 1e-4 * V,
        },
        chloride_inside_mol: 40.0 * V,
        chloride_outside_mol: 40.0 * (0.0543 / thermal).exp() * V,
        voltage_v: -0.065,
    };
    if condition == "no_atp" {
        initial.pools.atp = 0.0;
    }
    let mut bio = Bioenergetics {
        initial: FuelPools {
            glucose: V,
            oxygen: 0.2 * V,
            fad: 0.2 * V,
            ..FuelPools::default()
        },
        kinetics: FuelKinetics {
            glycolysis_max_mol_m3_s: 2.0,
            tca_max_mol_m3_s: 2.0,
            nad_respiration_max_mol_m3_s: 10.0,
            fad_respiration_max_mol_m3_s: 5.0,
            nad_atp_yield: 0.0,
            fad_atp_yield: 0.0,
            ..FuelKinetics::default()
        },
        buffer: ProtonBuffer {
            total_mol: 20.0 * V,
            ..ProtonBuffer::default()
        },
    };
    if condition == "no_oxygen" {
        bio.initial.oxygen = 0.0;
    }
    if condition == "no_glucose" {
        bio.initial.glucose = 0.0;
    }
    let mut parameters = CoupledParameters {
        pump: PumpKinetics {
            maximum_mol_m2_s: 1e-6,
            atp_half_mol_m3: 0.001,
            ..PumpKinetics::default()
        },
        ..CoupledParameters::default()
    };
    if condition == "no_pump" {
        parameters.pump.maximum_mol_m2_s = 0.0;
    }
    let mut enzymes = ShuttleEnzymes::default();
    enzymes.redox.cytosol = NadPool {
        nad: 0.5 * V,
        nadh: 0.5 * V,
    };
    let enzymes = EnzymeCalibration::human_liver()
        .with_mitochondrial_mdh2()
        .with_human_got()
        .with_got2_reverse_assay()?
        .apply(enzymes)?;
    Ok(Setup {
        parameters,
        geometry: Geometry {
            area_m2: 1e-9,
            inside_volume_m3: V,
            outside_volume_m3: V,
        },
        initial,
        bio,
        carrier: MitochondrialTransport::default(),
        enzymes,
    })
}
