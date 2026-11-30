//! Exact composition and stoichiometric events. No bond or reaction-rate solver.
use std::collections::BTreeMap;

/// (atomic number, neutron count) -> number of nuclei, with isotope identity kept.
pub type Nuclei = BTreeMap<(u16, u16), u64>;

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct Species {
    id: String,
    nuclei: Nuclei,
    charge_e: i32,
}

impl Species {
    /// A composition declaration, not proof of molecular structure or stability.
    pub fn new(id: &str, atoms: &[(u16, u16, u64)], charge_e: i32) -> Result<Self, &'static str> {
        if id.trim().is_empty() || atoms.is_empty() {
            return Err("species needs an id and nuclei");
        }
        let mut nuclei = Nuclei::new();
        for &(z, neutrons, count) in atoms {
            if !(1..=118).contains(&z) || count == 0 {
                return Err("invalid nuclear composition");
            }
            let value = nuclei.entry((z, neutrons)).or_insert(0u64);
            *value = value.checked_add(count).ok_or("nuclear count overflow")?;
        }
        let result = Self {
            id: id.to_owned(),
            nuclei,
            charge_e,
        };
        result.electron_count()?;
        Ok(result)
    }
    pub fn electron() -> Self {
        Self {
            id: "e-".to_owned(),
            nuclei: Nuclei::new(),
            charge_e: -1,
        }
    }
    pub fn id(&self) -> &str {
        &self.id
    }
    pub fn nuclei(&self) -> &Nuclei {
        &self.nuclei
    }
    pub fn charge_e(&self) -> i32 {
        self.charge_e
    }
    pub fn electron_count(&self) -> Result<u64, &'static str> {
        let protons = self
            .nuclei
            .iter()
            .try_fold(0u64, |total, (&(z, _), &count)| {
                let contribution = count
                    .checked_mul(u64::from(z))
                    .ok_or("proton count overflow")?;
                total
                    .checked_add(contribution)
                    .ok_or("proton count overflow")
            })?;
        u64::try_from(i128::from(protons) - i128::from(self.charge_e))
            .map_err(|_| "negative or overflowing electron count")
    }
}

#[derive(Debug, Clone)]
pub struct Term {
    pub species: Species,
    pub coefficient: u32,
}

#[derive(Debug, Clone)]
pub struct Reaction {
    reactants: Vec<Term>,
    products: Vec<Term>,
}

pub type Inventory = BTreeMap<Species, u64>;

fn totals(terms: &[Term]) -> Result<(Nuclei, i128), &'static str> {
    let mut nuclei = Nuclei::new();
    let mut charge = 0i128;
    for term in terms {
        for (&isotope, &count) in term.species.nuclei() {
            let increment = count
                .checked_mul(u64::from(term.coefficient))
                .ok_or("stoichiometric overflow")?;
            let value = nuclei.entry(isotope).or_insert(0u64);
            *value = value
                .checked_add(increment)
                .ok_or("stoichiometric overflow")?;
        }
        charge = charge
            .checked_add(i128::from(term.species.charge_e()) * i128::from(term.coefficient))
            .ok_or("charge overflow")?;
    }
    Ok((nuclei, charge))
}

impl Reaction {
    /// Admit only equations conserving every isotope and electric charge.
    pub fn new(reactants: Vec<Term>, products: Vec<Term>) -> Result<Self, &'static str> {
        if reactants.is_empty()
            || products.is_empty()
            || reactants
                .iter()
                .chain(&products)
                .any(|t| t.coefficient == 0)
        {
            return Err("reaction needs positive coefficients on both sides");
        }
        if totals(&reactants)? != totals(&products)? {
            return Err("reaction does not conserve nuclei and charge");
        }
        Ok(Self {
            reactants,
            products,
        })
    }

    /// Apply externally prescribed reaction events transactionally. This supplies
    /// bookkeeping only: no activation energy, rate, spontaneity or light source.
    pub fn fire(&self, inventory: &mut Inventory, events: u32) -> Result<(), &'static str> {
        if events == 0 {
            return Err("event count must be positive");
        }
        let mut next = inventory.clone();
        for term in &self.reactants {
            let amount = u64::from(term.coefficient) * u64::from(events);
            let available = next.get_mut(&term.species).ok_or("missing reactant")?;
            *available = available
                .checked_sub(amount)
                .ok_or("insufficient reactant")?;
        }
        for term in &self.products {
            let amount = u64::from(term.coefficient) * u64::from(events);
            let available = next.entry(term.species.clone()).or_insert(0);
            *available = available
                .checked_add(amount)
                .ok_or("product count overflow")?;
        }
        *inventory = next;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn species(id: &str, atoms: &[(u16, u16, u64)], q: i32) -> Species {
        Species::new(id, atoms, q).unwrap()
    }
    fn term(s: &Species, coefficient: u32) -> Term {
        Term {
            species: s.clone(),
            coefficient,
        }
    }
    #[test]
    fn water_synthesis_preserves_atoms_and_consumes_exact_counts() {
        let h2 = species("H2", &[(1, 0, 2)], 0);
        let o2 = species("O2", &[(8, 8, 2)], 0);
        let water = species("H2O", &[(1, 0, 2), (8, 8, 1)], 0);
        let reaction =
            Reaction::new(vec![term(&h2, 2), term(&o2, 1)], vec![term(&water, 2)]).unwrap();
        let mut inventory = Inventory::from([(h2.clone(), 10), (o2.clone(), 4)]);
        reaction.fire(&mut inventory, 3).unwrap();
        assert_eq!(inventory[&h2], 4);
        assert_eq!(inventory[&o2], 1);
        assert_eq!(inventory[&water], 6);
        let before = inventory.clone();
        assert!(reaction.fire(&mut inventory, 2).is_err());
        assert_eq!(inventory, before);
        assert!(Reaction::new(vec![term(&h2, 1), term(&o2, 1)], vec![term(&water, 1)]).is_err());
    }
    #[test]
    fn ionization_needs_a_free_electron_to_conserve_charge() {
        let na = species("Na", &[(11, 12, 1)], 0);
        let ion = species("Na+", &[(11, 12, 1)], 1);
        assert!(Reaction::new(vec![term(&na, 1)], vec![term(&ion, 1)]).is_err());
        let electron = Species::electron();
        assert_eq!(na.electron_count().unwrap(), 11);
        assert_eq!(ion.electron_count().unwrap(), 10);
        assert_eq!(electron.electron_count().unwrap(), 1);
        let reaction =
            Reaction::new(vec![term(&na, 1)], vec![term(&ion, 1), term(&electron, 1)]).unwrap();
        let mut inventory = Inventory::from([(na, 1)]);
        reaction.fire(&mut inventory, 1).unwrap();
        assert_eq!(inventory[&electron], 1);
    }
    #[test]
    fn isotopes_cannot_be_transmuted_by_a_chemical_event() {
        let hydrogen = species("H", &[(1, 0, 1)], 0);
        let deuterium = species("D", &[(1, 1, 1)], 0);
        assert!(Reaction::new(vec![term(&hydrogen, 1)], vec![term(&deuterium, 1)]).is_err());
    }
    #[test]
    fn salt_dissociation_balances_charge() {
        let salt = species("NaCl", &[(11, 12, 1), (17, 18, 1)], 0);
        let na = species("Na+", &[(11, 12, 1)], 1);
        let cl = species("Cl-", &[(17, 18, 1)], -1);
        assert!(Reaction::new(vec![term(&salt, 1)], vec![term(&na, 1), term(&cl, 1)]).is_ok());
    }
    #[test]
    fn invalid_counts_and_overflows_are_rejected() {
        assert!(Species::new("", &[(1, 0, 1)], 0).is_err());
        assert!(Species::new("H", &[(1, 0, 0)], 0).is_err());
        assert!(Species::new("H", &[(1, 0, 1)], 2).is_err());
        assert!(Species::new("X", &[(0, 0, 1)], 0).is_err());
        assert!(Species::new("X", &[(118, 0, u64::MAX)], 0).is_err());
        let a = species("A", &[(1, 0, 1)], 0);
        let b = species("B", &[(1, 0, 1)], 0);
        let reaction = Reaction::new(vec![term(&a, 1)], vec![term(&b, 1)]).unwrap();
        let mut inventory = Inventory::from([(a, 1), (b, u64::MAX)]);
        let before = inventory.clone();
        assert!(reaction.fire(&mut inventory, 1).is_err());
        assert_eq!(inventory, before);
        assert!(reaction.fire(&mut inventory, 0).is_err());
    }
}
