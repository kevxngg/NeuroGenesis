# Plan: bomba reversible y calibración basal

Goal: optional energy-consistent 3Na/2K/ATP kinetics and explicit basal closure,
without changing legacy defaults or forcing recovery. Spec: frozen registration
`docs/science-superpowers/preregistrations/2026-11-30-basal-pump.md`.
Rust/Python standard libraries, no added dependencies. User authorizes autonomous
implementation, tests and GitHub push; one file per commit, no force push.

Approaches considered: hard affinity cutoff (cannot reproduce reversal);
full Post-Albers scheme (missing compatible rate constants); reduced reversible
mass action with shared saturating denominator (chosen, explicitly approximate).
Basal closure is a constrained inverse calculation, not measured leak conductance.

Sources: Roux 2025 DOI 10.1021/acs.jpcb.5c04069, free energy and local detailed
balance; IUPAC biochemical thermodynamics 1994 DOI 10.1351/pac199466081641,
transformed conventions; Rosing/Slater 1972 DOI 10.1016/0005-2728(72)90116-8,
environmental dependence of ATP hydrolysis. No raw rates imported. The reduced
denominator is not the published full multistate mechanism. Keep Mg and mixed
temperature/species as explicit limitations, not falsely corrected constants.

- [ ] RED tests: energy signs, 1M standard concentration, proton reference,
  stall, reversal/ATP-zero and product-zero bounds, overflow rejection,
  dissipation, basal residuals and infeasible calibration.
- [ ] Implement `pump_thermodynamics` and optional `CoupledNeuron::with_pump_model`.
  Signed pump extent allowed only in the reversible mode; extra Na/K backgrounds
  included in ionic ledgers, currents and capacitor integration at every RK stage.
- [ ] GREEN integration tests: reverse ATP generation costs ion gradients and
  protons, no substrate bypass, rollback, legacy equivalence, timestep refinement.
- [ ] Fixed repeated-stimulus experiment reuses v0.16 fixture and CSV schema.
  Independent Python checks detailed balance, pH/energy, Na/K currents and ledgers,
  all existing chemistry and convergence; paired resting controls.
- [ ] Run complete regression suite/experiments, use Linux CI for Windows blocks.
- [ ] Independent code review, document numerical outcomes and limitations,
  publish work branch after checks, verify remote SHA and CI success.
