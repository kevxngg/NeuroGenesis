# Repeated activity implementation and analysis plan

Goal: quantify ATP supply and ion-gradient recovery under repeated stimulation.
Spec: `docs/science-superpowers/questions/2026-11-30-repeated-activity.md`.
Architecture: reusable integer-step pulse protocol and recovery diagnostics;
existing CoupledNeuron remains the only dynamical engine. Export finite pools
and cumulative fluxes; Python independently reconstructs budgets and recovery.
Tech stack: Rust standard library and Python standard library only.

## Constraints and review focus
Preserve existing parameters and defaults, no resets, no silent resource supply,
one file per commit, no history rewriting. Recovery must use matched resting
trajectories, report worsening/overshoot, and handle unmeasurably small loads.
Check pulse boundaries/overflow, electrode charge, depleted ATP, anoxic residual
glycolysis, basal drift and temporal convergence. Do not assert recovery as a
software requirement: an unrecovered model is a valid negative scientific result.

## Task 1: protocol and diagnostics (TDD)
- [ ] Add `tests/activity.rs`: hand-derived pulse boundaries, finite train charge,
  invalid/overflow inputs, recovery fractions including zero/overshoot/worsening,
  and Na/K electrochemical work signs.
- [ ] Run RED before adding `src/activity.rs` and exporting it from `src/lib.rs`.
- [ ] Implement PulseTrain using integer step indices and Recovery from signed
  matched deviations; work/cycle = F*(3*ENa-2*EK-Vm), J/mol at instantaneous state.
- [ ] Run GREEN, fmt and Clippy. No kinetic change.

## Task 2: repeated-activity experiment and independent validation
- [ ] Add Python tests before validator: known linear recovery, equal-control
  cancellation, missing sample rejection and corrupted ATP/ion budgets.
- [ ] Add `examples/repeated_activity.rs`: calibrated MDH2/GOT1/GOT2 MAS profile,
  glucose enabled, no enzyme multipliers. Five 1-ms, 0.2 A/m² pulses at 20 Hz,
  starts 0.1 s, total 2 s, dt=2.5 µs. Export every 0.5 ms and full-step spikes.
- [ ] Run matched rest/train for reference, no O2, no glucose, no pump and no ATP
  (including matrix ATP zero and finite ADP; glycolysis priming is not bypassed).
  Add reference rest/train at dt=1.25 µs for convergence.
- [ ] Independent Python checks: finite nonnegative inventories, ions, CHNOP,
  chemical charge/capacitors, NAD and Q, ATP/ADP/Pi and energy-affinity gates.
  Compare deviations at 0.35 s (after last pulse settles) and 2 s; report signed
  deltas and fractions, no hidden clipping or success-based parameter changes.
- [ ] Compare with unchanged baseline at matched parameters; run old suite and
  every CI experiment/validator. Record environmental execution blocks honestly.

## Task 3: documentation, review and publication
- [ ] Document protocol, source provenance, exact results, failures and limits in
  `docs/REPEATED_ACTIVITY.md`; link README, MODELS and update CI.
- [ ] Independent code review of entire branch under requesting-code-review.
  Fix substantive findings with regression checks before publication.
- [ ] Commit each file separately, push work branch, verify remote SHA and CI.

Analysis design: deterministic paired intervention; no exclusions, stochastic
replicates, significance tests or fitted parameters. Raw CSVs remain untracked;
derived summary is reproducible. The frozen registration defines the decision
rule. Additional investigations must be labelled exploratory.

Ruling before primary analysis: correct the secondary pump-work sign to -Vm.
Export 3 Na costs 3F(ENa-Vm); import 2 K costs 2F(Vm-EK). The frozen document
had +Vm in that secondary diagnostic; it remains unchanged, and this correction
is a declared deviation. Add a RED-to-GREEN voltage-sign regression. Primary
trajectories and recovery rule are unaffected; discard the initial partial run
and regenerate all traces with the corrected diagnostic. This is not calibration.
