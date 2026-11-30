# Pre-registration: repeated activity

Frozen by this file's first single-file Git commit; do not edit after freeze.
Question: ../questions/2026-11-30-repeated-activity.md.
Plan: ../../superpowers/plans/2026-11-30-repeated-activity.md.

Primary comparison: reference train minus matched rest at 0.35 and 2 s for
intracellular sodium and extracellular potassium, with all initial amounts and
kinetics inherited from the v0.15 GOT2 experiment, except glucose is enabled
at its existing 1e-15 mol fuel-fixture value. Both compartments remain finite.
Train: five 0.2 A/m² pulses, width 1 ms, period 50 ms, first start 100 ms.
dt=2.5 µs, repeat reference pair at 1.25 µs; sample every 0.5 ms, duration 2 s.
Interventions: reference, no initial oxygen, no initial glucose, zero pump
capacity, zero initial cytosolic ATP; rest and train for each, 12 trajectories
including the finer-step reference pair. No dynamic parameter changes.

H1: both absolute matched Na_i and K_o deviations decrease between 0.35 and 2 s.
H0: at least one fails to decrease. Define fraction = 1-|delta_end|/|delta_stop|,
only for |delta_stop| > 1e-24 mol (diagnostic resolution, not biological cutoff).
H1 supported in this model if both fractions >0 and this holds at both time
steps. Otherwise report H0/indeterminate without changing parameters or horizon.
This is a deterministic model prediction, not confirmation of neuronal biology.

Secondary: ATP deficits/supply, synthase/ANT/pump extents, spike count, ENa/EK,
instantaneous pump transport work F*(3 ENa-2 EK+Vm), all initial inventories,
and resource limitations; report all controls regardless of direction. No claim
of global energy conservation: ATP load is fixed and pump kinetics irreversible.
Convergence: compare reference paired traces; max voltage difference <0.2 mV,
relative pool differences <0.1% using initial pool as normalization floor.
Any failure is reported, never silently excluded. All deterministic scenarios
fixed in advance; no statistical multiplicity corrections or p-values apply.
Runtime failure is a result about execution, not homeostasis. Unregistered
diagnostics are exploratory. Scientific interpretation remains conditional on
documented synthetic geometry, mixed assay conditions and omitted glial/Ca fluxes.
