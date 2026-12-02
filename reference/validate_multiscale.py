"""Check actual Rust experiment CSVs using independent physical invariants.

Run the Rust multiscale example first. Standard library only. These are numerical
and model checks, not experimental validation of a biological brain.
"""
from constants import K_B, E
import csv
import math
from pathlib import Path
import sys


def rows(root, name):
    with (root / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def validate(root):
    ions = rows(root, "ions.csv")
    require(len(ions) == 4, "missing ion experiment")
    for row in ions:
        z = int(row["charge_e"])
        inside, outside = float(row["inside_mol_m3"]), float(row["outside_mol_m3"])
        thermal = K_B * float(row["temperature_k"]) / E
        expected = thermal / z * math.log(outside / inside)
        require(abs(expected - float(row["nernst_v"])) < 1e-11, "Nernst reference mismatch")

    trace = rows(root, "membrane.csv")
    require(len(trace) == 4001, "missing membrane samples")
    injected_charge = 0.0
    ionic_charge = 0.0
    voltages = []
    maximum_current_mismatch = 0.0
    previous = None
    for row in trace:
        values = {key: float(value) for key, value in row.items()}
        require(all(math.isfinite(value) for value in values.values()), "nonfinite membrane sample")
        v, m, h, n = (values[key] for key in ("voltage_v", "m", "h", "n"))
        voltages.append(v)
        require(all(0 <= gate <= 1 for gate in (m, h, n)), "gate outside probability range")
        # Recompute ionic current from voltage/gates rather than trusting logged totals.
        expected_current = 1200 * m**3 * h * (v - 0.050) + 360 * n**4 * (v + 0.077) + 3 * (v + 0.0543)
        ionic_current = sum(values[key] for key in ("sodium_a_m2", "potassium_a_m2", "leak_a_m2"))
        maximum_current_mismatch = max(maximum_current_mismatch, abs(ionic_current - expected_current))
        if previous is not None:
            dt = values["time_s"] - previous["time_s"]
            require(dt > 0, "nonincreasing experiment time")
            injected_charge += values["injected_a_m2"] * dt
            previous_ionic = sum(previous[key] for key in ("sodium_a_m2", "potassium_a_m2", "leak_a_m2"))
            ionic_charge += (ionic_current + previous_ionic) * dt / 2
        previous = values
    charge_residual = 0.01 * (voltages[-1] - voltages[0]) - injected_charge + ionic_charge
    require(maximum_current_mismatch < 1e-8, "ionic current recomputation mismatch")
    require(abs(charge_residual) < 1e-6, "integrated membrane charge balance failed")
    require(0.020 < max(voltages) < 0.050, "missing or invalid action potential")
    require(min(voltages) < -0.070, "missing afterhyperpolarization")

    for name, target_count in (("excitatory", 1), ("inhibitory", 0)):
        circuit = rows(root, f"circuit_{name}.csv")
        require(len(circuit) == 3000, "missing circuit samples")
        source = [float(r["time_s"]) for r in circuit if r["source_spike"] == "1"]
        target = [float(r["time_s"]) for r in circuit if r["target_spike"] == "1"]
        require(len(source) == 1 and len(target) == target_count, f"unexpected {name} circuit spike counts")
        if target:
            require(target[0] > source[0] + 0.001, "causality/delay violated")

    curve = rows(root, "stdp.csv")
    require(len(curve) == 51, "missing plasticity samples")
    for row in curve:
        lag, initial, final = (float(row[key]) for key in ("post_minus_pre_s", "initial_weight_s_m2", "final_weight_s_m2"))
        expected = initial + (0.05 if lag > 0 else -0.06) * math.exp(-abs(lag) / 0.020) if lag else initial
        require(abs(final - expected) < 1e-11, "STDP pair curve mismatch")

    print("Rust CSV validation passed: Nernst, ionic currents, integrated charge, spikes, delay and STDP.")
    print(f"Integrated charge residual: {charge_residual:.3e} C/m2")
    print(f"Action-potential peak: {max(voltages) * 1000:.3f} mV")


if __name__ == "__main__":
    validate(Path(sys.argv[1] if len(sys.argv) > 1 else "output/multiscale"))
