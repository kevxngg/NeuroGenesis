"""Validate actual Rust coupled CSVs via chemical/electrical conservation laws.

Standard library only. Independent of the Rust RK4 and its charge-residual field.
"""
import csv
import math
from pathlib import Path
import sys

F = 6.02214076e23 * 1.602176634e-19


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return [{key: float(value) for key, value in row.items()} for row in csv.DictReader(stream)]


def close(a, b):
    return math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-28)


def validate(root):
    with (root / "experiments.csv").open(encoding="utf-8", newline="") as stream:
        metadata = list(csv.DictReader(stream))
    require({m["scenario"] for m in metadata} == {"active", "blocked", "no_atp", "pump_only", "limited_atp"}, "missing control scenarios")
    traces = {}
    for entry in metadata:
        name = entry["scenario"]
        p = {key: float(value) for key, value in entry.items() if key != "scenario"}
        rows = read_rows(root / f"{name}.csv")
        require(len(rows) == (3001 if name in {"active", "blocked", "no_atp"} else 1001), "incomplete trajectory")
        traces[name] = rows
        first = rows[0]
        max_charge_error = 0.0
        current_integral = 0.0
        previous = None
        for row in rows:
            require(all(math.isfinite(value) for value in row.values()), "nonfinite snapshot")
            require(all(row[key] >= 0 for key in ("Na_i", "Na_o", "K_i", "K_o", "Cl_i", "Cl_o", "ATP", "ADP", "Pi", "water", "protons")), "negative pool")
            require(all(0 <= row[key] <= 1 for key in ("m", "h", "n")), "invalid gate")
            for ion in ("Na", "K", "Cl"):
                require(close(row[f"{ion}_i"] + row[f"{ion}_o"], first[f"{ion}_i"] + first[f"{ion}_o"]), "ion conservation failed")
            require(close(row["ATP"] + row["ADP"], first["ATP"] + first["ADP"]), "adenine conservation failed")
            require(close(3 * row["ATP"] + 2 * row["ADP"] + row["Pi"], 3 * first["ATP"] + 2 * first["ADP"] + first["Pi"]), "phosphorus budget failed")
            require(close(first["ATP"] - row["ATP"], row["cycles"]), "ATP consumption differs from pump extent")
            # Water is many orders larger than the consumed extent. Bound the
            # subtraction error by representable spacing of the initial amount.
            require(abs(first["water"] - row["water"] - row["cycles"]) <= 4 * math.ulp(first["water"]), "hydrolysis water budget failed")
            require(close(first["Na_i"] - row["Na_i"], row["Na_out"] + 3 * row["cycles"]), "sodium transport stoichiometry failed")
            require(close(first["K_i"] - row["K_i"], row["K_out"] - 2 * row["cycles"]), "potassium transport stoichiometry failed")
            for ion, valence in (("Na", 1), ("K", 1), ("Cl", -1)):
                ci = row[f"{ion}_i"] / p["inside_volume_m3"]
                co = row[f"{ion}_o"] / p["outside_volume_m3"]
                expected = 1.380649e-23 * p["temperature_k"] / (valence * 1.602176634e-19) * math.log(co / ci)
                require(abs(expected - row[f"E{ion}"]) < 1e-12, "dynamic Nernst mismatch")
            expected_currents = {
                "INa": p["gNa"] * row["m"]**3 * row["h"] * (row["voltage_v"] - row["ENa"]),
                "IK": p["gK"] * row["n"]**4 * (row["voltage_v"] - row["EK"]),
                "ICl": p["gCl"] * (row["voltage_v"] - row["ECl"]),
            }
            for key, current in expected_currents.items():
                require(math.isclose(row[key], current, rel_tol=1e-12, abs_tol=1e-14), "channel current mismatch")
            saturation = lambda amount, volume, half: (amount / volume) / (amount / volume + half)
            expected_pump = F * p["pump_max"] * saturation(row["Na_i"], p["inside_volume_m3"], p["na_half"])**3
            expected_pump *= saturation(row["K_o"], p["outside_volume_m3"], p["k_half"])**2
            expected_pump *= saturation(row["ATP"], p["inside_volume_m3"], p["atp_half"])
            expected_pump *= saturation(row["water"], p["inside_volume_m3"], p["water_half"])
            require(math.isclose(expected_pump, row["Ipump"], rel_tol=1e-12, abs_tol=1e-18), "ATP-dependent pump current mismatch")
            ionic_delta = (row["Na_i"] - first["Na_i"]) + (row["K_i"] - first["K_i"]) - (row["Cl_i"] - first["Cl_i"])
            chemical_delta = -4 * (row["ATP"] - first["ATP"]) - 3 * (row["ADP"] - first["ADP"]) - 2 * (row["Pi"] - first["Pi"]) + (row["protons"] - first["protons"])
            capacitive_charge = p["capacitance_f_m2"] * p["area_m2"] * (row["voltage_v"] - first["voltage_v"])
            error = capacitive_charge - row["injected_charge_c"] - F * (ionic_delta + chemical_delta)
            max_charge_error = max(max_charge_error, abs(error))
            total_current = sum(row[key] for key in ("INa", "IK", "ICl", "Ipump"))
            if previous is not None:
                dt = row["time_s"] - previous["time_s"]
                require(dt > 0, "nonincreasing time")
                require(row["cycles"] >= previous["cycles"] and row["ATP"] <= previous["ATP"], "forward pump extent or ATP budget reversed")
                current_integral += p["area_m2"] * dt / 2 * (total_current + sum(previous[key] for key in ("INa", "IK", "ICl", "Ipump")))
            previous = row
        require(max_charge_error < 1e-21, f"{name}: capacitor and chemical charge disagree")
        require(abs(capacitive_charge - rows[-1]["injected_charge_c"] + current_integral) < 1e-16, "independent integrated current balance failed")
        print(f"{name}: conservation passed; max independent charge residual={max_charge_error:.3e} C")

    require(traces["active"][-1]["cycles"] > 0, "active pump did not consume ATP")
    require(max(r["voltage_v"] for r in traces["active"]) > 0.020, "active model did not spike")
    for name in ("blocked", "no_atp"):
        require(all(r["Ipump"] == 0 and r["cycles"] == 0 for r in traces[name]), "pump moved ions without ATP/capacity")
    require(all(a["voltage_v"] == b["voltage_v"] for a, b in zip(traces["blocked"], traces["no_atp"])), "zero ATP differs from blocked pump control")
    require(max(abs(a["voltage_v"] - b["voltage_v"]) for a, b in zip(traces["active"], traces["blocked"])) > 1e-5, "pump did not affect membrane")
    pump = traces["pump_only"]
    require(pump[-1]["voltage_v"] < pump[0]["voltage_v"], "isolated pump failed to hyperpolarize")
    limited = traces["limited_atp"]
    require(limited[-1]["ATP"] < limited[0]["ATP"] * 1e-4, "limited ATP was not consumed")
    require(limited[-1]["Ipump"] < limited[0]["Ipump"] * 1e-4, "pump did not slow with ATP depletion")
    print("Coupled Rust CSV validation passed: dynamic gradients, ATP budgets, charge, and intervention controls.")


if __name__ == "__main__":
    validate(Path(sys.argv[1] if len(sys.argv) > 1 else "output/coupled"))
