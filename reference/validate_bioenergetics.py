"""Independent atom, redox, ATP and capacitor balances for actual Rust CSVs."""
from constants import K_B, E
import csv
import math
from pathlib import Path
import sys
from validate_coupled import F, close, read_rows, require

# Explicit protonation conventions: C,H,N,O,P,charge. The buffer core is
# constant; buffer_H counts only its variable bound proton and positive charge.
COMPOSITION = {
    "ATP": (10,12,5,13,3,-4), "ADP": (10,12,5,10,2,-3), "AMP": (10,12,5,7,1,-2),
    "Pi": (0,1,0,4,1,-2), "water": (0,2,0,1,0,0), "protons": (0,1,0,0,0,1),
    "buffer_H": (0,1,0,0,0,1), "glucose": (6,12,0,6,0,0), "pyruvate": (3,3,0,3,0,-1),
    "lactate": (3,5,0,3,0,-1), "O2": (0,0,0,2,0,0), "CO2": (1,0,0,2,0,0),
    "NAD": (21,26,7,14,2,-1), "NADH": (21,27,7,14,2,-2),
    "FAD": (27,31,9,15,2,-2), "FADH2": (27,33,9,15,2,-2),
}


def elements(row):
    return [math.fsum(row[key] * formula[i] for key, formula in COMPOSITION.items()) for i in range(5)]


def charge(row):
    return math.fsum(row[key] * formula[5] for key, formula in COMPOSITION.items()) + row["Na_i"] + row["K_i"] - row["Cl_i"]


def validate(root):
    with (root / "experiments.csv").open(encoding="utf-8", newline="") as stream:
        metadata = list(csv.DictReader(stream))
    expected_names = {"aerobic", "no_glucose", "no_oxygen", "anaerobic_lactate", "uncoupled", "no_phosphate", "fuel_and_recycling"}
    require(len(metadata) == len(expected_names) and {r["scenario"] for r in metadata} == expected_names, "missing fuel controls")
    traces = {}
    for entry in metadata:
        name = entry["scenario"]
        p = {key: float(value) for key, value in entry.items() if key != "scenario"}
        rows = read_rows(root / f"{name}.csv"); traces[name] = rows
        require(len(rows) == int(p["steps"] / p["sample_every"]) + 1, "incomplete trajectory")
        first = rows[0]; original_atoms = elements(first); original_charge = charge(first)
        maximum_error = 0.0
        for row in rows:
            require(all(math.isfinite(v) for v in row.values()), "nonfinite snapshot")
            require(all(row[key] >= 0 for key in COMPOSITION), "negative chemical inventory")
            require(all(row[key] > 0 for key in ("Na_i", "Na_o", "K_i", "K_o", "Cl_i", "Cl_o")), "nonpositive ionic pool")
            require(all(0 <= row[key] <= 1 for key in ("m", "h", "n")), "invalid gate")
            for element, current, initial in zip("CHNOP", elements(row), original_atoms):
                require(close(current, initial), f"{name}: {element} atom balance failed")
            for ion in ("Na", "K", "Cl"):
                require(close(row[f"{ion}_i"] + row[f"{ion}_o"], first[f"{ion}_i"] + first[f"{ion}_o"]), "ion balance failed")
            require(close(row["NAD"] + row["NADH"], first["NAD"] + first["NADH"]), "NAD redox pool failed")
            require(close(row["FAD"] + row["FADH2"], first["FAD"] + first["FADH2"]), "FAD redox pool failed")
            produced = 2 * row["G"] + row["T"] + p["yield_n"] * row["NR"] + p["yield_f"] * row["FR"]
            require(close(produced, row["food_ATP"]), "ATP pathway accounting failed")
            require(close(row["ATP"] - first["ATP"], produced + row["ak_extent"] - row["cycles"]), "ATP supply-demand ledger failed")
            require(close(row["ADP"] - first["ADP"], row["cycles"] - 2 * row["ak_extent"] - produced), "ADP supply-demand ledger failed")
            require(close(row["AMP"] - first["AMP"], row["ak_extent"]), "AMP ledger failed")
            require(close(first["glucose"] - row["glucose"], row["G"]), "glucose use failed")
            require(close(first["O2"] - row["O2"], 0.5 * (row["NR"] + row["FR"])), "oxygen/redox balance failed")
            require(close(row["CO2"] - first["CO2"], 3 * row["T"]), "carbon oxidation failed")
            require(produced <= 32 * row["G"] + 1e-28, "ATP exceeded ideal fuel bound")
            require(0 <= row["buffer_H"] <= p["buffer_total"], "buffer capacity exceeded")
            h = row["protons"] / p["inside_volume_m3"]
            expected_bound = p["buffer_total"] * h / (h + p["buffer_kd"])
            require(close(row["buffer_H"], expected_bound), "buffer equilibrium failed")
            for ion, valence in (("Na",1), ("K",1), ("Cl",-1)):
                ci = row[f"{ion}_i"] / p["inside_volume_m3"]; co = row[f"{ion}_o"] / p["outside_volume_m3"]
                reversal = K_B * p["temperature_k"] / (valence * E) * math.log(co / ci)
                require(abs(reversal - row[f"E{ion}"]) < 1e-12, "Nernst feedback failed")
            capacitor = p["capacitance_f_m2"] * p["area_m2"] * (row["voltage_v"] - first["voltage_v"])
            error = capacitor - row["injected_charge_c"] - F * (charge(row) - original_charge)
            maximum_error = max(maximum_error, abs(error))
        require(maximum_error < 1e-21, "chemical and membrane charge disagree")
        print(f"{name}: C/H/N/O/P, redox and ATP budgets passed; max independent charge residual={maximum_error:.3e} C")

    aerobic, starved = traces["aerobic"], traces["no_glucose"]
    require(aerobic[-1]["NR"] > 0 and aerobic[-1]["FR"] > 0 and aerobic[-1]["CO2"] > 0, "respiration failed")
    require(all(r["food_ATP"] == 0 for r in starved), "fuel ATP appeared without substrate")
    require(aerobic[-1]["ATP"] > starved[-1]["ATP"] and aerobic[-1]["Ipump"] > starved[-1]["Ipump"], "fuel did not sustain pump")
    require(max(abs(a["voltage_v"] - b["voltage_v"]) for a,b in zip(aerobic,starved)) > 1e-4, "membrane did not respond to fuel")
    require(all(r["NR"] == r["FR"] == 0 for r in traces["no_oxygen"]), "oxidative respiration continued without oxygen")
    require(traces["no_oxygen"][-1]["G"] > 0, "anoxia incorrectly shut off glycolysis")
    lactate = traces["anaerobic_lactate"][-1]
    require(lactate["L"] > 0 and lactate["T"] == 0 and close(lactate["food_ATP"], 2 * lactate["G"]), "anaerobic route failed")
    uncoupled = traces["uncoupled"][-1]
    require(uncoupled["NR"] > 0 and close(uncoupled["food_ATP"], 2 * uncoupled["G"] + uncoupled["T"]), "uncoupling control failed")
    require(all(r["food_ATP"] == 0 for r in traces["no_phosphate"]), "ATP made without phosphate")
    combined = traces["fuel_and_recycling"][-1]
    require(combined["ak_extent"] > 0 and combined["G"] > 0 and combined["cycles"] > 0, "recycling did not prime fuel production")
    print("Fuel metabolism Rust CSV validation passed: glucose, oxygen, ATP, pump and membrane intervention controls.")


if __name__ == "__main__":
    validate(Path(sys.argv[1] if len(sys.argv) > 1 else "output/bioenergetics"))
