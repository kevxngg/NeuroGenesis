"""Independent conservation and chemiosmotic checks on actual Rust trajectories."""
import csv
import math
from pathlib import Path
import sys
from validate_coupled import F, close, read_rows, require
from validate_bioenergetics import COMPOSITION, elements, charge

R = 8.31446261815324


def atoms(row):
    result = elements(row)
    result[1] += row["ims_H"] + row["ims_bound"]
    return result


def validate(root):
    with (root / "experiments.csv").open(encoding="utf-8", newline="") as stream:
        metadata = list(csv.DictReader(stream))
    names = {"fuel", "redox", "synthase_blocked", "no_oxygen", "high_leak", "no_phosphate", "precharged"}
    require(len(metadata) == len(names) and {e["scenario"] for e in metadata} == names, "missing controls")
    traces = {}
    for entry in metadata:
        name = entry["scenario"]
        p = {k: float(v) for k, v in entry.items() if k != "scenario"}
        rows = read_rows(root / f"{name}.csv")
        traces[name] = rows
        require(len(rows) == int(p["steps"] / p["sample_every"]) + 1, "incomplete trace")
        first = rows[0]
        original = atoms(first)
        original_q = charge(first) + first["ims_H"] + first["ims_bound"]
        max_charge = 0.0
        max_inner_charge = 0.0
        for row in rows:
            require(all(math.isfinite(v) for v in row.values()), "nonfinite output")
            require(all(row[k] >= 0 for k in COMPOSITION), "negative chemical pool")
            require(row["ims_H"] > 0 and row["protons"] > 0, "depleted proton compartment")
            require(row["synth_ATP"] >= 0 and row["synth_rate"] >= 0, "negative forward synthase")
            for element, value, start in zip("CHNOP", atoms(row), original):
                require(close(value, start), f"{name}: {element} atom balance")
            for pair in (("NAD", "NADH"), ("FAD", "FADH2"), ("ATP", "ADP", "AMP")):
                require(close(sum(row[k] for k in pair), sum(first[k] for k in pair)), "cofactor conservation")
            for ion in ("Na", "K", "Cl"):
                require(row[f"{ion}_i"] > 0 and row[f"{ion}_o"] > 0, "invalid ionic pool")
                require(close(row[f"{ion}_i"] + row[f"{ion}_o"], first[f"{ion}_i"] + first[f"{ion}_o"]), "ion conservation")
                valence = -1 if ion == "Cl" else 1
                ratio = (row[f"{ion}_o"] / p["outside_volume_m3"]) / (row[f"{ion}_i"] / p["inside_volume_m3"])
                # Use the same exact k_B*N_A underlying the Rust Nernst law.
                reversal = 1.380649e-23 * p["temperature_k"] / (valence * 1.602176634e-19) * math.log(ratio)
                require(abs(row[f"E{ion}"] - reversal) < 1e-12, "ionic feedback/Nernst")
            produced = 2 * row["G"] + row["T"] + row["synth_ATP"]
            require(close(row["food_ATP"], produced), "double counted respiratory ATP")
            require(close(row["ATP"] - first["ATP"], produced + row["ak_extent"] - row["cycles"]), "ATP supply-demand")
            require(close(first["O2"] - row["O2"], .5 * (row["NR"] + row["FR"])), "oxygen stoichiometry")
            require(close(row["CO2"] - first["CO2"], 3 * row["T"]), "CO2 stoichiometry")
            z = 10 * row["NR"] + 6 * row["FR"] - p["h_per_atp"] * row["synth_ATP"] - row["leak_extent"]
            require(close(z, row["transferred_H"]), "proton transfer stoichiometry")
            ims_change = row["ims_H"] + row["ims_bound"] - first["ims_H"] - first["ims_bound"]
            require(close(ims_change, z), "finite IMS proton ledger")
            matrix_change = row["protons"] + row["buffer_H"] - first["protons"] - first["buffer_H"]
            chemical_h = row["cycles"] + 2 * row["G"] + 2 * row["T"] - row["NR"] - row["L"] - row["synth_ATP"]
            require(close(matrix_change + ims_change, chemical_h), "total exchangeable protons")
            for free, bound, total, kd, volume in (
                (row["ims_H"], row["ims_bound"], p["ims_buffer"], p["ims_kd"], p["ims_volume"]),
                (row["protons"], row["buffer_H"], p["buffer_total"], p["buffer_kd"], p["inside_volume_m3"]),
            ):
                require(0 <= bound <= total, "finite buffer overdrawn")
                require(close(bound, total * free / (free + kd * volume)), "buffer equilibrium")
            inner_error = p["mito_capacitance"] * (row["psi"] - first["psi"]) - F * z
            max_inner_charge = max(max_inner_charge, abs(inner_error))
            expected_pmf = row["psi"] + R * p["temperature_k"] / F * math.log(
                (row["ims_H"] / p["ims_volume"]) / (row["protons"] / p["inside_volume_m3"]))
            require(abs(expected_pmf - row["pmf"]) < 1e-12, "PMF concentration/voltage sign")
            affinity = p["h_per_atp"] * F * row["pmf"] - p["atp_load"]
            if affinity <= 0:
                require(row["synth_rate"] == 0, "ATP synthesized below effective energy load")
            require(row["leak_rate"] * row["pmf"] >= 0, "leak creates electrochemical energy")
            for drive, energy, stoich in (("nad_drive", "nad_energy", 10), ("fad_drive", "fad_energy", 6)):
                require(0 <= row[drive] <= 1, "invalid respiratory drive")
                if p[energy] - stoich * F * row["pmf"] <= 0:
                    require(row[drive] == 0, "respiration pumps above effective redox budget")
            capacitor = p["capacitance_f_m2"] * p["area_m2"] * (row["voltage_v"] - first["voltage_v"])
            current_q = charge(row) + row["ims_H"] + row["ims_bound"]
            error = capacitor - row["injected_charge_c"] - F * (current_q - original_q)
            max_charge = max(max_charge, abs(error))
        require(max_inner_charge < 1e-23, "inner membrane capacitor imbalance")
        require(max_charge < 1e-21, "plasma membrane/global chemical charge imbalance")
        print(f"{name}: atom/proton/ATP/PMF checks passed; charge residuals plasma={max_charge:.3e}, inner={max_inner_charge:.3e} C")
    end = {k: v[-1] for k, v in traces.items()}
    require(end["fuel"]["G"] > 0 and end["fuel"]["T"] > 0 and end["fuel"]["synth_ATP"] > 0, "fuel chain inactive")
    require(end["redox"]["synth_ATP"] > 0 and end["redox"]["cycles"] > end["synthase_blocked"]["cycles"], "synthase did not sustain pump")
    require(max(abs(a["voltage_v"]-b["voltage_v"]) for a,b in zip(traces["redox"],traces["synthase_blocked"])) > 1e-4, "membrane lacks ATP feedback")
    require(end["synthase_blocked"]["synth_ATP"] == 0 and end["synthase_blocked"]["O2"] > end["redox"]["O2"], "respiratory backpressure absent")
    require(end["no_oxygen"]["NR"] == end["no_oxygen"]["FR"] == end["no_oxygen"]["synth_ATP"] == 0, "ATP from uncharged anoxia")
    require(end["high_leak"]["O2"] < end["redox"]["O2"] and end["high_leak"]["synth_ATP"] < .1*end["redox"]["synth_ATP"], "uncoupling failed")
    require(end["no_phosphate"]["synth_ATP"] == 0, "ATP without phosphate")
    require(0 < end["precharged"]["synth_ATP"] and end["precharged"]["psi"] < traces["precharged"][0]["psi"], "stored gradient did not discharge")
    print("Seven chemiosmosis interventions passed.")


if __name__ == "__main__":
    validate(Path(sys.argv[1] if len(sys.argv) > 1 else "output/mitochondria"))
