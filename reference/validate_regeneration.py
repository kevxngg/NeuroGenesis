"""Independent chemical/electrical checks of Rust ATP-regeneration trajectories."""
import csv
import math
from pathlib import Path
import sys
from validate_coupled import F, close, read_rows, require


def validate(root):
    with (root / "experiments.csv").open(encoding="utf-8", newline="") as stream:
        metadata = list(csv.DictReader(stream))
    names = {"regeneration", "disabled", "isolated", "reverse", "no_substrate", "limited_reserve"}
    require(len(metadata) == len(names) and {m["scenario"] for m in metadata} == names, "missing regeneration controls")
    traces = {}
    for entry in metadata:
        name = entry["scenario"]
        p = {key: float(value) for key, value in entry.items() if key != "scenario"}
        rows = read_rows(root / f"{name}.csv")
        require(len(rows) == int(p["steps"]) + 1, "incomplete experiment")
        traces[name] = rows
        first = rows[0]
        total = first["ATP"] + first["ADP"] + first["AMP"]
        phosphoryl = 3 * first["ATP"] + 2 * first["ADP"] + first["AMP"] + first["Pi"]
        maximum_error = 0.0
        for row in rows:
            require(all(math.isfinite(value) for value in row.values()), "nonfinite snapshot")
            require(all(row[key] >= 0 for key in ("Na_i", "Na_o", "K_i", "K_o", "Cl_i", "Cl_o", "ATP", "ADP", "AMP", "Pi", "water", "protons")), "negative inventory")
            require(all(0 <= row[key] <= 1 for key in ("m", "h", "n")), "invalid membrane gate")
            require(close(row["ATP"] + row["ADP"] + row["AMP"], total), "adenylate conservation failed")
            require(close(3 * row["ATP"] + 2 * row["ADP"] + row["AMP"] + row["Pi"], phosphoryl), "phosphorus conservation failed")
            require(close(row["ATP"] - first["ATP"], row["ak_extent"] - row["cycles"]), "ATP source/sink ledger failed")
            require(close(row["ADP"] - first["ADP"], row["cycles"] - 2 * row["ak_extent"]), "ADP ledger failed")
            require(close(row["AMP"] - first["AMP"], row["ak_extent"]), "AMP ledger failed")
            require(close(row["Pi"] - first["Pi"], row["cycles"]), "phosphate ledger failed")
            require(abs(first["water"] - row["water"] - row["cycles"]) <= 4 * math.ulp(first["water"]), "water ledger failed")
            require(close(row["protons"] - first["protons"], row["cycles"]), "proton ledger failed")
            # AK alone cannot increase ATP + 0.5 ADP; only the pump lowers it.
            expected_bonds = first["ATP"] + 0.5 * first["ADP"] - 0.5 * row["cycles"]
            require(close(row["ATP"] + 0.5 * row["ADP"], expected_bonds), "adenylate energy was created")
            require(row["cycles"] <= 2 * first["ATP"] + first["ADP"] + 1e-28, "pump exceeded finite adenylate reserve")
            for ion in ("Na", "K", "Cl"):
                require(close(row[f"{ion}_i"] + row[f"{ion}_o"], first[f"{ion}_i"] + first[f"{ion}_o"]), "ion inventory failed")
            require(close(first["Na_i"] - row["Na_i"], row["Na_out"] + 3 * row["cycles"]), "sodium pump coupling failed")
            require(close(first["K_i"] - row["K_i"], row["K_out"] - 2 * row["cycles"]), "potassium pump coupling failed")
            atp, adp, amp = (row[key] / p["inside_volume_m3"] for key in ("ATP", "ADP", "AMP"))
            expected_rate = p["kinase_forward"] * (adp * adp - atp * amp / p["equilibrium_ratio"]) * p["inside_volume_m3"]
            require(math.isclose(row["ak_rate"], expected_rate, rel_tol=1e-12, abs_tol=1e-27), "reversible kinase rate failed")
            ionic_delta = row["Na_i"] - first["Na_i"] + row["K_i"] - first["K_i"] - row["Cl_i"] + first["Cl_i"]
            chemical_delta = -4 * (row["ATP"] - first["ATP"]) - 3 * (row["ADP"] - first["ADP"]) - 2 * (row["AMP"] - first["AMP"]) - 2 * (row["Pi"] - first["Pi"]) + row["protons"] - first["protons"]
            cap = p["capacitance_f_m2"] * p["area_m2"] * (row["voltage_v"] - first["voltage_v"])
            error = cap - row["injected_charge_c"] - F * (ionic_delta + chemical_delta)
            maximum_error = max(maximum_error, abs(error))
        require(maximum_error < 1e-21, "chemical and capacitor charge disagree")
        print(f"{name}: budgets passed; max independent charge residual={maximum_error:.3e} C")

    enabled, disabled = traces["regeneration"], traces["disabled"]
    require(enabled[-1]["ATP"] > 0 and enabled[-1]["cycles"] > 0, "regeneration did not restart pump")
    require(all(row["ATP"] == 0 and row["cycles"] == 0 for row in disabled), "disabled pathway generated ATP")
    require(max(abs(a["voltage_v"] - b["voltage_v"]) for a, b in zip(enabled, disabled)) > 1e-5, "membrane did not respond to ATP recovery")
    require(abs(enabled[-1]["ENa"] - disabled[-1]["ENa"]) > 1e-8, "gradients did not respond to pump restart")
    isolated = traces["isolated"]
    require(abs(isolated[-1]["ATP"] / 1e-15 - 2 / 3) < 1e-6, "isolated equilibrium mismatch")
    require(all(row["voltage_v"] == isolated[0]["voltage_v"] for row in isolated), "neutral intracellular reaction moved capacitor charge")
    reverse = traces["reverse"]
    require(reverse[-1]["ak_extent"] < 0 and reverse[-1]["ADP"] > 0, "reverse reaction did not operate")
    require(all(row["ATP"] == row["ADP"] == row["AMP"] == row["cycles"] == 0 for row in traces["no_substrate"]), "ATP appeared without substrates")
    limited = traces["limited_reserve"]
    maximum_current = max(row["Ipump"] for row in limited)
    require(maximum_current > 0 and limited[-1]["Ipump"] < maximum_current * 0.05, "finite reserve did not limit sustained pumping")
    print("Regeneration Rust CSV validation passed: ATP recovery, reversal, finite reserve and membrane feedback.")


if __name__ == "__main__":
    validate(Path(sys.argv[1] if len(sys.argv) > 1 else "output/regeneration"))
