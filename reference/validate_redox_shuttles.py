"""Independent redox, atom, charge and shuttle checks on actual Rust CSVs."""
import csv
import math
from pathlib import Path
import sys
from validate_bioenergetics import COMPOSITION
from validate_coupled import F, close, read_rows, require

R = 8.31446261815324
SPECIES = dict(COMPOSITION)
SPECIES.pop("NAD"); SPECIES.pop("NADH")
SPECIES.update({"NAD_c":COMPOSITION["NAD"],"NAD_m":COMPOSITION["NAD"],
    "NADH_c":COMPOSITION["NADH"],"NADH_m":COMPOSITION["NADH"],
    "Q":(59,90,0,4,0,0),"QH2":(59,92,0,4,0,0)})
for key, original in (("matrix_ATP", "ATP"), ("matrix_ADP", "ADP"),
                      ("matrix_Pi", "Pi"), ("matrix_water", "water"),
                      ("matrix_H", "protons"), ("matrix_bound", "buffer_H"),
                      ("ims_H", "protons"), ("ims_bound", "buffer_H")):
    SPECIES[key] = COMPOSITION[original]


def totals(row):
    return [math.fsum(row[k] * formula[i] for k, formula in SPECIES.items()) for i in range(6)]


def validate(root):
    with (root / "experiments.csv").open(encoding="utf-8", newline="") as stream:
        metadata = list(csv.DictReader(stream))
    names = {"mas", "glycerol", "blocked", "fuel_mas", "no_oxygen", "ant_blocked", "q_oxidation_blocked", "reverse_mas"}
    require(len(metadata) == len(names) and {e["scenario"] for e in metadata} == names, "missing transport controls")
    traces = {}
    for entry in metadata:
        name = entry["scenario"]
        p = {k: float(v) for k, v in entry.items() if k != "scenario"}
        rows = read_rows(root / f"{name}.csv")
        traces[name] = rows
        require(len(rows) == int(p["steps"] / p["sample_every"]) + 1, "incomplete trace")
        first = rows[0]; original = totals(first)
        original_q = original[5] + first["Na_i"] + first["K_i"] - first["Cl_i"]
        max_charge = max_inner = 0.0
        for row in rows:
            require(all(math.isfinite(v) for v in row.values()), "nonfinite output")
            require(all(row[k] >= 0 for k in SPECIES), "negative compartment inventory")
            current = totals(row)
            for element, amount, initial in zip("CHNOP", current, original):
                require(close(amount, initial), f"{name}: {element} conservation")
            for ion, valence in (("Na", 1), ("K", 1), ("Cl", -1)):
                require(row[f"{ion}_i"] > 0 and row[f"{ion}_o"] > 0, "ionic positivity")
                require(close(row[f"{ion}_i"] + row[f"{ion}_o"], first[f"{ion}_i"] + first[f"{ion}_o"]), "ion conservation")
                ratio = (row[f"{ion}_o"] / p["outside_volume_m3"]) / (row[f"{ion}_i"] / p["inside_volume_m3"])
                require(abs(row[f"E{ion}"] - 1.380649e-23 * p["temperature_k"] / (valence * 1.602176634e-19) * math.log(ratio)) < 1e-12, "Nernst feedback")
            for pair in (("NAD_c", "NADH_c"), ("NAD_m", "NADH_m"), ("Q","QH2"), ("FAD", "FADH2"), ("ATP", "ADP", "AMP"), ("matrix_ATP", "matrix_ADP")):
                require(close(sum(row[k] for k in pair), sum(first[k] for k in pair)), "adenylate/redox conservation")
            g, t, n, f, s, a, pic = (row[k] for k in ("G", "T", "NR", "FR", "synth_ATP", "ANT", "PiC"))
            mas,gps,qox=(row[k] for k in ("MAS","GPS","Qox"))
            require(close(row["NAD_c"]-first["NAD_c"],-2*g+row["L"]+mas+gps),"cytosolic NAD ledger")
            require(close(row["NAD_m"]-first["NAD_m"],-4*t+n-mas),"matrix NAD ledger")
            require(close(row["QH2"]-first["QH2"],gps-qox),"finite Q reducing equivalents")
            require(close(row["NAD"],row["NAD_c"]+row["NAD_m"]) and close(row["NADH"],row["NADH_c"]+row["NADH_m"]),"NAD summary double counted")
            reduced=sum(row[k]-first[k] for k in ("NADH_c","NADH_m","FADH2","QH2"))
            require(close(reduced,2*g+5*t-n-f-row["L"]-qox),"two-electron pair conservation")
            require(close(row["ATP"] - first["ATP"], 2*g + a + row["ak_extent"] - row["cycles"]), "ATP delivered to cytosol without ANT")
            require(close(row["ADP"] - first["ADP"], row["cycles"] - 2*row["ak_extent"] - 2*g - a), "cytosolic ADP ledger")
            require(close(row["Pi"] - first["Pi"], row["cycles"] - 2*g - pic), "cytosolic Pi ledger")
            require(close(row["matrix_ATP"] - first["matrix_ATP"], t + s - a), "matrix ATP ledger")
            require(close(row["matrix_ADP"] - first["matrix_ADP"], a - t - s), "matrix ADP ledger")
            require(close(row["matrix_Pi"] - first["matrix_Pi"], pic - t - s), "matrix phosphate ledger")
            require(close(row["food_ATP"], 2*g + t + s), "ATP counted twice")
            require(close(first["O2"] - row["O2"], .5*(n+f+qox)), "respiratory O2")
            require(close(row["CO2"] - first["CO2"], 3*t), "TCA carbon")
            raw = 10*n + 6*f + 6*qox - p["h_per_atp"]*s - row["leak_extent"] - mas
            z_h, z_q = raw - 2*pic, raw - a
            require(close(row["transferred_H"], z_h) and close(row["transfer_charge"], z_q), "protons conflated with charge")
            dh = lambda free, bound: row[free] + row[bound] - first[free] - first[bound]
            require(close(dh("ims_H", "ims_bound"), z_h), "finite IMS proton reserve")
            require(close(dh("matrix_H", "matrix_bound"), 2*t - n - s + mas - z_h), "matrix proton ledger")
            require(close(dh("protons", "buffer_H"), row["cycles"] + 2*g - row["L"] - mas - gps), "cytosolic proton ledger")
            for free, bound, capacity, kd, volume in (
                ("protons", "buffer_H", "buffer_total", "buffer_kd", "inside_volume_m3"),
                ("matrix_H", "matrix_bound", "matrix_buffer", "matrix_kd", "matrix_volume"),
                ("ims_H", "ims_bound", "ims_buffer", "ims_kd", "ims_volume"),
            ):
                require(0 <= row[bound] <= p[capacity] and row[free] > 0, "finite buffer bounds")
                require(close(row[bound], p[capacity]*row[free]/(row[free]+p[kd]*p[volume])), "proton buffer equilibrium")
            h_m = row["matrix_H"] / p["matrix_volume"]
            h_o = row["ims_H"] / p["ims_volume"]
            pmf = row["psi"] + R*p["temperature_k"]/F*math.log(h_o/h_m)
            require(abs(pmf - row["pmf"]) < 1e-12, "PMF must use matrix H+")
            u = (row["matrix_ATP"]/p["matrix_volume"])*(row["ADP"]/p["inside_volume_m3"])/p["nucleotide_scale"]**2
            v = (row["ATP"]/p["inside_volume_m3"])*(row["matrix_ADP"]/p["matrix_volume"])/p["nucleotide_scale"]**2
            bias = 1/(1+math.exp(-F*row["psi"]/(R*p["temperature_k"])))
            ant_rate = p["ant_max"]*(bias*u-(1-bias)*v)/(1+u+v)
            require(close(row["ANT_rate"], ant_rate), "reversible ANT/voltage kinetics")
            u_pi = row["Pi"]/p["inside_volume_m3"]/p["phosphate_scale"]*(h_o/p["transport_h_scale"])**2
            v_pi = row["matrix_Pi"]/p["matrix_volume"]/p["phosphate_scale"]*(h_m/p["transport_h_scale"])**2
            require(close(row["PiC_rate"], p["pic_max"]*(u_pi-v_pi)/(1+u_pi+v_pi)), "reversible electroneutral PiC kinetics")
            sat = lambda amount, k: amount/(amount+k*p["matrix_volume"])
            affinity = p["h_per_atp"]*F*pmf-p["atp_load"]
            drive = -math.expm1(-affinity/(R*p["temperature_k"])) if affinity > 0 else 0.0
            synth = p["synthase_max"]*sat(row["matrix_ADP"], .1)*sat(row["matrix_Pi"], .1)*h_o/(h_o+1e-6)*h_m/(h_m+1e-6)*drive
            require(close(row["synth_rate"], synth), "synthase must consume matrix ADP/Pi")
            kc,kh=p["redox_scale"],p["shuttle_h_scale"]
            vc,vm=p["inside_volume_m3"],p["matrix_volume"]
            hc=row["protons"]/vc
            uf=(row["NADH_c"]/vc/kc)*(row["NAD_m"]/vm/kc)*(hc/kh)*(h_o/kh)
            ur=(row["NAD_c"]/vc/kc)*(row["NADH_m"]/vm/kc)*(h_m/kh)**2
            mas_rate=p["mas_max"]*(bias*uf-(1-bias)*ur)/(1+uf+ur)
            require(close(row["MAS_rate"],mas_rate),"MAS redox/proton/electrical affinity")
            satc=lambda amount,vol,half:amount/(amount+vol*half)
            gps_rate=p["gps_max"]*satc(row["NADH_c"],vc,kc)*satc(row["Q"],vm,kc)*hc/(hc+1e-6)
            q_affinity=p["fad_energy"]-6*F*pmf
            qdrive=-math.expm1(-q_affinity/(R*p["temperature_k"])) if q_affinity>0 else 0.0
            q_rate=p["qox_max"]*satc(row["QH2"],vm,kc)*satc(row["O2"],vm,p["q_oxygen_half"])*qdrive
            require(close(row["GPS_rate"],gps_rate) and close(row["Qox_rate"],q_rate),"glycerol/Q respiratory coupling")
            inner = p["mito_capacitance"]*(row["psi"]-first["psi"])-F*z_q
            max_inner = max(max_inner, abs(inner))
            current_q = current[5]+row["Na_i"]+row["K_i"]-row["Cl_i"]
            plasma = p["capacitance_f_m2"]*p["area_m2"]*(row["voltage_v"]-first["voltage_v"])-row["injected_charge_c"]-F*(current_q-original_q)
            max_charge = max(max_charge, abs(plasma))
        require(max_charge < 1e-21 and max_inner < 1e-23, "compartmental capacitor imbalance")
        print(f"{name}: atoms, three proton pools, ATP/ADP/Pi and carrier kinetics passed; charge plasma={max_charge:.3e}, inner={max_inner:.3e} C")
    end = {k:v[-1] for k,v in traces.items()}
    require(end["mas"]["MAS"]>0 and end["mas"]["NR"]>0 and end["mas"]["synth_ATP"]>0,"MAS did not feed respiration")
    require(end["mas"]["cycles"]>end["blocked"]["cycles"],"MAS did not sustain pump")
    require(max(abs(a["voltage_v"]-b["voltage_v"]) for a,b in zip(traces["mas"],traces["blocked"]))>1e-4,"membrane lacks shuttle feedback")
    require(end["blocked"]["NR"]==end["blocked"]["Qox"]==end["blocked"]["synth_ATP"]==0,"respiration accessed cytosolic NADH directly")
    require(end["glycerol"]["GPS"]>0 and end["glycerol"]["Qox"]>0 and end["glycerol"]["synth_ATP"]>0,"glycerol route inactive")
    require(end["glycerol"]["NR"]==end["glycerol"]["NADH_m"]==0,"glycerol created matrix NADH")
    require(end["fuel_mas"]["G"]>0 and end["fuel_mas"]["T"]>0 and end["fuel_mas"]["MAS"]>0,"fuel shuttle chain inactive")
    require(end["no_oxygen"]["NR"]==end["no_oxygen"]["Qox"]==end["no_oxygen"]["synth_ATP"]==0,"oxidative ATP without O2")
    require(end["ant_blocked"]["ANT"]==0 and end["ant_blocked"]["matrix_ATP"]>0 and end["ant_blocked"]["ATP"]<end["mas"]["ATP"],"ANT failed to isolate ATP")
    require(end["q_oxidation_blocked"]["Qox"]==end["q_oxidation_blocked"]["synth_ATP"]==0,"Q oxidation block failed")
    require(end["q_oxidation_blocked"]["GPS"]<=traces["q_oxidation_blocked"][0]["Q"]+1e-28,"infinite Q acceptor")
    require(end["reverse_mas"]["MAS"]<0 and end["reverse_mas"]["NADH_c"]>0,"MAS reversal failed")
    print("Eight redox shuttle interventions passed.")


if __name__ == "__main__":
    validate(Path(sys.argv[1] if len(sys.argv) > 1 else "output/redox_shuttles"))
