"""Independent checks of finite intermediates, enzymes and neuronal coupling."""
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


INTERMEDIATES={"OAA":(4,2,0,5,0,-2),"Mal":(4,4,0,5,0,-2),"Asp":(4,6,1,4,0,-1),
    "Glu":(5,8,1,4,0,-1),"AKG":(5,4,0,5,0,-2)}
for compartment in ("c","m"):
    SPECIES.update({f"{k}_{compartment}":v for k,v in INTERMEDIATES.items()})
SPECIES.update({"DHAP":(3,5,0,6,1,-2),"G3P":(3,7,0,6,1,-2)})
PROTEINS=("MDH1","OGC","MDH2","GOT2","AGC","GOT1","GPD1","GPD2")


def totals(row):
    return [math.fsum(row[k] * formula[i] for k, formula in SPECIES.items()) for i in range(6)]


def gate(a, temperature_k):
    return -math.expm1(-a/(R*temperature_k)) if a is not None and a > 0 else 0.0


def o2_activity(row, p):
    """Dissolved O2 (cytosolic volume) -> equivalent partial pressure / p0 (Henry)."""
    henry = p['resp_henry']*math.exp(p['resp_henry_t']*(1/p['temperature_k']-1/298.15))
    return (row['O2']/p['inside_volume_m3'])/(henry*p['resp_p0'])


def real_nadh_affinity(row, p, pmf):
    """Independent A = -dG - 10 F pmf of NADH + H+ + 1/2 O2 -> NAD+ + H2O (J/mol)."""
    vm = p['matrix_volume']
    nad, nadh, h, w = (row[k]/vm for k in ('NAD_m', 'NADH_m', 'matrix_H', 'matrix_water'))
    a_o2 = o2_activity(row, p)
    if min(nadh, a_o2, h) <= 0:
        return None
    if nad <= 0:
        return float('inf')
    dg0 = -2*F*(p['resp_o2_e0']-p['resp_nad_e0'])
    dg = dg0 + R*p['temperature_k']*math.log((nad/nadh)*(w/55000)/((h/p['resp_href'])*math.sqrt(a_o2)))
    return -dg - 10*F*pmf


def real_quinol_affinity(row, p, pmf):
    """Independent A = -dG - 6 F pmf of QH2 + 1/2 O2 -> Q + H2O (J/mol)."""
    vm = p['matrix_volume']
    q, qh2, w = row['Q']/vm, row['QH2']/vm, row['matrix_water']/vm
    a_o2 = o2_activity(row, p)
    if min(qh2, a_o2) <= 0:
        return None
    if q <= 0:
        return float('inf')
    dg0 = -2*F*(p['resp_o2_e0']-p['resp_q_e0'])
    dg = dg0 + R*p['temperature_k']*math.log((q/qh2)*(w/55000)/math.sqrt(a_o2))
    return -dg - 6*F*pmf


def quinol_gate(row, p, pmf):
    if p.get('respiration_quinol_real', 0):
        return gate(real_quinol_affinity(row, p, pmf), p['temperature_k'])
    return gate(p['fad_energy']-6*F*pmf, p['temperature_k'])


def check_respiratory_gates(row,p,pmf):
    tk = p['temperature_k']
    nad = (gate(real_nadh_affinity(row, p, pmf), tk) if p.get('respiration_real', 0)
           else gate(p['nad_energy']-10*F*pmf, tk))
    fad = gate(p['fad_energy']-6*F*pmf, tk)   # FADH2 keeps the fixed gate in every mode
    for key, expected in (('nad_drive', nad), ('fad_drive', fad)):
        require(math.isclose(row[key],expected,rel_tol=1e-10,abs_tol=1e-12),'respiratory gate '+key)
    if p.get('respiration_real', 0):
        a = real_nadh_affinity(row, p, pmf)
        require(row['nad_drive'] == 0 or (a is not None and a > 0), 'respiration against its real affinity')


def synthase_affinity(row, p, h_o, h_m, pmf):
    """Independent free energy of synthesis, J/mol: dG_hydrolysis + n F pmf (matrix)."""
    vm = p["matrix_volume"]
    atp, adp, pi, w = (row[k] / vm for k in ("matrix_ATP", "matrix_ADP", "matrix_Pi", "matrix_water"))
    if min(atp, adp, pi, w, h_m, h_o) <= 0:
        return None
    rt = R * p["temperature_k"]
    q = (adp / 1000) * (pi / 1000) * (h_m / p["synthase_href"]) / ((atp / 1000) * (w / 55000))
    return p["synthase_g0"] + rt * math.log(q) + p["h_per_atp"] * F * pmf


def reversible_synthase_rate(row, p, h_o, h_m, psi):
    """Algebraic J+/J- of V (sigma(L) s - sigma(-L) p)/(1+s+p), not log-domain.

    s and p are the directional mass actions; L is derived here from the
    standard state and scales, independently of the Rust log_balance.
    """
    vm, n, kh = p["matrix_volume"], p["h_per_atp"], p["synthase_kh"]
    rt = R * p["temperature_k"]
    atp, adp, pi, w = (row[k] / vm for k in ("matrix_ATP", "matrix_ADP", "matrix_Pi", "matrix_water"))
    s = 0.0 if min(adp, pi, h_o) == 0 else (adp / p["synthase_kd"]) * (pi / p["synthase_kp"]) * (h_m / kh) * (h_o / h_m) ** n
    q = (atp / p["synthase_kt"]) * (w / 55000)
    big_l = (p["synthase_g0"] / rt - math.log(1000) + math.log(p["synthase_kd"]) + math.log(p["synthase_kp"])
             - math.log(p["synthase_kt"]) + math.log(kh / p["synthase_href"]) + n * F * psi / rt)
    fwd = 1 / (1 + math.exp(-big_l)) if big_l > -700 else 0.0
    rev = 1 / (1 + math.exp(big_l)) if big_l < 700 else 0.0
    return p["synthase_max"] * fwd * s / (1 + s + q), p["synthase_max"] * rev * q / (1 + s + q)


# Rows where local detailed balance was checked vs. skipped (a direction is zero),
# so a validation never passes vacuously; reported by validate_synthase.
DETAILED_BALANCE = {"checked": 0, "skipped": 0}


def check_reversible_synthase(row, p, h_o, h_m, pmf):
    kind=p.get('synthase_kinetics',0)
    require(kind in (0,1,2,3),'unknown synthase kinetic selector')
    if kind==0:
        forward, reverse = reversible_synthase_rate(row, p, h_o, h_m, row["psi"])
    else:
        from synthase_controls import control_rates
        forward,reverse=control_rates(row,p,h_o,h_m,pmf)
    net = forward - reverse
    scale = max(forward, reverse, 1e-300)
    require(abs(row["synth_rate"] - net) <= 1e-9 * scale + 1e-30, "reversible synthase kinetics")
    require(abs(row["synth_rate"]) <= p["synthase_max"] * (1 + 1e-12), "synthase capacity exceeded")
    a = synthase_affinity(row, p, h_o, h_m, pmf)
    if kind==3:
        DETAILED_BALANCE['skipped']+=1
        return
    if a is not None:
        require(row["synth_rate"] * a >= -1e-30, "synthase dissipation must be non-negative")
        if kind in (0,1) and forward > 0 and reverse > 0:
            require(abs(math.log(forward / reverse) - a / (R * p["temperature_k"])) < 1e-8,
                    "synthase local detailed balance")
            DETAILED_BALANCE["checked"] += 1
            return
    DETAILED_BALANCE["skipped"] += 1


def check_outer_ledgers(first, row, h_per_atp):
    """Independent three-H and K ledgers, including an optional finite IMS K."""
    g,t,n,f,s,a,pic=(row[k] for k in ('G','T','NR','FR','synth_ATP','ANT','PiC'))
    e=row.get('outer_H',0.0)
    raw=10*n+6*f+6*row['Qox']-h_per_atp*s-row['leak_extent']-row['AGC_e']
    internal_h,charge=raw-2*pic,raw-a
    require(close(row['transferred_H'],internal_h+e),'inner/outer H conflated')
    require(close(row['transfer_charge'],charge),'outer exchange charged inner capacitor')
    dh=lambda free,bound:row[free]+row[bound]-first[free]-first[bound]
    require(close(dh('ims_H','ims_bound'),internal_h+e),'finite IMS proton reserve')
    require(close(dh('matrix_H','matrix_bound'),2*t-n-s+row['MDH2_e']-internal_h),'matrix proton ledger')
    require(close(dh('protons','buffer_H'),row['cycles']+2*g-row['L']-row['MDH1_e']-row['GPD1_e']-e),'cytosolic proton ledger')
    require(close(row.get('ims_K',0.0)-first.get('ims_K',0.0),-e),'IMS counterion ledger')
    require(close(row['K_i']+row['K_o']+row.get('ims_K',0.0),first['K_i']+first['K_o']+first.get('ims_K',0.0)),'total K including IMS')


def validate(root, calibration=False, diagnosis=False):
    with (root / "experiments.csv").open(encoding="utf-8", newline="") as stream:
        metadata = list(csv.DictReader(stream))
    names = {"mas","mdh2_blocked","ogc_blocked","got2_blocked","glycerol","gpd2_blocked","no_intermediates","fuel_mas","ant_blocked"}
    if calibration:
        names={"synthetic_mas","reference_mas","low_mdh_capacity","blocked_mdh2","synthetic_glycerol","reference_glycerol","gpd1_low","gpd1_high","blocked_ant"}

    if diagnosis=="respiration":
        names={f"{c}_{mode}" for c in ("gate220","real_nadh","real_nadh_q","real_nadh_no_o2") for mode in ("rest","train")}
        names.update({"real_nadh_rest_half","real_nadh_train_half"})
    elif diagnosis=="redox":
        names={f"redox_{e}_{mode}" for e in (210,220,230) for mode in ("rest","train")}
        names.update({"redox_220_rest_half","redox_220_train_half"})
    elif diagnosis=="factorization":
        names={f'{c}_{m}{suffix}' for c in ('fixed_after_warmup','mass_action','proton_saturated','real_gate') for m in ('rest','train') for suffix in ('','_half')}
    elif diagnosis=="synthase":
        names={f"{condition}_{mode}" for condition in ("fixed","reversible","rev_g0_weak","rev_g0_strong","rev_no_o2") for mode in ("rest","train")}
        names.update({"reversible_rest_half","reversible_train_half"})
    elif diagnosis=="outer_membrane":
        names={f"{condition}_{mode}" for condition in ("blocked","open","low","high","no_o2") for mode in ("rest","train")}
        names.update({"open_rest_half","open_train_half"})
    elif diagnosis=="basal_pump":
        names={f"{condition}_{mode}" for condition in
               ("legacy","thermo_low","healthy_unbalanced","basal_healthy","basal_no_oxygen")
               for mode in ("rest","train")}
        names.update({"basal_healthy_rest_half","basal_healthy_train_half"})
    elif diagnosis=="substrate_supply":
        names={f"{condition}_{mode}" for condition in
               ("closed","supplied","supplied_icl","supplied_no_o2","supplied_low_o2")
               for mode in ("rest","train")}
        names.update({"supplied_rest_half","supplied_train_half"})
    elif diagnosis=="repeated_activity":
        names={f"{condition}_{mode}" for condition in
               ("reference","no_oxygen","no_glucose","no_pump","no_atp")
               for mode in ("rest","train")}
        names.update({"reference_rest_half", "reference_train_half"})
    elif diagnosis=="got2_reverse":
        names={"legacy_reverse","reverse_reference","low_oaa_hypothesis","high_oaa_hypothesis","got1_x10","got2_x10","long_reference","long_legacy","long_no_oxygen","long_mdh2_blocked","no_leak","all_mas_x10","mdh2_blocked","no_oxygen","ant_blocked","precharged","precharged_no_oxygen"}
    elif diagnosis=="got":
        names={"legacy_got","got1_only","got2_only","human_got","got2_oaa_low","got2_oaa_high","all_mas_x10","got1_blocked","got2_blocked","no_oxygen","ant_blocked","small_capacitance"}
    elif diagnosis:
        names={"legacy_proxy","mdh2_reference","mdh2_x10","got2_x10","ogc_x10","all_mas_x10","no_leak","small_capacitance","mdh2_blocked","no_oxygen","ant_blocked"}

    require(len(metadata) == len(names) and {e["scenario"] for e in metadata} == names, "missing transport controls")
    traces = {}
    # A registered run may stop at a rejected step; its trace ends at the last
    # sampled committed step reported in activity.csv (v0.18 supply study only).
    completed = {}
    if diagnosis in ("substrate_supply","outer_membrane","synthase","factorization","redox","respiration"):
        with (root / "activity.csv").open(encoding="utf-8", newline="") as stream:
            completed = {r["scenario"]: int(r["completed_steps"]) for r in csv.DictReader(stream)}
    switches={}
    if diagnosis=='factorization':
        with (root/'factorization.csv').open(encoding='utf-8',newline='') as stream:
            switches={r['scenario']:float(r['switch_s']) for r in csv.DictReader(stream)}
    for entry in metadata:
        name = entry["scenario"]
        p = {k: float(v) for k, v in entry.items() if k != "scenario"}
        rows = read_rows(root / f"{name}.csv")
        traces[name] = rows
        last = completed.get(name, int(p["steps"]))
        require(0 <= last <= p["steps"], "invalid completed step count")
        require(len(rows) == last // int(p["sample_every"]) + 1, "incomplete trace")
        first = rows[0]; original = totals(first)
        original_q = original[5] + first["Na_i"] + first["K_i"] + first.get('ims_K',0.0) - first["Cl_i"]
        max_charge = max_inner = 0.0
        for row in rows:
            require(all(math.isfinite(v) for v in row.values()), "nonfinite output")
            if diagnosis not in ('outer_membrane','synthase','factorization','redox','respiration'):
                require(all(row.get(k,0.0)==0.0 for k in ('ims_K','outer_H','outer_H_rate','outer_phi')),'outer transport enabled in a legacy study')
            require(all(row[k] >= 0 for k in SPECIES), "negative compartment inventory")
            current = totals(row)
            # Open boundary (v0.18): only glucose and O2 may enter or leave.
            imp_g, imp_o = row.get("glc_import", 0.0), row.get("O2_import", 0.0)
            imported = [imp_g*SPECIES["glucose"][i] + imp_o*SPECIES["O2"][i] for i in range(6)]
            for element, amount, initial, extra in zip("CHNOP", current, original, imported):
                require(close(amount, initial + extra), f"{name}: {element} conservation")
            for ion, valence in (("Na", 1), ("K", 1), ("Cl", -1)):
                require(row[f"{ion}_i"] > 0 and row[f"{ion}_o"] > 0, "ionic positivity")
                extra = row.get('ims_K',0.0) if ion=='K' else 0.0
                extra0 = first.get('ims_K',0.0) if ion=='K' else 0.0
                require(close(row[f"{ion}_i"] + row[f"{ion}_o"] + extra, first[f"{ion}_i"] + first[f"{ion}_o"] + extra0), "ion conservation")
                ratio = (row[f"{ion}_o"] / p["outside_volume_m3"]) / (row[f"{ion}_i"] / p["inside_volume_m3"])
                require(abs(row[f"E{ion}"] - 1.380649e-23 * p["temperature_k"] / (valence * 1.602176634e-19) * math.log(ratio)) < 1e-12, "Nernst feedback")
            for pair in (("NAD_c", "NADH_c"), ("NAD_m", "NADH_m"), ("Q","QH2"), ("FAD", "FADH2"), ("ATP", "ADP", "AMP"), ("matrix_ATP", "matrix_ADP")):
                require(close(sum(row[k] for k in pair), sum(first[k] for k in pair)), "adenylate/redox conservation")
            g, t, n, f, s, a, pic = (row[k] for k in ("G", "T", "NR", "FR", "synth_ATP", "ANT", "PiC"))
            mdh1,ogc,mdh2,got2,agc,got1,gpd1,gpd2=(row[f"{key}_e"] for key in PROTEINS)
            qox=row["Qox"]
            require(row["MAS"]==row["GPS"]==row["MAS_rate"]==row["GPS_rate"]==0,"aggregate cycle counted with enzymes")
            changes={"OAA_c":-mdh1+got1,"Mal_c":mdh1-ogc,"Asp_c":agc-got1,"Glu_c":-agc+got1,"AKG_c":ogc-got1,
                "OAA_m":mdh2-got2,"Mal_m":ogc-mdh2,"Asp_m":got2-agc,"Glu_m":-got2+agc,"AKG_m":-ogc+got2,"DHAP":-gpd1+gpd2,"G3P":gpd1-gpd2}
            for key,delta in changes.items():
                require(close(row[key]-first[key],delta),f"{name}: finite {key} ledger")
            require(close(row["NAD_c"]-first["NAD_c"],-2*g+row["L"]+mdh1+gpd1),"cytosolic NAD ledger")
            require(close(row["NAD_m"]-first["NAD_m"],-4*t+n-mdh2),"matrix NAD ledger")
            require(close(row["QH2"]-first["QH2"],gpd2-qox),"finite Q reducing equivalents")
            require(close(row["NAD"],row["NAD_c"]+row["NAD_m"]) and close(row["NADH"],row["NADH_c"]+row["NADH_m"]),"NAD summary double counted")
            reduced=sum(row[k]-first[k] for k in ("NADH_c","NADH_m","FADH2","QH2","Mal_c","Mal_m","G3P"))
            require(close(reduced,2*g+5*t-n-f-row["L"]-qox),"two-electron pair conservation")
            require(close(row["ATP"] - first["ATP"], 2*g + a + row["ak_extent"] - row["cycles"]), "ATP delivered to cytosol without ANT")
            require(close(row["ADP"] - first["ADP"], row["cycles"] - 2*row["ak_extent"] - 2*g - a), "cytosolic ADP ledger")
            require(close(row["Pi"] - first["Pi"], row["cycles"] - 2*g - pic), "cytosolic Pi ledger")
            require(close(row["matrix_ATP"] - first["matrix_ATP"], t + s - a), "matrix ATP ledger")
            require(close(row["matrix_ADP"] - first["matrix_ADP"], a - t - s), "matrix ADP ledger")
            require(close(row["matrix_Pi"] - first["matrix_Pi"], pic - t - s), "matrix phosphate ledger")
            require(close(row["food_ATP"], 2*g + t + s), "ATP counted twice")
            require(close(first["O2"] + imp_o - row["O2"], .5*(n+f+qox)), "respiratory O2")
            require(close(first["glucose"] + imp_g - row["glucose"], g), "glycolytic glucose")
            require(close(row["CO2"] - first["CO2"], 3*t), "TCA carbon")
            raw = 10*n + 6*f + 6*qox - p["h_per_atp"]*s - row["leak_extent"] - agc
            z_h, z_q = raw - 2*pic, raw - a
            check_outer_ledgers(first,row,p['h_per_atp'])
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
            check_respiratory_gates(row,p,pmf)
            u = (row["matrix_ATP"]/p["matrix_volume"])*(row["ADP"]/p["inside_volume_m3"])/p["nucleotide_scale"]**2
            v = (row["ATP"]/p["inside_volume_m3"])*(row["matrix_ADP"]/p["matrix_volume"])/p["nucleotide_scale"]**2
            bias = 1/(1+math.exp(-F*row["psi"]/(R*p["temperature_k"])))
            ant_rate = p["ant_max"]*(bias*u-(1-bias)*v)/(1+u+v)
            require(close(row["ANT_rate"], ant_rate), "reversible ANT/voltage kinetics")
            u_pi = row["Pi"]/p["inside_volume_m3"]/p["phosphate_scale"]*(h_o/p["transport_h_scale"])**2
            v_pi = row["matrix_Pi"]/p["matrix_volume"]/p["phosphate_scale"]*(h_m/p["transport_h_scale"])**2
            require(close(row["PiC_rate"], p["pic_max"]*(u_pi-v_pi)/(1+u_pi+v_pi)), "reversible electroneutral PiC kinetics")
            if p.get("synthase_reversible", 0.0):
                kinetic=p.get('synthase_kinetics',0)
                if diagnosis=='factorization' and row['time_s']<switches[name]-1e-9:
                    kinetic=0
                check_reversible_synthase(row,dict(p,synthase_kinetics=kinetic),h_o,h_m,pmf)
            else:
                require(p.get('synthase_kinetics',0)==0,'kinetic control without matrix thermodynamics')
                sat = lambda amount, k: amount/(amount+k*p["matrix_volume"])
                affinity = p["h_per_atp"]*F*pmf-p["atp_load"]
                drive = -math.expm1(-affinity/(R*p["temperature_k"])) if affinity > 0 else 0.0
                synth = p["synthase_max"]*sat(row["matrix_ADP"], .1)*sat(row["matrix_Pi"], .1)*h_o/(h_o+1e-6)*h_m/(h_m+1e-6)*drive
                require(close(row["synth_rate"], synth), "synthase must consume matrix ADP/Pi")
                require(row["synth_rate"] >= 0, "fixed-load synthase must not hydrolyse")
            kc,kh=p["enzyme_scale"],p["enzyme_h_scale"]
            vc,vm=p["inside_volume_m3"],p["matrix_volume"]
            cc=lambda key:row[key]/vc/kc
            cm=lambda key:row[key]/vm/kc
            hc=row["protons"]/vc/kh; hm=h_m/kh; hi=h_o/kh
            uf=[cc("OAA_c")*cc("NADH_c")*hc,cc("Mal_c")*cm("AKG_m"),cm("Mal_m")*cm("NAD_m"),
                cm("OAA_m")*cm("Glu_m"),cm("Asp_m")*cc("Glu_c")*hi,cc("Asp_c")*cc("AKG_c"),
                cc("DHAP")*cc("NADH_c")*hc,cc("G3P")*cm("Q")]
            ur=[cc("Mal_c")*cc("NAD_c"),cm("Mal_m")*cc("AKG_c"),cm("OAA_m")*cm("NADH_m")*hm,
                cm("Asp_m")*cm("AKG_m"),cc("Asp_c")*cm("Glu_m")*hm,cc("OAA_c")*cc("Glu_c"),
                cc("G3P")*cc("NAD_c"),cc("DHAP")*cm("QH2")]
            for i,protein in enumerate(PROTEINS):
                bias=math.log(p[f"{protein}_keq"])+(F*row["psi"]/(R*p["temperature_k"]) if protein=="AGC" else 0)
                weight=1/(1+math.exp(-bias))
                expected=p[f"{protein}_amount"]*p[f"{protein}_kcat"]*(weight*uf[i]-(1-weight)*ur[i])/(1+uf[i]+ur[i])
                if p.get("calibration",0)==1 and protein in {"MDH1","MDH2","GPD1"}:
                    from calibrate_enzymes import calibrated_rate
                    expected=calibrated_rate(row,p,protein)
                if protein in {"GOT1","GOT2"} and p.get(f"{protein}_profile",0)==1:
                    from validate_got import calibrated_rate
                    expected=calibrated_rate(row,p,protein)
                require(close(row[f"{protein}_v"],expected),f"{protein}: amount/turnover/reversible kinetics")
            qdrive=quinol_gate(row,p,pmf)
            satc=lambda amount,vol,half:amount/(amount+vol*half)
            q_rate=p["qox_max"]*satc(row["QH2"],vm,p["redox_scale"])*satc(row["O2"],vm,p["q_oxygen_half"])*qdrive
            require(close(row["Qox_rate"],q_rate),"Q respiratory coupling")
            inner = p["mito_capacitance"]*(row["psi"]-first["psi"])-F*z_q
            max_inner = max(max_inner, abs(inner))
            current_q = current[5]+row["Na_i"]+row["K_i"]+row.get('ims_K',0.0)-row["Cl_i"]
            plasma = p["capacitance_f_m2"]*p["area_m2"]*(row["voltage_v"]-first["voltage_v"])-row["injected_charge_c"]-F*(current_q-original_q)
            max_charge = max(max_charge, abs(plasma))
        require(max_charge < 1e-21 and max_inner < 1e-23, "compartmental capacitor imbalance")
        print(f"{name}: atoms, three proton pools, ATP/ADP/Pi and carrier kinetics passed; charge plasma={max_charge:.3e}, inner={max_inner:.3e} C")
    if diagnosis:
        return metadata,traces
    end={k:v[-1] for k,v in traces.items()}
    if calibration:
        require(end["reference_mas"]["NR"]>0 and end["reference_mas"]["synth_ATP"]==0,"reference MAS extrapolation changed its documented energy limitation")
        require(end["reference_glycerol"]["synth_ATP"]>0 and end["reference_glycerol"]["ANT"]>0,"GPD1 reference profile failed to supply ATP")
        require(end["blocked_mdh2"]["NR"]==end["blocked_mdh2"]["synth_ATP"]==0,"MDH2 block bypassed")
        require(end["synthetic_mas"]["ATP"]>end["reference_mas"]["ATP"],"synthetic/reference profile supply difference absent")
        require(max(abs(a["voltage_v"]-b["voltage_v"]) for a,b in zip(traces["reference_mas"],traces["synthetic_mas"]))>1e-5,"calibration lacks membrane feedback")
        require(end["reference_glycerol"]["NR"]==0 and end["reference_glycerol"]["Qox"]>0,"GPD calibration bypassed Q")
        require(end["blocked_ant"]["ANT"]==0 and end["blocked_ant"]["matrix_ATP"]>0,"reference ATP bypassed ANT")
        require(max(abs(a["MDH1_v"]-b["MDH1_v"]) for a,b in zip(traces["synthetic_mas"],traces["reference_mas"]))>1e-20,"reference law not applied")
        require(end["gpd1_low"]["ATP"]<end["reference_glycerol"]["ATP"]<end["gpd1_high"]["ATP"],"reported GPD1 turnover variation not propagated")
        require(end["low_mdh_capacity"]["NR"]<end["reference_mas"]["NR"],"capacity hypothesis not propagated")
        print("Nine partial-calibration extrapolation/sensitivity controls passed; these are not neuronal measurements.")
    else:
        require(end["mas"]["MDH2_e"]>0 and end["mas"]["NR"]>0 and end["mas"]["synth_ATP"]>0,"MDH/GOT cascade inactive")
        for name in ("mdh2_blocked","ogc_blocked","no_intermediates"):
            require(end[name]["NR"]==end[name]["synth_ATP"]==0,f"{name}: hidden NADH supply")
        require(end["mdh2_blocked"]["Mal_m"]>0 and end["ogc_blocked"]["Mal_c"]>0,"missing upstream accumulation")
        require(end["mas"]["cycles"]>end["mdh2_blocked"]["cycles"],"cascade did not sustain pump")
        require(max(abs(a["voltage_v"]-b["voltage_v"]) for a,b in zip(traces["mas"],traces["mdh2_blocked"]))>1e-4,"membrane lacks enzyme feedback")
        require(end["got2_blocked"]["OGC_e"]<=traces["got2_blocked"][0]["AKG_m"]+1e-28,"hidden OGC counter-substrate")
        require(end["glycerol"]["GPD2_e"]>0 and end["glycerol"]["Qox"]>0 and end["glycerol"]["NR"]==0,"GPD1/GPD2 entry failed")
        require(end["gpd2_blocked"]["GPD2_e"]==end["gpd2_blocked"]["Qox"]==end["gpd2_blocked"]["synth_ATP"]==0 and end["gpd2_blocked"]["G3P"]>0,"GPD2 block failed")
        require(end["gpd2_blocked"]["GPD1_e"]<=traces["gpd2_blocked"][0]["DHAP"]+1e-28,"infinite DHAP")
        require(end["fuel_mas"]["G"]>0 and end["fuel_mas"]["T"]>0 and end["fuel_mas"]["MDH2_e"]>0,"fuel enzyme chain failed")
        require(end["ant_blocked"]["ANT"]==0 and end["ant_blocked"]["matrix_ATP"]>0,"ATP bypassed ANT")
        print("Nine finite-intermediate enzyme interventions passed.")


if __name__ == "__main__":
    validate(Path(sys.argv[1] if len(sys.argv) > 1 else "output/shuttle_enzymes"), "--calibration" in sys.argv[2:])
