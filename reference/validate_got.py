"""Independent dimensional GOT kinetics, assay constraints and MAS conservation.

Generated curves are model predictions. Recovery verifies published parameter
constraints; it is not a fit to raw observations or a neuronal validation.
"""
import csv
import json
import math
from decimal import Decimal, localcontext
from pathlib import Path
import sys

DATA=Path(__file__).resolve().parents[1]/"data"/"got_calibration.json"
KEYS=("ka","kb","kp","kq","forward","reverse")
SCENARIOS={"legacy_got","got1_only","got2_only","human_got","got2_oaa_low","got2_oaa_high","all_mas_x10","got1_blocked","got2_blocked","no_oxygen","ant_blocked","small_capacitance"}


def profile_from_evidence(evidence,protein):
    closure=evidence["closure"];eq=closure["shared_equilibrium"]
    if protein=="GOT1":
        f=evidence["sources"]["got1"]["aspartate"];r=evidence["sources"]["got1"]["glutamate"]
        kb=closure["got1_akg_km_mm"]
        ka=f["km_mm"]*(f["cosubstrate_akg_mm"]+kb)/f["cosubstrate_akg_mm"]
        forward=f["efficiency_molar_inv_s_inv"]*.001*ka
        kp=eq*kb*r["efficiency_molar_inv_s_inv"]/f["efficiency_molar_inv_s_inv"]
        kq=r["km_mm"]*(r["cosubstrate_oaa_mm"]+kp)/r["cosubstrate_oaa_mm"]
        reverse=r["efficiency_molar_inv_s_inv"]*.001*kq
    else:
        f=evidence["sources"]["got2"]
        kb=closure["got2_akg_km_mm"];kp=closure["got2_oaa_km_mm"];kq=closure["got2_glutamate_km_mm"]
        ka=f["km_aspartate_mm"]*(f["akg_mm"]+kb)/f["akg_mm"]
        forward=f["kcat_apparent_per_s"]*(f["akg_mm"]+kb)/f["akg_mm"]
        reverse=forward*kp*kq/(eq*ka*kb)
    return dict(zip(KEYS,(ka,kb,kp,kq,forward,reverse)))


def equilibrium(g):
    return g["forward"]*g["kp"]*g["kq"]/(g["reverse"]*g["ka"]*g["kb"])


def turnover(values,g):
    # Dimensional ping-pong equation; high precision avoids cancellation near equilibrium.
    with localcontext() as context:
        context.prec=40
        a,b,p,q=map(Decimal,values)
        ka,kb,kp,kq,kf,kr=(Decimal(g[k]) for k in KEYS)
        weight=ka*kb/(kp*kq)
        denominator=kb*a+ka*b+a*b+weight*(kq*p+kp*q+p*q)
        if denominator==0:return 0.0
        return float((kf*a*b-kr*weight*p*q)/denominator)


def calibrated_rate(row,metadata,protein):
    g={k:metadata[f"{protein}_{k}"] for k in KEYS}
    volume=metadata["inside_volume_m3" if protein=="GOT1" else "matrix_volume"]
    suffix="c" if protein=="GOT1" else "m"
    values=[row[f"{k}_{suffix}"]/volume for k in ("Asp","AKG","OAA","Glu")]
    reference=g["forward"] if protein=="GOT1" else g["reverse"]
    direction=1 if protein=="GOT1" else -1
    return direction*metadata[f"{protein}_amount"]*metadata[f"{protein}_kcat"]/reference*turnover(values,g)


def require(condition,message):
    if not condition:raise ValueError(message)


def assays(root):
    from calibrate_enzymes import fit_mm
    evidence=json.loads(DATA.read_text())
    with (root/"profile.csv").open(newline="") as f:
        profiles={r["enzyme"]:{k:float(v) for k,v in r.items() if k!="enzyme"} for r in csv.DictReader(f)}
    require(set(profiles)=={"GOT1","GOT2"},"missing GOT profile")
    for protein,g in profiles.items():
        expected=profile_from_evidence(evidence,protein)
        for k in KEYS:require(math.isclose(g[k],expected[k],rel_tol=1e-12),"GOT parameter provenance or unit mismatch")
        require(math.isclose(equilibrium(g),.147,rel_tol=1e-12),"GOT reciprocal equilibrium mismatch")
    with (root/"assays.csv").open(newline="") as f:
        rows=[{k:v if k in {"assay","enzyme"} else float(v) for k,v in r.items()} for r in csv.DictReader(f)]
    require(len(rows)==60,"missing GOT assay predictions")
    groups={}
    for r in rows:
        expected=turnover([r[k] for k in ("A","B","P","Q")],profiles[r["enzyme"]])
        require(math.isclose(expected,r["turnover"],rel_tol=1e-11,abs_tol=1e-10),"Rust/dimensional GOT equation disagree")
        if r["substrate"]>0:groups.setdefault(r["assay"],[]).append(dict(r,rate=r["turnover"]))
    fits={name:fit_mm(group,"glutamate" in name) for name,group in groups.items()}
    targets={"got1_aspartate":(132.3,2.1),"got1_glutamate":(229.5,8.5),"got2_aspartate":(46.46,.41)}
    for name,(capacity,km) in targets.items():
        require(math.isclose(fits[name]["capacity"],capacity,rel_tol=1e-9),"apparent GOT capacity not recovered")
        require(math.isclose(fits[name]["km_mol_m3"],km,rel_tol=1e-9),"apparent GOT Km not recovered")
    alternative=evidence["sources"]["alternative_got1"]
    prediction=fits["got1_alternative_assay_prediction"]
    discrepancy={"predicted_apparent_kcat":prediction["capacity"],"reported_other_assay_kcat":alternative["kcat_apparent_per_s"],"kcat_fold_difference":prediction["capacity"]/alternative["kcat_apparent_per_s"],"predicted_apparent_km_mm":prediction["km_mol_m3"],"reported_other_assay_km_mm":alternative["km_aspartate_mm"],"interpretation":"Different pH/preparation. No pH model; not jointly fitted or represented as agreement."}
    # Vary the unmeasured reverse shape without altering any forward assay prediction.
    g=profiles["GOT2"];conditional=[]
    for kp in evidence["closure"]["got2_oaa_sensitivity_mm"]:
        variant=dict(g,kp=kp,reverse=g["forward"]*kp*g["kq"]/(equilibrium(g)*g["ka"]*g["kb"]))
        for a in (.05,.41,1.0,3.0):
            require(math.isclose(turnover([a,20,0,0],g),turnover([a,20,0,0],variant),rel_tol=1e-12),"reverse sensitivity changed measured forward assay")
        conditional.append(dict(oaa_km_assumed_mm=kp,reverse_capacity_inferred_per_s=variant["reverse"],reverse_turnover_at_oaa_001_glu_2=turnover([0,0,.001,2.0],variant)))
    report={"kind":"Published apparent constraint recovery from predictions, not raw-data fitting","curves":fits,"cross_assay_got1_discrepancy":discrepancy,"got2_non_identifiability":conditional,"source_caveats":evidence["sources"]["got2"]["source_caveats"]}
    (root/"got_report.json").write_text(json.dumps(report,indent=2)+"\n")
    print("60 GOT assay predictions verified; three measured apparent constraints recovered; reverse GOT2 remains conditional")
    print("GOT1 alternative-assay kcat fold discrepancy:",discrepancy["kcat_fold_difference"])


def diagnosis(root):
    from validate_shuttle_enzymes import validate,F
    metadata,traces=validate(root,calibration=True,diagnosis="got")
    require(set(traces)==SCENARIOS,"missing GOT diagnosis controls")
    evidence=json.loads(DATA.read_text());reports={}
    end={name:rows[-1] for name,rows in traces.items()}
    for entry in metadata:
        name=entry["scenario"];p={k:float(v) for k,v in entry.items() if k!="scenario"}
        for protein in ("GOT1","GOT2"):
            g={k:p[f"{protein}_{k}"] for k in KEYS};expected=profile_from_evidence(evidence,protein)
            if protein=="GOT2" and name in {"got2_oaa_low","got2_oaa_high"}:
                kp=.001 if name.endswith("low") else .1
                expected.update(kp=kp,reverse=expected["forward"]*kp*expected["kq"]/(.147*expected["ka"]*expected["kb"]))
            for k in KEYS:require(math.isclose(g[k],expected[k],rel_tol=1e-12),"network GOT profile mismatch")
        rows=traces[name];e=rows[-1]
        reports[name]={"max_pmf_v":max(r["pmf"] for r in rows),"threshold_v":p["atp_load"]/(p["h_per_atp"]*F),"first_synthesis_sample_s":next((r["time_s"] for r in rows if r["synth_ATP"]>0),None),"got1_extent_mol":e["GOT1_e"],"got2_extent_mol":e["GOT2_e"],"mdh2_extent_mol":e["MDH2_e"],"matrix_oaa_mol":e["OAA_m"],"matrix_aspartate_mol":e["Asp_m"],"nadh_oxidized_mol":e["NR"],"synthesized_atp_mol":e["synth_ATP"],"cytosolic_atp_mol":e["ATP"],"pump_cycles_mol":e["cycles"],"pump_current_a_m2":e["Ipump"],"voltage_v":e["voltage_v"]}
    require(end["legacy_got"]["synth_ATP"]==0,"legacy limitation changed")
    require(end["human_got"]["NR"]>0 and end["human_got"]["synth_ATP"]==0,"joint GOT reference classification changed")
    require(end["got2_only"]["synth_ATP"]>0 and end["got1_only"]["synth_ATP"]==0,"isolated isoenzyme result changed")
    require(end["got1_blocked"]["GOT1_e"]==0 and end["got1_blocked"]["MDH1_e"]<=traces["got1_blocked"][0]["OAA_c"]+1e-28,"GOT1 inhibition bypassed finite initial OAA")
    require(end["got2_blocked"]["GOT2_e"]==0 and end["got2_blocked"]["OGC_e"]<=traces["got2_blocked"][0]["AKG_m"]+1e-28,"GOT2 inhibition bypassed finite counter-substrate")
    require(end["all_mas_x10"]["synth_ATP"]>0 and end["all_mas_x10"]["ANT"]>0,"joint sensitivity did not feed ATP export")
    for name in ("got1_blocked","got2_blocked","no_oxygen"):
        require(end[name]["synth_ATP"]==0 and end["all_mas_x10"]["cycles"]>end[name]["cycles"],"GOT/oxygen intervention did not affect ATP/pump")
        require(abs(end["all_mas_x10"]["voltage_v"]-end[name]["voltage_v"])>1e-4,"GOT intervention not connected to voltage")
    require(end["no_oxygen"]["NR"]==0,"respiration without oxygen")
    require(end["ant_blocked"]["ANT"]==0 and end["ant_blocked"]["matrix_ATP"]>0,"ATP bypassed ANT or no ATP accumulated")
    require(abs(end["got2_oaa_low"]["NR"]-end["got2_oaa_high"]["NR"])>1e-24,"unmeasured GOT2 reverse shape had no recorded effect")
    for name,r in reports.items():print(f"{name}: PMF {r['max_pmf_v']:.6f} V; ATP {r['synthesized_atp_mol']:.6e} mol; V {r['voltage_v']*1000:.3f} mV")
    (root/"got_diagnosis_report.json").write_text(json.dumps({"kind":"Partial assay extrapolation and synthetic sensitivity, not neuronal calibration","scenarios":reports},indent=2)+"\n")


if __name__=="__main__":
    assays(Path(sys.argv[1] if len(sys.argv)>1 else "output/got_assays"))
    diagnosis(Path(sys.argv[2] if len(sys.argv)>2 else "output/got_diagnosis"))
