"""Verify a published reverse GOT2 Km constraint and separate MAS startup from flux.

No absolute experimental velocities or reverse Vmax are invented. Generated assay
curves test the parameter constraint; conditional capacities remain hypotheses.
"""
import csv
import json
import math
from pathlib import Path
import sys
from validate_got import turnover, equilibrium, profile_from_evidence, KEYS

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/"data"/"got2_reverse_calibration.json"
NAMES={"legacy_reverse","reverse_reference","low_oaa_hypothesis","high_oaa_hypothesis","got1_x10","got2_x10","long_reference","long_legacy","long_no_oxygen","long_mdh2_blocked","no_leak","all_mas_x10","mdh2_blocked","no_oxygen","ant_blocked","precharged","precharged_no_oxygen"}


def require(condition,message):
    if not condition:raise ValueError(message)


def profile(kp):
    evidence=json.loads((ROOT/"data"/"got_calibration.json").read_text())
    source=json.loads(DATA.read_text());g=profile_from_evidence(evidence,"GOT2")
    eq=equilibrium(g);kq=source["apparent_glutamate_km_mm"]*(source["oaa_mm"]+kp)/source["oaa_mm"]
    return dict(g,kp=kp,kq=kq,reverse=g["forward"]*kp*kq/(eq*g["ka"]*g["kb"]))


def assays(root):
    source=json.loads(DATA.read_text());p=source["oaa_mm"];km=source["apparent_glutamate_km_mm"]
    with (root/"assays.csv").open(newline="") as f:rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
    require(len(rows)==24,"missing reverse GOT2 constraint predictions")
    report={}
    for row in rows:
        kp=row["oaa_km_hypothesis"];g=profile(kp)
        for k in KEYS:require(math.isclose(g[k],row[k],rel_tol=1e-12),"GOT2 reverse profile provenance mismatch")
        expected=-turnover([0,0,p,row["glutamate"]],g)
        require(math.isclose(expected,row["reverse_turnover"],rel_tol=1e-11,abs_tol=1e-10),"reverse dimensional rate mismatch")
        capacity=g["reverse"]*p/(kp+p)
        require(math.isclose(row["reverse_capacity_conditional"],capacity,rel_tol=1e-12),"conditional capacity mismatch")
        require(math.isclose(expected/capacity,row["glutamate"]/(km+row["glutamate"]),rel_tol=1e-11),"published reverse apparent Km not recovered")
        require(math.isclose(row["forward_turnover"],23.23,rel_tol=1e-11),"forward assay constraint changed")
        require(math.isclose(equilibrium(g),.147,rel_tol=1e-12),"borrowed common equilibrium changed")
        report[str(kp)]={"intrinsic_glutamate_km_conditional_mm":g["kq"],"reverse_capacity_conditional_per_s":g["reverse"],"reverse_apparent_capacity_conditional_per_s":capacity,"reverse_apparent_km_mm":g["kq"]*p/(kp+p)}
    capacities=[r["reverse_apparent_capacity_conditional_per_s"] for r in report.values()]
    result={"kind":"24 generated predictions verify published reverse Km; no raw-data fit or measured Vmax", "profiles":report,"unidentified_apparent_capacity_fold_range":max(capacities)/min(capacities),"source":source["source_doi"]}
    (root/"reverse_constraint_report.json").write_text(json.dumps(result,indent=2)+"\n")
    print("24 assay predictions preserve forward kinetics and reverse Km 8.91 mM; conditional capacity spans",result["unidentified_apparent_capacity_fold_range"],"fold")


def diagnosis(root):
    from validate_shuttle_enzymes import validate,F
    metadata,traces=validate(root,calibration=True,diagnosis="got2_reverse")
    require(set(traces)==NAMES,"missing time-matched reverse GOT2 controls")
    previous=json.loads((ROOT/"data"/"got_calibration.json").read_text())
    end={n:rows[-1] for n,rows in traces.items()};reports={}
    for entry in metadata:
        name=entry["scenario"];p={k:float(v) for k,v in entry.items() if k!="scenario"}
        kp=.001 if name=="low_oaa_hypothesis" else .1 if name=="high_oaa_hypothesis" else .01
        g=profile_from_evidence(previous,"GOT2") if name in {"legacy_reverse","long_legacy"} else profile(kp)
        for k in KEYS:require(math.isclose(g[k],p["GOT2_"+k],rel_tol=1e-12),"coupled reverse GOT2 profile mismatch")
        rows=traces[name];e=rows[-1];first=rows[0]
        reports[name]={"duration_s":e["time_s"],"sample_interval_s":p["sample_every"]*p["dt_s"],"initial_psi_v":first["psi"],"max_pmf_v":max(r["pmf"] for r in rows),"threshold_v":p["atp_load"]/(p["h_per_atp"]*F),"first_positive_atp_sample_s":next((r["time_s"] for r in rows if r["synth_ATP"]>0),None),"nadh_oxidized_mol":e["NR"],"got1_extent_mol":e["GOT1_e"],"got2_extent_mol":e["GOT2_e"],"atp_synthesized_mol":e["synth_ATP"],"cytosolic_atp_mol":e["ATP"],"matrix_atp_mol":e["matrix_ATP"],"pump_cycles_mol":e["cycles"],"pump_current_a_m2":e["Ipump"],"voltage_v":e["voltage_v"]}
    for name in ("legacy_reverse","reverse_reference","low_oaa_hypothesis","high_oaa_hypothesis","got1_x10","got2_x10","no_leak"):
        require(end[name]["synth_ATP"]==0 and reports[name]["max_pmf_v"]<reports[name]["threshold_v"],"200ms uncharged startup classification changed")
    for name in ("long_reference","long_legacy"):
        require(end[name]["synth_ATP"]>0 and end[name]["ANT"]>0 and end[name]["NR"]>0,"long-horizon MAS failed to produce/export respiratory ATP")
        onset=reports[name]["first_positive_atp_sample_s"]
        require(.2<onset<1.0,"long MAS onset no longer resolves short-window interpretation")
    # Compare the common first 200ms at identical times despite 100us/500us sampling.
    short=traces["reverse_reference"];long=traces["long_reference"]
    for i,r in enumerate(long[:401]):
        s=short[i*5]
        for k in ("NR","GOT1_e","GOT2_e","synth_ATP","cycles"):
            require(math.isclose(r[k],s[k],rel_tol=1e-10,abs_tol=1e-28),"long trajectory altered its shared startup")
        require(abs(r["voltage_v"]-s["voltage_v"])<1e-10,"long membrane trajectory changed before 200ms")
    for name in ("long_no_oxygen","long_mdh2_blocked","no_oxygen","mdh2_blocked"):
        require(end[name]["NR"]==end[name]["synth_ATP"]==0,"time-matched respiratory block bypassed")
    require(end["all_mas_x10"]["synth_ATP"]>0 and end["all_mas_x10"]["ANT"]>0,"capacity sensitivity failed ATP/pump chain")
    require(end["all_mas_x10"]["cycles"]>end["reverse_reference"]["cycles"] and abs(end["all_mas_x10"]["voltage_v"]-end["reverse_reference"]["voltage_v"])>1e-4,"missing pump/membrane response")
    require(end["ant_blocked"]["ANT"]==0 and end["ant_blocked"]["matrix_ATP"]>0,"ATP bypassed ANT")
    require(end["precharged_no_oxygen"]["NR"]==0 and end["precharged_no_oxygen"]["synth_ATP"]>0,"initial stored gradient ATP control changed")
    require(end["precharged_no_oxygen"]["ATP"]<1e-25,"stored energy alone unexpectedly sustained cytosolic ATP")
    for name,r in reports.items():print(f"{name}: PMF {r['max_pmf_v']:.6f} V; ATP {r['atp_synthesized_mol']:.6e}; first positive sample {r['first_positive_atp_sample_s']}")
    result={"kind":"Partial reverse constraint and startup diagnosis; finite-horizon synthetic controls, not neuronal validation","scenarios":reports,"got1_x10_respiration_fold":end["got1_x10"]["NR"]/end["reverse_reference"]["NR"],"got2_x10_respiration_fold":end["got2_x10"]["NR"]/end["reverse_reference"]["NR"]}
    (root/"startup_diagnosis.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    assays(Path(sys.argv[1] if len(sys.argv)>1 else "output/got2_reverse_assays"))
    diagnosis(Path(sys.argv[2] if len(sys.argv)>2 else "output/got2_reverse"))
