"""Independent MDH2 steady-state linear solve and coupled energy diagnosis.

Published fitted parameters are imported, not refit to raw experiments. All
network capacity/capacitance interventions are synthetic sensitivity hypotheses.
"""
import csv
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path
import sys

DATA=Path(__file__).resolve().parents[1]/"data"/"mdh2_calibration.json"
KEYS=("k1","km1","k2","km2","k3","k4","km4a","km4b","km4c","pk01","pk02","pkq1","pkq2")


def parameters_from_metadata(p):
    return {k:p["mdh2_"+k] for k in KEYS}


def elementary(h,p):
    hm=h/1000
    d0=[10**-p[k] for k in ("pk01","pk02")]
    dq=[10**-p[k] for k in ("pkq1","pkq2")]
    a,b=hm/d0[0],hm/d0[1];c,d=hm/dq[0],hm/dq[1]
    p0,pq=1+a+a*b,1+c+c*d
    g=math.sqrt(.17)/(1+1.6*math.sqrt(.17))
    ratio=p["km4a"]/p["k4"]
    k4b=p["km4b"]*dq[0]/d0[0]/ratio
    k4c=p["km4c"]*dq[0]*dq[1]/(d0[0]*d0[1]*ratio)
    k1,km1,k2,km2,k3=p["k1"]/p0/60,p["km1"]/60,p["k2"]/60,p["km2"]/60,p["k3"]*g/60
    k4=(p["k4"]+k4b*g*c+k4c*4*g*c*d)/pq/60
    km4=(p["km4a"]+p["km4b"]*g*c+p["km4c"]*4*g*c*d)/p0/60
    km3=k1*k2*k3*k4/(km1*km2*km4*(8.3e-10/h))
    return [k1,km1,k2,km2,k3,km3,k4,km4]


def reference_turnover(p):
    k=elementary(1e-4,p)
    return k[4]*k[6]/(k[4]+k[6])


def solve(a,b):
    """Gaussian elimination with partial pivoting, for enzyme occupancies."""
    a=[list(row)+[v] for row,v in zip(a,b)]
    for j in range(len(b)):
        i=max(range(j,len(b)),key=lambda i:abs(a[i][j]))
        a[i],a[j]=a[j],a[i]
        if abs(a[j][j])<1e-25: raise ValueError("singular enzyme balance")
        v=a[j][j];a[j]=[x/v for x in a[j]]
        for i in range(len(b)):
            if i!=j:
                v=a[i][j];a[i]=[x-v*y for x,y in zip(a[i],a[j])]
    return [row[-1] for row in a]


def mdh2_turnover(values,h,p):
    nad,mal,oaa,nadh=values;k=elementary(h,p)
    mal/=1+h/1000/10**-4.715;oaa/=1+h/1000/10**-3.9
    u=[k[0]*nad,k[2]*mal,k[4],k[6]]
    w=[k[1],k[3],k[5]*oaa,k[7]*nadh]
    # Occupancy systems can be ill conditioned near forward/reverse cancellation.
    # Use 40-digit independent linear algebra; keep the conservation tolerances.
    with localcontext() as context:
        context.prec=40
        scale=Decimal(max(u+w))
        u=[Decimal(x)/scale for x in u];w=[Decimal(x)/scale for x in w]
        zero,one=Decimal(0),Decimal(1)
        a=[[zero]*4 for _ in range(4)]
        for i in range(4):
            j=(i+1)%4
            a[j][i]+=u[i];a[i][i]-=u[i]
            a[i][j]+=w[i];a[j][j]-=w[i]
        a[3]=[one]*4
        occupied=solve(a,[zero,zero,zero,one])
        return float(scale*(u[2]*occupied[2]-w[2]*occupied[3]))



def require(condition,message):
    if not condition: raise ValueError(message)


def assays(root):
    evidence=json.loads(DATA.read_text())
    p=evidence["table_1_original_units_means"]
    with (root/"assays.csv").open(newline="") as f:rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
    require(len(rows)==36,"missing bidirectional pH controls")
    for r in rows:
        expected=mdh2_turnover([r[k] for k in ("NAD","Mal","OAA","NADH")],r["H"],p)
        require(math.isclose(r["turnover"],expected,rel_tol=1e-9,abs_tol=1e-10),"Rust tree/independent occupancy flux mismatch")
        for key,v in zip(("k1","km1","k2","km2","k3","km3","k4","km4"),elementary(r["H"],p)):
            require(math.isclose(r[key],v,rel_tol=1e-12),"elementary assay parameter mismatch")
        require(math.isclose(r["reference_turnover"],reference_turnover(p),rel_tol=1e-12),"reference capacity mismatch")
    comparisons=[]
    for r in evidence["equilibrium_table_2"]:
        predicted=8.3e-13/10**-r["ph"]
        comparisons.append(dict(r,predicted_species_ratio=predicted,relative_discrepancy=predicted/r["reported_species_ratio"]-1))
    report={"kind":"Imported author-fit parameters; independent equation verification, not raw-data refit", "assay_conditions_verified":len(rows),"reference_forward_turnover_per_s":reference_turnover(p),"source_equilibrium_comparison":comparisons,"max_relative_equilibrium_discrepancy":max(abs(r["relative_discrepancy"]) for r in comparisons),"equilibrium_warning":"Source used database equilibrium in its global fit; table 2 observations differ, especially pH 7. Do not claim all observations lie in reported error bars."}
    (root/"mdh2_report.json").write_text(json.dumps(report,indent=2)+"\n")
    print(f"36 MDH2 pH/direction conditions verified; reference turnover {reference_turnover(p):.9f} s^-1; maximum experimental equilibrium discrepancy {report['max_relative_equilibrium_discrepancy']:.3%}")


def diagnosis(root):
    from validate_shuttle_enzymes import validate,F
    metadata,traces=validate(root,calibration=True,diagnosis=True)
    evidence=json.loads(DATA.read_text());parameters=evidence["table_1_original_units_means"]
    end={k:r[-1] for k,r in traces.items()}
    reports={}
    for p in metadata:
        name=p["scenario"];p={k:float(v) for k,v in p.items() if k!="scenario"}
        require(parameters_from_metadata(p)==parameters,"exported MDH2 parameter provenance mismatch")
        rows=traces[name];e=rows[-1];f=rows[0]
        threshold=p["atp_load"]/(p["h_per_atp"]*F)
        reports[name]={"max_pmf_v":max(r["pmf"] for r in rows),"synthesis_threshold_v":threshold,"first_synthesis_sample_s":next((r["time_s"] for r in rows if r["synth_ATP"]>0),None),"mdh2_mol":e["MDH2_e"],"respiration_nadh_mol":e["NR"],"oxygen_consumed_mol":f["O2"]-e["O2"],"gross_pumped_protons_mol":10*e["NR"],"leak_return_mol":e["leak_extent"],"agc_protons_return_mol":e["AGC_e"],"phosphate_protons_return_mol":2*e["PiC"],"inner_capacitor_charge_mol":e["transfer_charge"],"final_psi_v":e["psi"],"final_chemical_pmf_v":e["pmf"]-e["psi"],"final_matrix_ph":-math.log10(e["matrix_H"]/p["matrix_volume"]/1000),"synthesized_atp_mol":e["synth_ATP"],"cytosolic_atp_mol":e["ATP"],"pump_cycles_mol":e["cycles"],"pump_current_a_m2":e["Ipump"],"voltage_v":e["voltage_v"],"matrix_oaa_mol":e["OAA_m"],"matrix_malate_mol":e["Mal_m"],"matrix_nadh_mol":e["NADH_m"]}
    require(end["legacy_proxy"]["synth_ATP"]==0,"v0.12 limitation not reproduced")
    for name in ("mdh2_blocked","no_oxygen"):
        require(end[name]["NR"]==end[name]["synth_ATP"]==0,f"{name}: hidden respiratory/ATP source")
    require(end["mdh2_reference"]["NR"]>0,"MDH2 did not supply respiration")
    require(end["mdh2_x10"]["NR"]>end["mdh2_reference"]["NR"],"MDH2 capacity not connected to respiration")
    require(end["all_mas_x10"]["synth_ATP"]>0,"combined capacity sensitivity did not cross energy threshold")
    require(end["all_mas_x10"]["cycles"]>end["mdh2_reference"]["cycles"],"ATP did not support Na/K demand")
    require(abs(end["all_mas_x10"]["voltage_v"]-end["mdh2_reference"]["voltage_v"])>1e-4,"missing membrane feedback")
    require(end["ant_blocked"]["ANT"]==0 and end["ant_blocked"]["matrix_ATP"]>0,"ATP bypassed ANT or no matrix ATP accumulated")
    require(end["small_capacitance"]["synth_ATP"]>0,"capacitor sensitivity no longer crosses load")
    for name in ("mdh2_reference","mdh2_x10","got2_x10","ogc_x10","no_leak"):
        require(reports[name]["max_pmf_v"]<reports[name]["synthesis_threshold_v"] and end[name]["synth_ATP"]==0,"diagnostic threshold classification changed")
    report={"kind":"Mixed-species parameter extrapolation and synthetic causal sensitivity, not neuronal calibration", "scenarios":reports}
    (root/"diagnosis_report.json").write_text(json.dumps(report,indent=2)+"\n")
    for name,r in reports.items():print(f"{name}: max PMF {r['max_pmf_v']:.6f} V / threshold {r['synthesis_threshold_v']:.6f}; ATP {r['synthesized_atp_mol']:.6e} mol")


if __name__=="__main__":
    assays(Path(sys.argv[1] if len(sys.argv)>1 else "output/mdh2_assays"))
    diagnosis(Path(sys.argv[2] if len(sys.argv)>2 else "output/mdh2_diagnosis"))
