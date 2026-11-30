"""Verify partial calibration against published constraints; no fabricated raw data.

Rust generates predictions. Fits here recover apparent assay parameters from those
predictions, then compare them with experimental reported parameters. Crow Table IV
is a published MODEL benchmark, not new experimental validation.
"""
import csv
import json
import math
from pathlib import Path
import sys

DATA = Path(__file__).resolve().parents[1] / "data" / "enzyme_calibration.json"


def ordered_fraction(values, h, p):
    """Independent dimensional SBML ordbbr equation, not Rust's log formulation."""
    a, b, product, q = values
    a *= h / p["h_ref"]
    ka, kb, kp, kq, kia, kib, kip, kiq = (p[k] for k in ("ka", "kb", "kp", "kq", "kia", "kib", "kip", "kiq"))
    eq = kiq * kp / (p["ratio"] * kia * kb)
    denominator = a*b*(1+product/kip) + kb*(a+kia) + ka*b
    denominator += (kia*kb/(kiq*kp))*(
        kq*product*(1+a/kia) + q*(kp*(1+ka*b/(kia*kb)) + product*(1+b/kib)))
    return (a*b-product*q/eq)/denominator


def profile_from_metadata(p, enzyme):
    return {key: p[f"{enzyme}_{key}"] for key in ("ka", "kb", "kp", "kq", "kia", "kib", "kip", "kiq", "ratio", "h_ref")}


def calibrated_rate(row, metadata, protein):
    vc, vm = metadata["inside_volume_m3"], metadata["matrix_volume"]
    if protein == "MDH1":
        values = [row[k]/vc for k in ("NADH_c", "OAA_c", "Mal_c", "NAD_c")]
        fraction = ordered_fraction(values, row["protons"]/vc, profile_from_metadata(metadata, "MDH1"))
    elif protein == "MDH2" and metadata.get("mdh2_model",0)==1:
        from validate_mdh2 import mdh2_turnover, parameters_from_metadata, reference_turnover
        parameters=parameters_from_metadata(metadata)
        values=[row[k]/vm for k in ("NAD_m","Mal_m","OAA_m","NADH_m")]
        fraction=mdh2_turnover(values,row["matrix_H"]/vm,parameters)/reference_turnover(parameters)
    elif protein == "MDH2":
        profile = profile_from_metadata(metadata, "MDH1")
        values = [row[k]/vm for k in ("NADH_m", "OAA_m", "Mal_m", "NAD_m")]
        fraction = -ordered_fraction(values, row["matrix_H"]/vm, profile)/profile["ratio"]
    elif protein == "GPD1":
        values = [row[k]/vc for k in ("NADH_c", "DHAP", "G3P", "NAD_c")]
        values[1] *= metadata["dhap_reactive_fraction"]
        fraction = ordered_fraction(values, row["protons"]/vc, profile_from_metadata(metadata, "GPD1"))
    else:
        raise ValueError("no calibration for this protein")
    return metadata[f"{protein}_amount"]*metadata[f"{protein}_kcat"]*fraction


def fit_mm(rows, reverse=False):
    """Nonlinear least squares in log(Km), with capacity eliminated analytically."""
    x = [r["substrate"] for r in rows]
    y = [-r["rate"] if reverse else r["rate"] for r in rows]
    def objective(log_k):
        k = math.exp(log_k)
        f = [s/(k+s) for s in x]
        capacity = sum(a*b for a,b in zip(f,y))/sum(a*a for a in f)
        return sum((capacity*a-b)**2 for a,b in zip(f,y)), capacity, k
    lo, hi = math.log(min(x)*.001), math.log(max(x)*1000)
    ratio = (math.sqrt(5)-1)/2
    for _ in range(180):
        a = hi-ratio*(hi-lo); b = lo+ratio*(hi-lo)
        if objective(a)[0] < objective(b)[0]: hi = b
        else: lo = a
    error, capacity, k = objective((lo+hi)/2)
    return {"capacity": capacity, "km_mol_m3": k, "sse": error}


def require(value, message):
    if not value:
        raise ValueError(message)


def validate(root):
    evidence = json.loads(DATA.read_text(encoding="utf-8"))
    with (root/"profile.csv").open(newline="", encoding="utf-8") as f:
        profiles = {r["enzyme"]:{k:float(v) for k,v in r.items() if k!="enzyme"} for r in csv.DictReader(f)}
    require(set(profiles)=={"MDH1","GPD1"}, "missing assay profiles")
    for key, value in evidence["mdh1"]["binding_constants_micromolar"].items():
        require(math.isclose(profiles["MDH1"][key],value*.001,rel_tol=1e-13),f"MDH1 {key} unit/provenance mismatch")
    with (root/"assays.csv").open(newline="",encoding="utf-8") as f:
        rows = [{k:v if k=="assay" else float(v) for k,v in r.items()} for r in csv.DictReader(f)]
    groups = {name:[r for r in rows if r["assay"]==name] for name in {r["assay"] for r in rows}}
    require(set(groups)=={"mdh1_table_iv","mdh1_oaa","gpd1_forward","gpd1_reverse","gpd1_nad_scan"}, "missing assays")
    for row in rows:
        profile=profiles["MDH1" if row["assay"].startswith("mdh1") else "GPD1"]
        capacity=102.0 if row["assay"].startswith("mdh1") else profile["forward_turnover"]
        expected=capacity*ordered_fraction([row[k] for k in ("A","B","P","Q")],row["H"],profile)
        require(math.isclose(row["rate"],expected,abs_tol=1e-10,rel_tol=1e-11),"Rust/dimensional equation disagree")
    benchmark = evidence["mdh1"]
    expected = [r for row in benchmark["table_iv_rates_umol_min_g"] for r in row]
    observed = [r["rate"] for r in groups["mdh1_table_iv"]]
    require(len(observed)==15,"incomplete published model benchmark")
    maximum = max(abs(a-b) for a,b in zip(expected,observed))
    require(maximum < .012,"Crow Table IV model benchmark not reproduced")
    fits = {name:fit_mm(groups[name], name.startswith("gpd1_") and name!="gpd1_forward")
            for name in ("mdh1_oaa","gpd1_forward","gpd1_reverse","gpd1_nad_scan")}
    forward, reverse = evidence["gpd1"]["forward"], evidence["gpd1"]["reverse"]
    require(abs(fits["gpd1_forward"]["capacity"]-forward["kcat_per_s"]) < 1e-6,"GPD1 forward apparent capacity")
    require(abs(fits["gpd1_forward"]["km_mol_m3"]*forward["reactive_dhap_fraction"]-forward["km_carbonyl_dhap_micromolar"]*.001)<1e-8,"DHAP total/carbonyl conversion")
    require(abs(fits["gpd1_reverse"]["capacity"]-reverse["kcat_per_s"])<1e-6,"GPD1 reverse apparent capacity")
    require(abs(fits["gpd1_reverse"]["km_mol_m3"]-reverse["km_g3p_micromolar"]*.001)<1e-8,"GPD1 reverse affinity")
    require(abs(fits["gpd1_nad_scan"]["capacity"]/reverse["nad_scan_kcat_per_s"]-1)<.03,"NAD dose-response capacity consistency")
    require(abs(fits["gpd1_nad_scan"]["km_mol_m3"]/(reverse["nad_scan_km_micromolar"]*.001)-1)<.03,"NAD dose-response affinity consistency")
    report={"kind":"Verification of literature parameter constraints; Rust-generated curves are predictions, not raw experimental data",
        "mdh1_table_iv_kind":benchmark["table_iv_kind"],"mdh1_max_reference_rate_error_umol_min_g":maximum,
        "apparent_parameter_recovery":fits,"coverage":evidence["coverage"],"network_warning":evidence["network_warning"]}
    (root/"calibration_report.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    validate(Path(sys.argv[1] if len(sys.argv)>1 else "output/enzyme_assays"))
