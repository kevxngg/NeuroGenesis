"""Independent checks and registered decision rules for the v0.18 supply study.

Registration: docs/science-superpowers/preregistrations/2026-12-01-substrate-supply.md
Fick rates are recomputed from exported concentrations and boundary parameters;
import extents are checked against trapezoidal integration of the exported rates.
"""
import csv
import json
import math
from pathlib import Path
import sys
from validate_coupled import F, require
from validate_shuttle_enzymes import SPECIES, validate as validate_chemistry
from validate_activity import check_electrode, check_pair, convergence_metrics, recovery
from validate_basal_pump import check_pump

CONDITIONS = ('closed', 'supplied', 'supplied_icl', 'supplied_no_o2', 'supplied_low_o2')
ENDPOINTS = (0.35, 2.0, 10.0)
POOL_KEYS = tuple(SPECIES) + ('Na_i', 'Na_o', 'K_i', 'K_o', 'Cl_i', 'Cl_o')


def records(path):
    with path.open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def sample_at(rows, t):
    """Row at an exact registered time, or None when the trajectory stopped earlier."""
    hits = [r for r in rows if abs(r['time_s'] - t) < 1e-7]
    require(len(hits) <= 1, 'duplicated sample time')
    return hits[0] if hits else None


def deltas(train, rest, key):
    out = {}
    for t in ENDPOINTS:
        a, b = sample_at(train, t), sample_at(rest, t)
        out[t] = None if a is None or b is None else a[key] - b[key]
    return out


def check_supply(name, rows, p, s, check_integral=True):
    vol = p['inside_volume_m3']
    for row in rows:
        if s['enabled']:
            for rate, amount, b, gk in (('glc_import_rate', 'glucose', 'glc_boundary', 'glc_conductance'),
                                        ('O2_import_rate', 'O2', 'o2_boundary', 'o2_conductance')):
                c = row[amount] / vol
                expected = s[gk] * (s[b] - c)
                # Near equilibrium boundary-cell cancellation leaves roundoff of
                # order G*max(C)*eps; scale the absolute tolerance accordingly.
                floor = 1e-12 * s[gk] * max(s[b], c) + 1e-40
                require(math.isclose(row[rate], expected, rel_tol=1e-10, abs_tol=floor),
                        f'{name}: {amount} Fick rate')
        else:
            require(all(row[k] == 0 for k in ('glc_import', 'O2_import', 'glc_import_rate', 'O2_import_rate')),
                    f'{name}: closed cell exchanged substrate')
    if check_integral:
        check_import_integral(name, rows)


def check_import_integral(name, rows):
    """Each exported import extent must equal the cumulative trapezoid of its rate.

    Cumulative comparison: a per-step tolerance relative to the whole trace would
    accept a stuck or halved extent because single 1 ms increments are tiny.
    """
    for key, rate in (('glc_import', 'glc_import_rate'), ('O2_import', 'O2_import_rate')):
        x0, cumulative = rows[0][key], 0.0
        total = max(abs(r[key] - x0) for r in rows)
        for a, b in zip(rows, rows[1:]):
            cumulative += 0.5 * (a[rate] + b[rate]) * (b['time_s'] - a['time_s'])
            tolerance = 1e-2 * abs(cumulative) + 1e-4 * total + 1e-30
            require(abs((b[key] - x0) - cumulative) <= tolerance,
                    f'{name}: {key} not the integral of its rate')


# Cited constants (docs/SUBSTRATE_SUPPLY.md), re-implemented independently of Rust.
def expected_conductances(area_m2, temperature_k=279.45):
    scale = (temperature_k / 298.15) * (0.8900e-3 / 1.463e-3)
    distance = 15e-6
    g_o2 = 2.10e-9 * scale * area_m2 / distance
    g_glc = 0.2 * 6.73e-10 * scale / 1.6 ** 2 * area_m2 / distance
    return g_glc, g_o2


def common_convergence(coarse, fine, keys):
    """Registered rule: compare every common sample (a truncated arm keeps its prefix)."""
    n = min(len(coarse), len(fine))
    result = convergence_metrics(coarse[:n], fine[:n], keys)
    result['common_samples'] = n
    result['complete'] = len(coarse) == len(fine)
    return result


def primary_status(components, converged):
    if not converged:
        return 'unverified_convergence'
    if any(v is False for v in components.values()):
        return 'not_supported'
    if any(v is None for v in components.values()):
        return 'indeterminate'
    return 'supported'


def evaluate(pairs):
    """Registered P1/P2 components from per-condition summaries."""
    c, s = pairs['closed'], pairs['supplied']
    comp = {}
    atp = s['rest_atp']
    comp['P1_atp_sustained'] = None if atp['end'] is None else atp['end'] >= 0.5 * atp['max']
    comp['P1_atp_above_closed'] = (None if atp['end'] is None or c['rest_atp']['end'] is None
                                   else atp['end'] > c['rest_atp']['end'])
    for key in ('Na_i', 'K_o'):
        d = s['delta'][key]
        if any(d[t] is None for t in ENDPOINTS) or abs(d[0.35]) <= 1e-24:
            comp[f'P2_monotone_{key}'] = None
        else:
            comp[f'P2_monotone_{key}'] = abs(d[10.0]) < abs(d[2.0]) < abs(d[0.35])
        fs, fc = s['f10'][key], c['f10'][key]
        comp[f'P2_better_than_closed_{key}'] = None if fs is None or fc is None else fs > fc
    return comp


def summarize(train, rest, completed):
    pair = dict(delta={}, f10={}, f2={}, tau_s={}, crossed={}, completed=completed)
    for key in ('Na_i', 'K_o', 'ATP', 'ENa', 'EK', 'voltage_v', 'cycles', 'O2_import', 'glc_import'):
        d = deltas(train, rest, key)
        pair['delta'][key] = d
    for key in ('Na_i', 'K_o'):
        d = pair['delta'][key]
        for label, t in (('f2', 2.0), ('f10', 10.0)):
            if d[0.35] is None or d[t] is None:
                pair[label][key] = None
            else:
                pair[label][key], crossed = recovery(d[0.35], d[t])
                if t == 10.0:
                    pair['crossed'][key] = crossed
        ratio = None if d[10.0] is None or d[0.35] in (None, 0) else abs(d[10.0] / d[0.35])
        pair['tau_s'][key] = (-(10.0 - 0.35) / math.log(ratio)) if ratio and 0 < ratio < 1 else None
    end = sample_at(rest, 10.0)
    pair['rest_atp'] = dict(end=None if end is None else end['ATP'], max=max(r['ATP'] for r in rest))
    pair['rest_drift_mol'] = {k: max(abs(r[k] - rest[0][k]) for r in rest) for k in ('Na_i', 'K_o')}
    pair['min_O2_rest'] = min(r['O2'] for r in rest)
    pair['final_rest'] = {k: rest[-1][k] for k in ('time_s', 'ATP', 'O2', 'glucose', 'cycles', 'Cl_i', 'Cl_o')}
    return pair


def validate(root):
    metadata, traces = validate_chemistry(root, diagnosis='substrate_supply')
    params = {m['scenario']: {k: float(v) for k, v in m.items() if k != 'scenario'} for m in metadata}
    pumps = {r['scenario']: {k: float(v) for k, v in r.items() if k != 'scenario'} for r in records(root / 'pump.csv')}
    supplies = {r['scenario']: {k: float(v) for k, v in r.items() if k != 'scenario'} for r in records(root / 'supply.csv')}
    summary = {r['scenario']: r for r in records(root / 'activity.csv')}
    require(set(pumps) == set(supplies) == set(summary) == set(traces), 'incomplete study files')
    for name, rows in traces.items():
        p, c, s = params[name], dict(pumps[name], enabled=1.0), supplies[name]
        scale = 2 if name.endswith('_half') else 1
        require(p['dt_s'] == 2.5e-6 / scale and p['steps'] == 4000000 * scale
                and p['sample_every'] == 400 * scale, f'{name}: unregistered protocol')
        require(all(abs(r['time_s'] - i * 1e-3) < 1e-7 for i, r in enumerate(rows)), f'{name}: time grid')
        require(c['g0'] == -30500 and c['h_ref'] == 1e-4 and c['na_scale'] == 10 and c['k_scale'] == 2
                and c['atp_scale'] == .001 and c['gK_background'] == 0, f'{name}: unregistered pump')
        enabled = not name.startswith('closed_')
        require(s['enabled'] == (1 if enabled else 0), f'{name}: wrong supply mode')
        if enabled:
            require(s['glc_boundary'] == 1.0, f'{name}: glucose boundary')
            require(s['o2_boundary'] == (0.0 if name.startswith('supplied_no_o2') else 0.2), f'{name}: O2 boundary')
        amplitude = 0.2 if '_train' in name else 0.0
        require(float(summary[name]['amplitude_a_m2']) == amplitude, f'{name}: stimulus')
        x = rows[0]
        require(abs(x['INa'] + 3 * x['Ipump']) < 1e-11 and abs(x['IK'] - 2 * x['Ipump']) < 1e-11
                and abs(x['ICl']) < 1e-11, f'{name}: basal species closure')
        for i, row in enumerate(rows):
            check_electrode(row, i, p, amplitude)
            check_pump(row, p, c)
        check_supply(name, rows, p, s)
    # Registered conductances recomputed from cited constants and exported area/T;
    # icl/no_o2 share supplied's values, low_o2 scales O2 by 0.01.
    for name, s in supplies.items():
        if not s['enabled']:
            continue
        g_glc, g_o2 = expected_conductances(params[name]['area_m2'], params[name]['temperature_k'])
        require(math.isclose(s['glc_conductance'], g_glc, rel_tol=1e-12), f'{name}: glucose conductance')
        factor = 0.01 if name.startswith('supplied_low_o2') else 1.0
        require(math.isclose(s['o2_conductance'], factor * g_o2, rel_tol=1e-12), f'{name}: O2 conductance')
    # supplied_icl differs from supplied only in chloride; Na/K closure identical.
    require(pumps['supplied_icl_rest'] == pumps['supplied_rest'], 'chloride variant changed Na/K closure')
    icl, base = traces['supplied_icl_rest'][0], traces['supplied_rest'][0]
    require(icl['Cl_i'] < base['Cl_i'] and icl['Cl_o'] < base['Cl_o'], 'chloride closure not applied')
    report = dict(scope='registered model verification; not physiological validation', pairs={})
    for condition in CONDITIONS:
        for suffix in (('', '_half') if condition == 'supplied' else ('',)):
            tn, rn = f'{condition}_train{suffix}', f'{condition}_rest{suffix}'
            check_pair(traces[tn], traces[rn], params[tn], params[rn])
            require(pumps[tn] == pumps[rn] and supplies[tn] == supplies[rn], 'paired configuration differs')
            completed = {m: summary[m]['failure'] == 'none' for m in (tn, rn)}
            pair = summarize(traces[tn], traces[rn], completed)
            pair['spikes'] = {m: int(summary[m]['spikes']) for m in (tn, rn)}
            pair['failure'] = {m: summary[m]['failure'] for m in (tn, rn)}
            for m in (tn, rn):
                pair.setdefault('outside_excess_mM', {})[m] = (
                    (traces[m][0]['Na_o'] + traces[m][0]['K_o'] - traces[m][0]['Cl_o']) / params[m]['outside_volume_m3'])
            report['pairs'][condition + suffix] = pair
    report['convergence'] = {
        m: common_convergence(traces[f'supplied_{m}'], traces[f'supplied_{m}_half'], POOL_KEYS)
        for m in ('rest', 'train')}
    report['converged'] = all(v['passed'] for v in report['convergence'].values())
    report['primary_components'] = evaluate(report['pairs'])
    report['primary_status'] = primary_status(report['primary_components'], report['converged'])
    (root / 'analysis.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    for k, v in report['pairs'].items():
        print(k, 'f2=', v['f2'], 'f10=', v['f10'], 'tau_s=', v['tau_s'],
              'ATP_rest_end=', v['rest_atp']['end'], 'minO2=', v['min_O2_rest'], 'failure=', v['failure'])
    print('PRIMARY:', report['primary_status'], report['primary_components'])
    print('CONVERGENCE:', report['convergence'])
    require(report['converged'], 'convergence failed; evidence saved in analysis.json')
    return report


if __name__ == '__main__':
    validate(Path(sys.argv[1]))
