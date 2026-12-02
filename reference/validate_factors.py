"""Independent validator for the v0.25 one-factor-at-a-time study (study F).

Registration: docs/science-superpowers/preregistrations/v0.25-calyx-factors.md
Recomputes the corrected channel permeability (0.35 pA at the time of maximal
Ca2+ current), the channel grid distances and every traced run with the
independent implementation in validate_stochastic, checks that the base arms
repeat study E seed by seed, and applies the registered rules.
"""
import csv
import json
import math
import sys
from pathlib import Path
from validate_release import F, require, gate_rates, ghk, buffers_of, slope
from validate_stochastic import check_trace, read_rows, stats

ATP, ATP_EGTA = (0.176, 5e5, 1e5), (0.27, 5e5, 1e5)
EGTA = (10.0, 1.05e4, 0.735)
BAPTA = (10.0, 40 * 1.05e4, 40 * 0.735)
BASE_P = 0.15e-12 / (2 * F * 2.0)
# name: (ca_out, buffers, corrected current, grid geometry, half step)
EXPECTED = {
    'base_ctl': (2.0, [ATP], False, False, False), 'base_egta': (2.0, [ATP, EGTA], False, False, False),
    'cur_ctl': (2.0, [ATP], True, False, False), 'cur_egta': (2.0, [ATP, EGTA], True, False, False),
    'atp_egta': (2.0, [ATP_EGTA, EGTA], False, False, False),
    'geo_ctl': (2.0, [ATP], False, True, False), 'geo_egta': (2.0, [ATP, EGTA], False, True, False),
    'all_ctl': (2.0, [ATP], True, True, False), 'all_egta': (2.0, [ATP_EGTA, EGTA], True, True, False),
    'all_bapta': (2.0, [ATP, BAPTA], True, True, False), 'all_ca050': (0.5, [ATP], True, True, False),
    'all_ca075': (0.75, [ATP], True, True, False), 'all_ca100': (1.0, [ATP], True, True, False),
    'all_ctl_half': (2.0, [ATP], True, True, True),
}
SEEDS, TRACED = 200, 3
EGTA_RANGE = (0.40, 0.72)


def grid(rows=3, cols=6, spacing=35e-9, col=2, offset=19e-9):
    return [math.hypot((c - col) * spacing, offset + r * spacing) for r in range(rows) for c in range(cols)]


def v_star(volts, dt, p, t_end):
    a, b = gate_rates(volts[0])
    m = a / (a + b)
    dm = lambda m, v: gate_rates(v)[0] * (1 - m) - gate_rates(v)[1] * m
    best, vb = 0.0, volts[0]
    for k in range(int(round(t_end / dt))):
        v0, v1 = volts[k], volts[k + 1]
        vm = 0.5 * (v0 + v1)
        k1 = dm(m, v0)
        k2 = dm(m + dt / 2 * k1, vm)
        k3 = dm(m + dt / 2 * k2, vm)
        k4 = dm(m + dt * k3, v1)
        m += dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        i = -ghk(BASE_P, v1, p['ca_rest'], 2.0, p['temperature_k']) * m * m
        if i > best:
            best, vb = i, v1
    return vb


def load(root):
    with open(root / 'metadata.csv', newline='') as f:
        meta = {r['arm']: r for r in csv.DictReader(f)}
    require(set(meta) == set(EXPECTED), 'unregistered or missing arms')
    params = {}
    for name, r in meta.items():
        p = {k: float(v) for k, v in r.items() if k not in ('arm', 'buffers', 'pulses_s', 'distances')}
        p['buffers'] = buffers_of(r['buffers'])
        p['distances'] = [float(x) for x in r['distances'].split('|')] if r['distances'] else None
        p['clamp'] = p['clamp'] == 1.0
        p['stochastic'] = True
        p['pulses'] = [float(v) for v in r['pulses_s'].split('|')]
        params[name] = p
    return params


def check_identity(params, corrected_p):
    g = grid()
    for name, (ca_out, buffers, current, geometry, half) in EXPECTED.items():
        p = params[name]
        same = len(p['buffers']) == len(buffers) and all(
            all(math.isclose(a, b, rel_tol=1e-12) for a, b in zip(x, y)) for x, y in zip(p['buffers'], buffers))
        require(math.isclose(p['ca_out'], ca_out, rel_tol=1e-12) and same, name + ': calcium or buffers')
        require(math.isclose(p['p_channel'], corrected_p if current else BASE_P, rel_tol=1e-9), name + ': current')
        if geometry:
            require(p['distances'] is not None and len(p['distances']) == 18
                    and all(math.isclose(a, b, rel_tol=1e-12) for a, b in zip(p['distances'], g)), name + ': grid')
        else:
            require(p['distances'] is None, name + ': unexpected geometry')
        require(math.isclose(p['dt_s'], 5e-7 if half else 1e-6, rel_tol=1e-12), name + ': time step')
        require(p['seeds'] == SEEDS and p['traced'] == TRACED and p['cluster_channels'] == 18
                and math.isclose(p['coupling_m'], 19e-9, rel_tol=1e-12) and p['neuron_celsius'] == 24,
                name + ': registered calyx settings')


def evaluate(q1, q2, ca_out):
    m = {a: stats(v)['mean'] for a, v in q1.items()}
    inh = lambda c, e: 1 - m[e] / m[c] if m[c] > 0 else None
    i = {'base': inh('base_ctl', 'base_egta'), 'cur': inh('cur_ctl', 'cur_egta'),
         'atp': inh('base_ctl', 'atp_egta'), 'geo': inh('geo_ctl', 'geo_egta'), 'all': inh('all_ctl', 'all_egta')}
    f1 = None if i['all'] is None else EGTA_RANGE[0] <= i['all'] <= EGTA_RANGE[1]
    f2 = 0.05 <= m['all_ctl'] <= 0.5
    pts = [(ca_out[a], m[a]) for a in ('all_ca050', 'all_ca075', 'all_ca100')]
    s = slope(pts) if all(v > 0 for _, v in pts) else None
    f3 = None if s is None else 3.0 <= s <= 4.5
    bapta = inh('all_ctl', 'all_bapta')
    return dict(F1_all_egta_inhibition=i['all'], F1_supported=f1, F2_mean_Q1_all=m['all_ctl'], F2_supported=f2,
                F3_slope_all=s, F3_supported=f3, inhibition=i,
                factor_effects={k: i[k] - i['base'] for k in ('cur', 'atp', 'geo', 'all')},
                all_bapta_inhibition=bapta, mean_Q1=m,
                mean_PPR={a: stats(q2[a])['mean'] / m[a] for a in ('base_ctl', 'all_ctl', 'all_ca100')})


def status(c, converged, validated):
    if not converged or not validated:
        return 'unverified'
    f1 = c['F1_supported']
    return 'indeterminate' if f1 is None else ('supported' if f1 else 'not_supported')


def validate(root, e_root=None):
    root = Path(root)
    params = load(root)
    rows0 = read_rows(root / 'base_ctl_s0.csv')
    vs = v_star([r['v'] for r in rows0], 1e-6, params['base_ctl'], params['base_ctl']['pulses'][1])
    require(math.isclose(vs, params['base_ctl']['v_star'], rel_tol=1e-12, abs_tol=1e-15), 'v_star differs')
    corrected = -0.35e-12 / ghk(1.0, vs, params['base_ctl']['ca_rest'], 2.0, params['base_ctl']['temperature_k'])
    check_identity(params, corrected)
    with open(root / 'summary.csv', newline='') as f:
        summary = list(csv.DictReader(f))
    q1, q2 = {}, {}
    for r in summary:
        require(r['failure'] == 'none', f"{r['arm']} s{r['seed']}: failed run")
        q1.setdefault(r['arm'], []).append(float(r['Q1']))
        q2.setdefault(r['arm'], []).append(float(r['Q2']))
    for a in EXPECTED:
        require(len(q1.get(a, [])) == SEEDS, a + ': summary rows')
        for seed in range(TRACED):
            got = check_trace(a, seed, params[a], read_rows(root / f'{a}_s{seed}.csv'))
            require(abs(got[0] - q1[a][seed]) <= 1e-12 + 1e-8 * q1[a][seed]
                    and abs(got[1] - q2[a][seed]) <= 1e-12 + 1e-8 * q2[a][seed], f'{a} s{seed}: summary differs')
    control = None
    if e_root is not None:
        with open(Path(e_root) / 'summary.csv', newline='') as f:
            e = {}
            for r in csv.DictReader(f):
                e.setdefault(r['arm'], []).append((float(r['Q1']), float(r['Q2'])))
        control = all(e[ea] == list(zip(q1[fa], q2[fa])) for fa, ea in (('base_ctl', 'ca200'), ('base_egta', 'egta10')))
    s_full, s_half = stats(q1['all_ctl']), stats(q1['all_ctl_half'])
    z = abs(s_full['mean'] - s_half['mean']) / max(math.hypot(s_full['se'], s_half['se']), 1e-300)
    converged = z < 3
    ca_out = {a: params[a]['ca_out'] for a in params}
    comps = evaluate({a: v for a, v in q1.items() if a != 'all_ctl_half'},
                     {a: v for a, v in q2.items() if a != 'all_ctl_half'}, ca_out)
    report = dict(scope='conditional model verification against one experimental measurement; not biological validation',
                  experimental_reference='Nakamura et al. 2015: 10 mM EGTA inhibits P14 calyx EPSCs by 56%',
                  v_star=vs, corrected_permeability=corrected, control_identical_to_study_E=control,
                  convergence=dict(stochastic_z=z), converged=converged, components=comps,
                  q1_stats={a: stats(v) for a, v in q1.items()},
                  primary_status=status(comps, converged, control is not False))
    (root / 'analysis.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    print('PRIMARY:', report['primary_status'])
    print('COMPONENTS:', {k: v for k, v in comps.items() if k != 'mean_Q1'})
    print('MEAN Q1:', {k: round(v, 5) for k, v in comps['mean_Q1'].items()})
    print('CONTROL (base = study E):', control, 'CONVERGENCE z:', z, 'v_star:', vs)
    require(converged, 'convergence failed; report preserved')
    require(control is not False, 'base arms differ from study E')
    return report


if __name__ == '__main__':
    validate(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
