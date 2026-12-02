"""Independent validator for the v0.23 presynaptic release study.

Registration: docs/science-superpowers/preregistrations/v0.23-calcium-release.md
Re-integrates every terminal from its exported presynaptic voltage with a
separate implementation written from the equations in docs/PRESYNAPTIC.md, checks
conservation row by row and applies the registered decision rules.
"""
import csv
import json
import math
import sys
from pathlib import Path

F = 6.02214076e23 * 1.602176634e-19
R = 8.31446261815324
ARMS = ('ca050', 'ca075', 'ca100', 'ca150', 'ca200', 'egta10', 'bapta10', 'clamp100', 'ca100_half')
SLOPE_RANGE = (3.0, 4.5)
TOL = 1e-8


def require(ok, message):
    if not ok:
        raise ValueError(message)


ATP = (0.2, 1e5, 1e4)
EGTA = (10.0, 1.05e4, 0.735)
BAPTA = (10.0, 40 * 1.05e4, 40 * 0.735)
# Registered identity of each arm: (external Ca2+ mM, mobile buffers, residual clamp).
EXPECTED = {
    'ca050': (0.5, [ATP], False), 'ca075': (0.75, [ATP], False), 'ca100': (1.0, [ATP], False),
    'ca150': (1.5, [ATP], False), 'ca200': (2.0, [ATP], False), 'egta10': (2.0, [ATP, EGTA], False),
    'bapta10': (2.0, [ATP, BAPTA], False), 'clamp100': (1.0, [ATP], True), 'ca100_half': (1.0, [ATP], False),
}


def check_identity(params):
    """Each arm must be exactly what its registered name says."""
    for name, (ca_out, buffers, clamp) in EXPECTED.items():
        p = params[name]
        same_buffers = len(p['buffers']) == len(buffers) and all(
            all(math.isclose(a, b, rel_tol=1e-12) for a, b in zip(got, want))
            for got, want in zip(p['buffers'], buffers))
        require(math.isclose(p['ca_out'], ca_out, rel_tol=1e-12) and same_buffers and p['clamp'] == clamp,
                name + ': arm does not match its registered identity')
    full, half = params['ca100'], params['ca100_half']
    require(math.isclose(half['dt_s'], full['dt_s'] / 2, rel_tol=1e-12) and half['steps'] == 2 * full['steps'],
            'ca100_half is not the half-step refinement of ca100')


def gate_rates(v):
    mv = v * 1000.0
    return 1780.0 * math.exp(mv / 23.3), 140.0 * math.exp(-mv / 15.0)


def ghk(p, v, ci, co, t):
    x = 2 * F * v / (R * t)
    factor = 1 + x / 2 + x * x / 12 if abs(x) < 1e-6 else x / (1 - math.exp(-x))
    return p * 2 * F * factor * (ci - co * math.exp(-x))


def buffers_of(text):
    return [tuple(float(v) for v in item.split(':')) for item in text.split('|') if item]


def free(b, ca):
    tot, kon, koff = b
    kd = koff / kon
    return tot * kd / (kd + ca)


def ratio_of(b, ca):
    tot, kon, koff = b
    kd = koff / kon
    return tot * kd / (kd + ca) ** 2


def sensor_ca(p, m, ca, v):
    i = ghk(p['p_channel'], v, ca, p['ca_out'], p['temperature_k'])
    influx = max(-i / (2 * F), 0.0) * p['cluster_channels'] * m * m
    rate = sum(b[1] * free(b, ca) for b in p['buffers'])
    lam = math.sqrt(p['diffusion_m2_s'] / rate) if rate > 0 else math.inf
    r = p['coupling_m']
    return ca + influx / (4 * math.pi * p['diffusion_m2_s'] * r) * math.exp(-r / lam)


def total_ca(p, ca):
    bound = sum(b[0] - free(b, ca) for b in p['buffers'])
    return p['volume_m3'] * (ca * (1 + p['fixed_ratio']) + bound)


def deriv(p, x, v):
    d = [0.0] * 12
    a, b = gate_rates(v)
    m, ca = x[0], x[1]
    d[0] = a * (1 - m) - b * m
    i = ghk(p['p_channel'], v, ca, p['ca_out'], p['temperature_k'])
    entry = -i / (2 * F) * p['bouton_channels'] * m * m
    extr = p['extrusion_s'] * (ca - p['ca_rest']) * p['volume_m3']
    ratio = 1 + p['fixed_ratio'] + sum(ratio_of(bf, ca) for bf in p['buffers'])
    d[1] = 0.0 if p['clamp'] else (entry - extr) / (p['volume_m3'] * ratio)
    cs = sensor_ca(p, m, ca, v)
    occ = x[2:8]
    rel = 0.0
    for k in range(6):
        up = (5 - k) * p['kon'] * cs * occ[k] if k < 5 else 0.0
        down = k * p['koff'] * p['b'] ** (k - 1) * occ[k] if k > 0 else 0.0
        fuse = p['l_plus'] * p['f'] ** k * occ[k]
        d[2 + k] -= up + down + fuse
        if k < 5:
            d[3 + k] += up
        if k > 0:
            d[1 + k] += down
        rel += fuse
    refill = x[8] / p['refill_s']
    d[2] += refill
    d[8] = rel - refill
    d[9] = rel
    d[10], d[11] = (0.0, 0.0) if p['clamp'] else (entry, extr)
    return d


def initial_state(p, v):
    a, b = gate_rates(v)
    x = [0.0] * 12
    x[0] = a / (a + b)
    x[1] = p['ca_rest']
    cs = sensor_ca(p, x[0], x[1], v)
    occ = [1.0]
    for i in range(5):
        occ.append(occ[-1] * (5 - i) * p['kon'] * cs / ((i + 1) * p['koff'] * p['b'] ** i))
    s = sum(occ)
    x[2:8] = [o / s for o in occ]
    return x


def integrate(p, volts, dt):
    x = initial_state(p, volts[0])
    out = [list(x)]
    for v0, v1 in zip(volts, volts[1:]):
        vm = 0.5 * (v0 + v1)
        k1 = deriv(p, x, v0)
        k2 = deriv(p, [a + dt / 2 * b for a, b in zip(x, k1)], vm)
        k3 = deriv(p, [a + dt / 2 * b for a, b in zip(x, k2)], vm)
        k4 = deriv(p, [a + dt * b for a, b in zip(x, k3)], v1)
        x = [a + dt / 6 * (b1 + 2 * b2 + 2 * b3 + b4) for a, b1, b2, b3, b4 in zip(x, k1, k2, k3, k4)]
        if p['clamp']:
            x[1] = p['ca_rest']
        out.append(list(x))
    return out


def close(a, b, scale):
    return abs(a - b) <= TOL * max(abs(b), scale)


def load(root):
    with open(root / 'metadata.csv', newline='') as f:
        meta = {r['scenario']: r for r in csv.DictReader(f)}
    require(set(meta) == set(ARMS), 'unregistered or missing arms')
    params = {}
    for name, r in meta.items():
        p = {k: float(v) for k, v in r.items() if k not in ('scenario', 'buffers', 'failure', 'pulses_s')}
        p['buffers'] = buffers_of(r['buffers'])
        p['clamp'] = p['clamp'] == 1.0
        p['pulses'] = [float(v) for v in r['pulses_s'].split('|')]
        p['failure'] = r['failure']
        params[name] = p
    return params


def check_arm(name, p, rows):
    cols = ['m', 'ca_res'] + [f'x{i}' for i in range(6)] + ['empty', 'released', 'entered', 'extruded']
    dt = p['dt_s']
    require(len(rows) == int(p['steps']) + 1 and p['failure'] == 'none', name + ': incomplete arm')
    require(all(abs(r['time_s'] - i * dt) < 1e-12 for i, r in enumerate(rows)), name + ': time grid')
    ref = integrate(p, [r['v'] for r in rows], dt)
    worst = 0.0
    total0 = total_ca(p, rows[0]['ca_res'])
    for r, x in zip(rows, ref):
        for c, val in zip(cols, x):
            scale = {'ca_res': p['ca_rest'], 'entered': 1e-24, 'extruded': 1e-24}.get(c, 1e-12)
            require(close(r[c], val, scale), f'{name}: {c} differs from independent integration at t={r["time_s"]}')
            worst = max(worst, abs(r[c] - val) / max(abs(val), scale))
        require(abs(sum(r[f'x{i}'] for i in range(6)) + r['empty'] - 1) < 1e-12, name + ': sites not conserved')
        require(close(r['ca_sensor'], sensor_ca(p, r['m'], r['ca_res'], r['v']), p['ca_rest']), name + ': sensor Ca2+')
        require(close(r['i_single'], ghk(p['p_channel'], r['v'], r['ca_res'], p['ca_out'], p['temperature_k']), 1e-24),
                name + ': single-channel current')
        rate = sum(p['l_plus'] * p['f'] ** k * r[f'x{k}'] for k in range(6))
        require(close(r['release_rate'], rate, 1e-12), name + ': release rate')
        if not p['clamp']:
            bal = total0 + r['entered'] - r['extruded'] - total_ca(p, r['ca_res'])
            require(abs(bal) <= 1e-9 * max(r['entered'], 1e-24) + 1e-30, name + ': Ca2+ mass balance')
    return worst


def at(rows, t, dt):
    return rows[int(round(t / dt))]


def endpoints(p, rows):
    dt = p['dt_s']
    t1, t2 = p['pulses']
    end = rows[-1]['time_s']
    q1 = at(rows, t2, dt)['released'] - at(rows, t1, dt)['released']
    q2 = rows[-1]['released'] - at(rows, t2, dt)['released']
    spikes = [max(r['v'] for r in rows if a <= r['time_s'] < b) > 0 for a, b in ((t1, t2), (t2, end + dt))]
    peak = max(r['ca_sensor'] for r in rows if t1 <= r['time_s'] < t2)
    return dict(Q1=q1, Q2=q2, PPR=q2 / q1 if q1 > 0 else None, spikes=spikes,
                peak_sensor_ca_uM=peak * 1000, peak_residual_uM=max(r['ca_res'] for r in rows) * 1000,
                peak_release_rate_s=max(r['release_rate'] for r in rows if t1 <= r['time_s'] < t2))


def slope(points):
    xs = [math.log(c) for c, _ in points]
    ys = [math.log(q) for _, q in points]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)


def evaluate(e, ca_out=None):
    ca_out = ca_out or {n: v[0] for n, v in EXPECTED.items()}

    def q(n):
        return e[n]['Q1'] if n in e else None
    pts = [(ca_out[n], q(n)) for n in ('ca050', 'ca075', 'ca100')]
    s = None if any(v is None or v <= 0 for _, v in pts) else slope(pts)
    c1 = None if s is None else SLOPE_RANGE[0] <= s <= SLOPE_RANGE[1]
    ctrl = q('ca200')
    rb = None if not ctrl else q('bapta10') / ctrl
    re_ = None if not ctrl else q('egta10') / ctrl
    c2 = None if rb is None or re_ is None else (rb < 0.5 and re_ > rb)
    p1, p2, pc = (e[n]['PPR'] if n in e else None for n in ('ca100', 'ca200', 'clamp100'))
    c3 = None if p1 is None or p2 is None else (p1 > 1 and p2 < p1)
    c4 = None if pc is None else pc <= 1
    return dict(C1_slope=s, C1_supported=c1, C2_bapta_fraction=rb, C2_egta_fraction=re_, C2_supported=c2,
                C3_PPR_ca100=p1, C3_PPR_ca200=p2, C3_supported=c3, C4_PPR_clamp=pc, C4_supported=c4)


def status(components, converged, validated):
    if not converged or not validated:
        return 'unverified'
    c1 = components['C1_supported']
    return 'indeterminate' if c1 is None else ('supported' if c1 else 'not_supported')


def read_rows(path):
    with open(path, newline='') as f:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]


def validate(root):
    root = Path(root)
    params = load(root)
    check_identity(params)
    rows = {n: read_rows(root / f'{n}.csv') for n in ARMS}
    worst = {n: check_arm(n, params[n], rows[n]) for n in ARMS}
    ends = {n: endpoints(params[n], rows[n]) for n in ARMS}
    require(all(all(e['spikes']) for e in ends.values()), 'a presynaptic spike is missing')
    base = {k: v for k, v in params['ca100'].items() if k not in ('dt_s', 'steps')}
    for n in ARMS:
        p = params[n]
        same = {k: v for k, v in p.items() if k not in ('dt_s', 'steps', 'ca_out', 'buffers', 'clamp')}
        require(same == {k: v for k, v in base.items() if k not in ('ca_out', 'buffers', 'clamp')},
                n + ': unregistered parameter change')
    a, b = ends['ca100'], ends['ca100_half']
    conv = {k: abs(a[k] - b[k]) / max(abs(b[k]), 1e-300) for k in ('Q1', 'Q2')}
    conv['ca_res'] = max(abs(x['ca_res'] - y['ca_res']) / max(y['ca_res'], 1e-300)
                         for x, y in zip(rows['ca100'], rows['ca100_half'][::2]))
    converged = all(v < 1e-3 for v in conv.values())
    comps = evaluate({n: ends[n] for n in ARMS if n != 'ca100_half'}, {n: params[n]['ca_out'] for n in ARMS})
    report = dict(scope='conditional model verification; not biological validation', endpoints=ends,
                  independent_integration_worst_relative=worst, convergence=conv, converged=converged,
                  components=comps, primary_status=status(comps, converged, True))
    (root / 'analysis.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    for n, e in ends.items():
        print(n, {k: e[k] for k in ('Q1', 'Q2', 'PPR', 'peak_sensor_ca_uM', 'peak_residual_uM')})
    print('CONVERGENCE:', conv)
    print('PRIMARY:', report['primary_status'], comps)
    require(converged, 'convergence failed; report preserved')
    return report


if __name__ == '__main__':
    validate(sys.argv[1])
