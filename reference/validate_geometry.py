"""Independent validator for the v0.26 Nakamura-like geometry study (study G).

Registration: docs/science-superpowers/preregistrations/v0.26-faithful-geometry.md
Recomputes the corrected permeability and the 4 x 4 grid distances, re-integrates
the first traced seeds of every arm with validate_stochastic and applies the
registered decision rules with paired bootstrap intervals.
"""
import csv
import json
import math
import random
import sys
from pathlib import Path
from validate_release import require, ghk, buffers_of
from validate_stochastic import check_trace, read_rows, stats
from validate_factors import grid, v_star

ATP, ATP_EGTA = (0.176, 5e5, 1e5), (0.27, 5e5, 1e5)
EGTA = (10.0, 1.05e4, 0.735)
BAPTA = (10.0, 40 * 1.05e4, 40 * 0.735)
# name: (spacing nm, buffers, residual clamp)
EXPECTED = {
    'g20_ctl': (20, [ATP], False), 'g20_egta': (20, [ATP_EGTA, EGTA], False),
    'g25_ctl': (25, [ATP], False), 'g25_egta': (25, [ATP_EGTA, EGTA], False),
    'g20_clamp_ctl': (20, [ATP], True), 'g20_clamp_egta': (20, [ATP_EGTA, EGTA], True),
    'g20_bapta': (20, [ATP, BAPTA], False),
}
SEEDS, TRACED = 2000, 3
WINDOW = (0.40, 0.72)


def load(root):
    with open(root / 'metadata.csv', newline='') as f:
        meta = {r['arm']: r for r in csv.DictReader(f)}
    require(set(meta) == set(EXPECTED), 'unregistered or missing arms')
    params = {}
    for name, r in meta.items():
        p = {k: float(v) for k, v in r.items() if k not in ('arm', 'buffers', 'pulses_s', 'distances')}
        p['buffers'] = buffers_of(r['buffers'])
        p['distances'] = [float(x) for x in r['distances'].split('|')]
        p['clamp'] = p['clamp'] == 1.0
        p['stochastic'] = True
        p['pulses'] = [float(v) for v in r['pulses_s'].split('|')]
        params[name] = p
    return params


def check_identity(params, corrected):
    for name, (spacing, buffers, clamp) in EXPECTED.items():
        p = params[name]
        g = grid(4, 4, spacing * 1e-9, 1, 15e-9)
        same = len(p['buffers']) == len(buffers) and all(
            all(math.isclose(a, b, rel_tol=1e-12) for a, b in zip(x, y)) for x, y in zip(p['buffers'], buffers))
        require(same and p['clamp'] == clamp and p['ca_out'] == 2.0, name + ': buffers, clamp or calcium')
        require(len(p['distances']) == 16 and all(math.isclose(a, b, rel_tol=1e-12) for a, b in zip(p['distances'], g))
                and p['cluster_channels'] == 16, name + ': grid')
        require(math.isclose(p['p_channel'], corrected, rel_tol=1e-9), name + ': corrected current')
        require(p['seeds'] == SEEDS and p['traced'] == TRACED and p['dt_s'] == 1e-6 and p['neuron_celsius'] == 24,
                name + ': registered settings')


def paired(q, ctl, test, reps=1000, seed=7):
    c, t = q[ctl], q[test]
    point = 1 - sum(t) / sum(c)
    rng = random.Random(seed)
    n = len(c)
    boots = []
    for _ in range(reps):
        idx = [rng.randrange(n) for _ in range(n)]
        boots.append(1 - sum(t[i] for i in idx) / sum(c[i] for i in idx))
    boots.sort()
    return dict(point=point, ci95=[boots[int(0.025 * reps)], boots[int(0.975 * reps) - 1]])


def evaluate(q):
    i20, i25 = paired(q, 'g20_ctl', 'g20_egta'), paired(q, 'g25_ctl', 'g25_egta')
    i20c = paired(q, 'g20_clamp_ctl', 'g20_clamp_egta')
    m = {a: stats(v)['mean'] for a, v in q.items()}
    return dict(G1_inhibition_20=i20, G1_supported=WINDOW[0] <= i20['point'] <= WINDOW[1],
                G2_inhibition_25=i25, G2_supported=WINDOW[0] <= i25['point'] <= WINDOW[1],
                G3_clamped_inhibition_20=i20c, G3_residual_raises_inhibition=i20['point'] > i20c['point'],
                G4_mean_Q1_g20=m['g20_ctl'], G4_supported=0.05 <= m['g20_ctl'] <= 0.5,
                bapta_inhibition_20=paired(q, 'g20_ctl', 'g20_bapta'), mean_Q1=m)


def status(c, validated):
    if not validated:
        return 'unverified'
    return 'supported' if c['G1_supported'] else 'not_supported'


def validate(root):
    root = Path(root)
    params = load(root)
    rows0 = read_rows(root / 'g20_ctl_s0.csv')
    vs = v_star([r['v'] for r in rows0], 1e-6, params['g20_ctl'], params['g20_ctl']['pulses'][1])
    require(math.isclose(vs, params['g20_ctl']['v_star'], rel_tol=1e-12, abs_tol=1e-15), 'v_star differs')
    corrected = -0.35e-12 / ghk(1.0, vs, params['g20_ctl']['ca_rest'], 2.0, params['g20_ctl']['temperature_k'])
    check_identity(params, corrected)
    q1, q2 = {}, {}
    with open(root / 'summary.csv', newline='') as f:
        for r in csv.DictReader(f):
            require(r['failure'] == 'none', f"{r['arm']} s{r['seed']}: failed run")
            q1.setdefault(r['arm'], []).append(float(r['Q1']))
            q2.setdefault(r['arm'], []).append(float(r['Q2']))
    for a in EXPECTED:
        require(len(q1.get(a, [])) == SEEDS, a + ': summary rows')
        for seed in range(TRACED):
            got = check_trace(a, seed, params[a], read_rows(root / f'{a}_s{seed}.csv'))
            require(abs(got[0] - q1[a][seed]) <= 1e-12 + 1e-8 * q1[a][seed], f'{a} s{seed}: summary differs')
    comps = evaluate(q1)
    report = dict(scope='conditional model verification against one experimental measurement; not biological validation',
                  experimental_reference='Nakamura et al. 2015: 10 mM EGTA inhibits P14 calyx EPSCs by 56%',
                  v_star=vs, components=comps, q1_stats={a: stats(v) for a, v in q1.items()},
                  primary_status=status(comps, True))
    (root / 'analysis.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    print('PRIMARY:', report['primary_status'])
    print('COMPONENTS:', {k: v for k, v in comps.items() if k != 'mean_Q1'})
    print('MEAN Q1:', {k: round(v, 5) for k, v in comps['mean_Q1'].items()})
    return report


if __name__ == '__main__':
    validate(sys.argv[1])
