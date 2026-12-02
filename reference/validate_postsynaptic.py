"""Independent validator for the v0.27 postsynaptic EPSC studies (H and I).

Registrations: docs/science-superpowers/preregistrations/v0.27-postsynaptic-epsc.md (H)
and v0.27-postsynaptic-replication.md (I). Recomputes V*, the corrected permeability
and the grid, re-integrates the traced terminal runs (validate_stochastic), re-integrates
every quantal receptor response with its own RK4, redoes the primary convolution
between the spike and 8 ms after it, refits the 80-20 % decay and applies the
registered rules. Usage: validate_postsynaptic.py <output-dir> <H|I>
"""
import csv
import json
import math
import operator
import sys
from pathlib import Path
from validate_release import require, ghk, buffers_of
from validate_stochastic import check_trace, read_rows
from validate_factors import grid, v_star

REG = {'H': dict(first=0, seeds=200), 'I': dict(first=2000, seeds=2000)}
ARMS = ('ampa', 'full', 'no_mg', 'clements', 'mean_field', 'warm35', 'half')
TAU_WINDOW = (0.57e-3, 0.93e-3)
PEAK_WINDOW = (-4.32e-9, -1.96e-9)
CONVERGENCE = 0.02
SITES, HOLD, QUANTAL, NMDA_PEAK, MG = 554.0, -0.070, -33e-12, -0.4e-9, 1.0
PULSE, WINDOW = 0.002, 0.008
AMPA25 = (1e4, 8e3, 20e3, 10e3, 4e3, 15.0)
NMDA34 = (2e4, 11.0, 1e4, 22.0, 93.0, 183.2, 16.8, 3.6)
SUB = (0.1, 0.4, 0.7, 1.0)


def scaled(rates, factor):
    return tuple(r * factor for r in rates)


def expected_arm(name):
    """(glutamate peak, rate, ampa rates, nmda rates, nmda on, mg, release config)."""
    kufel, clem = (0.748, 2471.0), (1.1, 1 / 1.2e-3)
    nmda25 = scaled(NMDA34, 2.0 ** ((25 - 34) / 10))
    ampa, nmda, glu, on, mg, rel = AMPA25, nmda25, kufel, False, MG, 'stoch'
    if name in ('full', 'no_mg'):
        on = True
    if name == 'no_mg':
        mg = 0.0
    if name == 'clements':
        glu = clem
    if name == 'mean_field':
        rel = 'mean_field'
    if name == 'half':
        rel = 'half'
    if name == 'warm35':
        ampa, nmda = scaled(AMPA25, 2.4 ** 1.0), scaled(NMDA34, 2.0 ** 0.1)
    return glu, ampa, nmda, on, mg, rel


def mg_block(v, mg):
    return 1.0 / (1.0 + mg / 3.57 * math.exp(-0.062 * v * 1e3))


def ampa_rhs(r, x, g):
    kb, ku, ko, kc, kd, kr = r
    c, o, d = x[0:5], x[5:9], x[9:13]
    dc, do, dd = [0.0] * 5, [0.0] * 4, [0.0] * 4
    for i in range(5):
        if i < 4:
            f = (4 - i) * kb * g * c[i]
            dc[i] -= f
            dc[i + 1] += f
        if i > 0:
            b = i * ku * c[i]
            dc[i] -= b
            dc[i - 1] += b
            op = ko * c[i] - kc * o[i - 1]
            de = kd * c[i] - kr * d[i - 1]
            dc[i] -= op + de
            do[i - 1] += op
            dd[i - 1] += de
    return dc + do + dd


def nmda_rhs(r, x, g):
    b1, u1, b2, u2, ko, kc, kd, kr = r
    c0, c1, c2, o, d = x
    a = b1 * g * c0 - u1 * c1
    b = b2 * g * c1 - u2 * c2
    e = ko * c2 - kc * o
    f = kd * c2 - kr * d
    return [-a, a - b, b - e - f, e, f]


def rk4(rhs, x, dt, g0, gm, g1):
    k1 = rhs(x, g0)
    k2 = rhs([a + dt / 2 * b for a, b in zip(x, k1)], gm)
    k3 = rhs([a + dt / 2 * b for a, b in zip(x, k2)], gm)
    k4 = rhs([a + dt * b for a, b in zip(x, k3)], g1)
    return [a + dt / 6 * (p + 2 * q + 2 * r + s) for a, p, q, r, s in zip(x, k1, k2, k3, k4)]


def quantal(glu, ampa, nmda, dt, steps):
    peak, rate = glu
    conc = lambda t: peak * math.exp(-rate * t) if t >= 0 else 0.0
    xa, xn = [1.0] + [0.0] * 12, [1.0, 0.0, 0.0, 0.0, 0.0]
    oa, on = [0.0], [0.0]
    fa = lambda x, g: ampa_rhs(ampa, x, g)
    fn = lambda x, g: nmda_rhs(nmda, x, g)
    for k in range(steps):
        t = k * dt
        g0, gm, g1 = conc(t), conc(t + dt / 2), conc(t + dt)
        xa, xn = rk4(fa, xa, dt, g0, gm, g1), rk4(fn, xn, dt, g0, gm, g1)
        oa.append(sum(s * v for s, v in zip(SUB, xa[5:9])))
        on.append(xn[3])
    return oa, on


def convolve_window(released, kernel, sites, k0, k1):
    """out[k] = sites * sum_j (r[j]-r[j-1]) kernel[k-j] for k0 <= k <= k1."""
    d = [0.0] + [b - a for a, b in zip(released, released[1:])]
    out = {}
    for k in range(k0, k1 + 1):
        lo = max(1, k - len(kernel) + 1)
        out[k] = sites * sum(map(operator.mul, d[lo:k + 1], kernel[k - lo::-1])) if k >= lo else 0.0
    return out


def fit_tau(samples, dt):
    """samples: list of (index, current). 80-20 % log-linear fit after the peak."""
    kp, peak = min(samples, key=lambda s: s[1])
    if peak >= 0:
        return None
    hi, lo = 0.8 * abs(peak), 0.2 * abs(peak)
    pts = []
    for k, v in samples:
        if k < kp:
            continue
        if v >= 0 or abs(v) < lo:
            break
        if abs(v) <= hi:
            pts.append((k * dt, math.log(abs(v))))
    if len(pts) < 3:
        return None
    n = len(pts)
    sx, sy = sum(p[0] for p in pts), sum(p[1] for p in pts)
    sxx, sxy = sum(p[0] ** 2 for p in pts), sum(p[0] * p[1] for p in pts)
    slope = (n * sxy - sx * sy) / (n * sxx - sx * sx)
    return -1 / slope if slope < 0 else None


def close(a, b, rel=1e-6, abs_tol=0.0):
    return math.isclose(a, b, rel_tol=rel, abs_tol=abs_tol)


def evaluate(tau, tau_half, peak, validated):
    converged = tau is not None and tau_half is not None and abs(tau_half - tau) / tau <= CONVERGENCE
    h1 = tau is not None and TAU_WINDOW[0] <= tau <= TAU_WINDOW[1]
    h2 = PEAK_WINDOW[0] <= peak <= PEAK_WINDOW[1]
    status = 'unverified' if not (converged and validated) else ('supported' if h1 else 'not_supported')
    return dict(tau_s=tau, tau_half_s=tau_half, relative_step_change=None if tau is None or tau_half is None
                else abs(tau_half - tau) / tau, converged=converged, tau_in_window=h1, peak_a=peak,
                peak_in_window=h2, primary_status=status)


def load_csv(path):
    with open(path, newline='') as f:
        return list(csv.DictReader(f))


def terminal_params(r):
    p = {k: float(v) for k, v in r.items() if k not in ('config', 'buffers', 'pulses_s', 'distances')}
    p['buffers'] = buffers_of(r['buffers'])
    p['distances'] = [float(x) for x in r['distances'].split('|')]
    p['clamp'] = p['clamp'] == 1.0
    p['pulses'] = [float(v) for v in r['pulses_s'].split('|')]
    return p


def validate(root, study):
    root, reg = Path(root), REG[study]
    term = {r['config']: terminal_params(r) for r in load_csv(root / 'terminal.csv')}
    require(set(term) == {'stoch', 'mean_field', 'half'}, 'terminal configurations')
    releases = {}
    for name, p in term.items():
        rows = load_csv(root / f'release_{name}.csv')
        releases[name] = ([float(r['v']) for r in rows], [float(r['mean_released']) for r in rows])
        vs = v_star(releases[name][0], p['dt_s'], p, (len(rows) - 1) * p['dt_s'])
        corrected = -0.35e-12 / ghk(1.0, vs, p['ca_rest'], 2.0, p['temperature_k'])
        require(close(p['p_channel'], corrected, 1e-9), name + ': corrected permeability')
        g = grid(4, 4, 20e-9, 1, 15e-9)
        require(len(p['distances']) == 16 and all(close(a, b, 1e-12) for a, b in zip(p['distances'], g)), name + ': grid')
        require(p['ca_out'] == 2.0 and p['neuron_celsius'] == 25 and close(p['temperature_k'], 297.15, 1e-12),
                name + ': calyx settings')
        stoch = name != 'mean_field'
        require(p['stochastic'] == (1.0 if stoch else 0.0), name + ': stochastic flag')
        require(p['dt_s'] == (5e-7 if name == 'half' else 1e-6), name + ': time step')
        if stoch:
            require(p['first_seed'] == reg['first'] and p['seeds'] == reg['seeds'], name + ': registered seeds')
    traced = []
    for seed in range(reg['first'], reg['first'] + 3):
        rows = read_rows(root / f'stoch_s{seed}.csv')
        check_trace('stoch', seed, term['stoch'], rows)
        traced.append(seed)
    check_trace('mean_field', None, term['mean_field'], read_rows(root / 'mean_field_s0.csv'))
    mf_rows = read_rows(root / 'mean_field_s0.csv')
    require(all(close(r['released'], m, 1e-12, 1e-18) for r, m in zip(mf_rows, releases['mean_field'][1])),
            'mean-field release trace')

    arms = {r['arm']: r for r in load_csv(root / 'arms.csv')}
    require(set(arms) == set(ARMS), 'unregistered or missing arms')
    kernels = {}
    for name in ARMS:
        a = arms[name]
        glu, ampa, nmda, on, mg, rel = expected_arm(name)
        got_ampa = tuple(float(a[k]) for k in ('ampa_kb', 'ampa_ku', 'ampa_ko', 'ampa_kc', 'ampa_kd', 'ampa_kr'))
        got_nmda = tuple(float(a[k]) for k in ('nmda_kb1', 'nmda_ku1', 'nmda_kb2', 'nmda_ku2', 'nmda_ko', 'nmda_kc',
                                                  'nmda_kd', 'nmda_kr'))
        require(all(close(x, y, 1e-12) for x, y in zip(got_ampa + got_nmda, ampa + nmda)), name + ': receptor rates')
        require(close(float(a['glu_peak_mol_m3']), glu[0], 1e-12) and close(float(a['glu_rate_s']), glu[1], 1e-12),
                name + ': glutamate')
        require(a['release'] == rel and float(a['mg_mol_m3']) == mg and int(a['nmda_on']) == int(on)
                and float(a['sites']) == SITES and float(a['hold_v']) == HOLD and float(a['reversal_v']) == 0.0
                and close(float(a['postsynaptic_temperature_k']), 298.15, 1e-12), name + ': arm identity')
        dt = term[rel]['dt_s']
        rows = load_csv(root / f'epsc_{name}.csv')
        oa, on_ = quantal(glu, ampa, nmda, dt, len(rows) - 1)
        for i, r in enumerate(rows):
            require(abs(float(r['ampa_open_q']) - oa[i]) <= 1e-9 * max(oa) + 1e-15, f'{name}: AMPA kernel at {i}')
            require(abs(float(r['nmda_open_q']) - on_[i]) <= 1e-9 * max(on_) + 1e-15, f'{name}: NMDA kernel at {i}')
        kernels[name] = (oa, on_, rows, dt)
    drive = HOLD
    g_ampa = QUANTAL / (drive * max(kernels['ampa'][0]))
    require(all(close(float(arms[n]['g_ampa_s']), g_ampa, 1e-9) for n in ARMS), 'AMPA calibration')
    g_nmda = float(arms['ampa']['g_nmda_s'])
    require(all(float(arms[n]['g_nmda_s']) == g_nmda for n in ARMS), 'one NMDA conductance for all arms')
    # NMDA calibration with an own convolution: every 100th sample plus the
    # neighbourhood of the Rust peak; the peak must be -0.4 nA and a maximum.
    _, on_, rows_nm, dt_nm = kernels['no_mg']
    nmda_no_mg = [float(r['i_nmda']) for r in rows_nm]
    kp = min(range(len(nmda_no_mg)), key=lambda i: nmda_no_mg[i])
    probe = sorted(set(range(1, len(rows_nm), 100)) | set(range(max(1, kp - 2), min(len(rows_nm), kp + 3))))
    conv = {}
    for k in probe:
        conv.update(convolve_window(releases['stoch'][1], on_, SITES, k, k))
    cur = {k: g_nmda * conv[k] * drive for k in probe}
    scale = abs(min(cur.values()))
    for k in probe:
        require(abs(nmda_no_mg[k] - cur[k]) <= 1e-9 * scale, f'no_mg: NMDA current at {k}')
    require(min(cur, key=cur.get) == kp and close(cur[kp], NMDA_PEAK, 1e-9), 'NMDA calibration (no_mg evoked peak)')

    # Primary convolution and fit, recomputed between the spike and 8 ms after it.
    taus, peaks = {}, {}
    for name in ('ampa', 'half'):
        oa, _, rows, dt = kernels[name]
        rel = expected_arm(name)[5]
        k0, k1 = int(round(PULSE / dt)), int(round((PULSE + WINDOW) / dt))
        conv = convolve_window(releases[rel][1], oa, SITES, k0, k1)
        cur = [(k, g_ampa * conv[k] * drive) for k in range(k0, k1 + 1)]
        scale = max(abs(v) for _, v in cur)
        for k, v in cur:
            require(abs(float(rows[k]['i_ampa']) - v) <= 1e-9 * scale, f'{name}: evoked current at {k}')
        taus[name] = fit_tau(cur, dt)
        peaks[name] = min(v for _, v in cur)
    summary = {r['arm']: r for r in load_csv(root / 'summary.csv')}
    for name in ('ampa', 'half'):
        require(close(float(summary[name]['tau_s']), taus[name], 1e-6), name + ': tau differs from summary')
    descriptive = {}
    for name in ARMS:
        _, _, rows, dt = kernels[name]
        tot = [(i, float(r['i_total'])) for i, r in enumerate(rows)]
        q = [(i, g_ampa * kernels[name][0][i] * drive) for i in range(len(rows))]
        ca = max(float(r['ca_mol_m3']) for r in rows)
        descriptive[name] = dict(peak_a=min(v for _, v in tot), tau_s=fit_tau(tot, dt),
                                 ampa_peak_a=min(float(r['i_ampa']) for r in rows),
                                 nmda_peak_a=min(float(r['i_nmda']) for r in rows),
                                 quantal_peak_a=min(v for _, v in q), quantal_tau_s=fit_tau(q, dt),
                                 ca_peak_mol_m3=ca)
    d = descriptive
    ratios = dict(warm35_over_ampa_tau=d['warm35']['tau_s'] / d['ampa']['tau_s'], measured_35_over_25_tau=0.56 / 0.75,
                  nmda_over_ampa_peak_full=d['full']['nmda_peak_a'] / d['full']['ampa_peak_a'])
    boot = load_csv(root / 'bootstrap.csv')
    bt = sorted(float(r['tau_s']) for r in boot)
    bp = sorted(float(r['peak_a']) for r in boot)
    n = len(bt)
    bootstrap = dict(reps=n, computed_by='Rust example (descriptive, not re-derived here)',
                     tau_ci95=[bt[int(0.025 * n)], bt[int(0.975 * n) - 1]],
                     peak_ci95=[bp[int(0.025 * n)], bp[int(0.975 * n) - 1]])
    comps = evaluate(taus['ampa'], taus['half'], peaks['ampa'], True)
    report = dict(study=study, scope='conditional model verification against one experimental measurement; '
                  'not biological validation',
                  experimental_reference='Postlethwaite et al. 2007: rat MNTB EPSC fast decay 0.75 +/- 0.09 ms, '
                  'amplitude -3.14 +/- 0.59 nA, mEPSC -33 pA at 25 deg C',
                  seeds=reg, traced_seeds=traced, g_ampa_s=g_ampa, g_nmda_s=g_nmda, components=comps,
                  descriptive=descriptive, ratios=ratios, bootstrap=bootstrap,
                  primary_status=comps['primary_status'])
    (root / 'analysis.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    print('PRIMARY:', report['primary_status'])
    print('COMPONENTS:', comps)
    print('RATIOS:', ratios)
    return report


if __name__ == '__main__':
    validate(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else 'H')
