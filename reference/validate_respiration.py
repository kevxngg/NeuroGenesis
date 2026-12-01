"""Registered v0.22 study B: fixed versus real-potential respiratory gates.

Registration: docs/science-superpowers/preregistrations/v0.22-real-potential-respiration.md
Per-row gates are recomputed independently in validate_shuttle_enzymes
(check_respiratory_gates / quinol_gate); this module applies the decision rules.
"""
import json
import math
from pathlib import Path
import sys
from validate_coupled import F, require
import validate_shuttle_enzymes
from validate_shuttle_enzymes import (validate as chemistry, real_nadh_affinity, real_quinol_affinity,
                                      quinol_gate)
from validate_supply import (records, check_supply, expected_conductances, common_convergence,
                             summarize, sample_at, POOL_KEYS)
from validate_activity import check_pair, check_electrode
from validate_basal_pump import check_pump
from validate_outer_membrane import (check_frozen_fixture, check_transport, check_boundary_integral,
                                     expected_outer)
from validate_synthase import check_initial_state, matrix_state, DERIVED_RATES
from validate_redox import sha256, V020_REVERSIBLE_LINUX_SHA256

CONDITIONS = ('gate220', 'real_nadh', 'real_nadh_q', 'real_nadh_no_o2')
EQUIVALENCE = 0.01
GATE_MARGIN_V = 1e-3
GATE_DRIVE_LIMIT = 0.1
POTENTIALS = dict(resp_nad_e0=-0.320, resp_o2_e0=0.818, resp_q_e0=0.113, resp_href=1e-4,
                  resp_henry=1.3e-5, resp_henry_t=1500.0, resp_p0=101325.0)


def condition_of(name):
    return next(c for c in sorted(CONDITIONS, key=len, reverse=True) if name.startswith(c + '_'))


def audit_t(rows, p, pmf_of=None):
    """Registered T: count samples with an open gate or a positive exported flux
    while the independently recomputed real affinity is <= 0.

    The exported rates (vn, Qox_rate) are audited, not only the gates, so the
    check does not reduce to the validator's own gate formula.
    """
    pmf_of = pmf_of or (lambda r: matrix_state(r, p)[2])
    bad = {'nadh': 0, 'quinol': 0}
    for r in rows:
        pmf = pmf_of(r)
        if p['respiration_real'] and (r['nad_drive'] > 0 or r['vn'] > 0):
            a = real_nadh_affinity(r, p, pmf)
            bad['nadh'] += a is None or a <= 0
        if p['respiration_quinol_real'] and (quinol_gate(r, p, pmf) > 0 or r['Qox_rate'] > 0):
            a = real_quinol_affinity(r, p, pmf)
            bad['quinol'] += a is None or a <= 0
    return bad


def check_initial_state_except_gate(a, b):
    """Common initial state; the NADH gate is the intervention itself.

    At t = 0 the matrix NADH is zero, so the real affinity is -inf (gate 0)
    while the fixed gate reads 1; the flux is zero in both. Every state
    column must still match exactly.
    """
    ignore = DERIVED_RATES | {'nad_drive'}
    require({k: v for k, v in a.items() if k not in ignore} == {k: v for k, v in b.items() if k not in ignore},
            'intervention changed initial state')


def evaluate(pairs):
    g, n, q = (pairs[c]['rest_atp']['end'] for c in ('gate220', 'real_nadh', 'real_nadh_q'))
    b1 = None if g is None or n is None else abs(n - g) / g < EQUIVALENCE
    b3 = None if n is None or q is None else abs(q - n) / n < EQUIVALENCE
    dg, dn = pairs['gate220']['final_diagnostics'], pairs['real_nadh']['final_diagnostics']
    b2 = None if dg is None or dn is None else (dn['pmf_v'] > dg['pmf_v'] and dn['own_gate_bound'])
    return dict(B1_atp_equivalent=b1, B1_relative=None if g is None or n is None else (n - g) / g,
                B2_higher_pmf_and_self_bound=b2, B3_quinol_gate_equivalent=b3,
                B3_relative=None if n is None or q is None else (q - n) / n)


def status(components, converged, control, t_ok):
    # A control that was not run (None) cannot support an interpretation.
    if not converged or control is not True or not t_ok:
        return 'unverified'
    b1 = components['B1_atp_equivalent']
    return 'indeterminate' if b1 is None else ('supported' if b1 else 'not_supported')


def validate(root, v020_dir=None):
    validate_shuttle_enzymes.DETAILED_BALANCE.update(checked=0, skipped=0)
    metadata, traces = chemistry(root, diagnosis='respiration')
    balance_rows = dict(validate_shuttle_enzymes.DETAILED_BALANCE)
    require(balance_rows['checked'] > 0, 'detailed balance never checked')
    params = {m['scenario']: {k: float(v) for k, v in m.items() if k != 'scenario'} for m in metadata}

    def table(file):
        rows = records(root / file)
        require(len(rows) == len({r['scenario'] for r in rows}), 'duplicate scenario in ' + file)
        return {r['scenario']: {k: float(v) for k, v in r.items() if k != 'scenario'} for r in rows}
    pumps, supplies, outer, synth = table('pump.csv'), table('supply.csv'), table('outer.csv'), table('synthase.csv')
    summary = {r['scenario']: r for r in records(root / 'activity.csv')}
    require(set(pumps) == set(supplies) == set(outer) == set(synth) == set(summary) == set(traces),
            'incomplete study files')
    quadrature, t_audit = {}, {}
    for name, rows in traces.items():
        p, c, s = params[name], outer[name], supplies[name]
        cond = condition_of(name)
        scale = 2 if name.endswith('_half') else 1
        require(p['steps'] == 4000000 * scale and p['sample_every'] == 400 * scale
                and p['dt_s'] == 2.5e-6 / scale, 'unregistered protocol')
        require(all(abs(r['time_s'] - i * .001) < 1e-7 for i, r in enumerate(rows)), 'sample grid')
        amp = .2 if '_train' in name else 0.0
        require(float(summary[name]['amplitude_a_m2']) == amp, 'wrong stimulus')
        require((summary[name]['failure'] == 'none') == (int(summary[name]['completed_steps']) == p['steps']),
                'failure/completion mismatch')
        real = cond != 'gate220'
        require(p['respiration_real'] == (1.0 if real else 0.0), 'respiration mode')
        require(p['respiration_quinol_real'] == (1.0 if cond == 'real_nadh_q' else 0.0), 'quinol gate mode')
        require(all(p[k] == v for k, v in POTENTIALS.items()), 'unregistered redox potentials')
        require(p['nad_energy'] == 220000.0 and p['fad_energy'] == 140000.0, 'fixed energies changed')
        require(p['synthase_reversible'] == 1.0 and p['synthase_g0'] == -30500.0, 'synthase R changed')
        gh, gk = expected_outer(p)
        require(math.isclose(c['gH'], gh, rel_tol=1e-12) and math.isclose(c['gK'], gk, rel_tol=1e-12),
                'outer membrane not nominal')
        require(s['enabled'] == 1 and s['glc_boundary'] == 1
                and s['o2_boundary'] == (0 if cond == 'real_nadh_no_o2' else .2), 'substrate boundary')
        gg, go = expected_conductances(p['area_m2'], p['temperature_k'])
        require(math.isclose(s['glc_conductance'], gg, rel_tol=1e-12)
                and math.isclose(s['o2_conductance'], go, rel_tol=1e-12), 'substrate conductance')
        check_supply(name, rows, p, s, check_integral=False)
        quadrature[name] = check_boundary_integral(name, rows)
        check_transport(name, rows, p, c)
        for i, row in enumerate(rows):
            check_electrode(row, i, p, amp)
            check_pump(row, p, dict(pumps[name], enabled=1))
        check_frozen_fixture(p, pumps[name], rows[0])
        t_audit[name] = audit_t(rows, p)
    anchor = 'gate220_rest'
    for name, rows in traces.items():
        check_initial_state_except_gate(rows[0], traces[anchor][0])
        require(pumps[name] == pumps[anchor] and outer[name] == outer[anchor] and synth[name] == synth[anchor],
                'intervention changed pump/outer/synthase')
        ignore = ('dt_s', 'steps', 'sample_every', 'respiration_real', 'respiration_quinol_real')
        require({k: v for k, v in params[name].items() if k not in ignore}
                == {k: v for k, v in params[anchor].items() if k not in ignore}, 'intervention changed kinetics')
    report = dict(scope='conditional model verification; not biological validation', pairs={},
                  boundary_quadrature=quadrature, t_audit=t_audit, detailed_balance_rows=balance_rows)
    for condition in CONDITIONS:
        for suffix in (('', '_half') if condition == 'real_nadh' else ('',)):
            tn, rn = f'{condition}_train{suffix}', f'{condition}_rest{suffix}'
            check_pair(traces[tn], traces[rn], params[tn], params[rn])
            pair = summarize(traces[tn], traces[rn], {n: summary[n]['failure'] == 'none' for n in (tn, rn)})
            pair['failure'] = {n: summary[n]['failure'] for n in (tn, rn)}
            p = params[rn]
            end = sample_at(traces[rn], 10.0)
            if end is None:
                pair['final_diagnostics'] = None
            else:
                h_o, h_m, pmf = matrix_state(end, p)
                pr = dict(p, **POTENTIALS)
                a_real = real_nadh_affinity(end, pr, pmf)
                a_head = real_nadh_affinity(end, pr, 0.0)
                head = None if a_head is None or math.isinf(a_head) else a_head / (10 * F)
                pair['final_diagnostics'] = dict(
                    pmf_v=pmf, psi_v=end['psi'], nad_drive=end['nad_drive'],
                    real_static_head_v=head,
                    real_nadh_affinity_kj_mol=None if a_real is None or math.isinf(a_real) else a_real / 1000,
                    own_gate_bound=(head is not None and pmf >= head - GATE_MARGIN_V
                                    and end['nad_drive'] < GATE_DRIVE_LIMIT),
                    NADH_m_fraction=end['NADH_m'] / (end['NADH_m'] + end['NAD_m']),
                    NAD_c_mM=end['NAD_c'] / p['inside_volume_m3'], ATP_c_mM=end['ATP'] / p['inside_volume_m3'],
                    O2_mM=end['O2'] / p['inside_volume_m3'], NR_rate_mol_s=end['vn'],
                    pH_i=-math.log10(h_o / 1000), pH_m=-math.log10(h_m / 1000))
            report['pairs'][condition + suffix] = pair
    report['convergence'] = {m: common_convergence(traces[f'real_nadh_{m}'], traces[f'real_nadh_{m}_half'],
                                                   POOL_KEYS + ('ims_K',)) for m in ('rest', 'train')}
    report['converged'] = all(v['passed'] for v in report['convergence'].values())
    control = None
    if v020_dir is not None:
        control = all(sha256(root / f'gate220_{m}.csv') == sha256(Path(v020_dir) / f'reversible_{m}.csv')
                      for m in ('rest', 'train'))
    elif sys.platform.startswith('linux'):
        control = all(sha256(root / f'gate220_{m}.csv') == V020_REVERSIBLE_LINUX_SHA256[m]
                      for m in ('rest', 'train'))
    report['control_identical_to_v020_reversible'] = control
    t_ok = all(v['nadh'] == 0 and v['quinol'] == 0 for v in t_audit.values())
    report['T_no_gate_against_affinity'] = t_ok
    report['components'] = evaluate(report['pairs'])
    report['primary_status'] = status(report['components'], report['converged'], control, t_ok)
    (root / 'analysis.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    for name, pair in report['pairs'].items():
        print(name, 'ATP=', pair['rest_atp'], 'f10=', pair['f10'], 'diag=', pair['final_diagnostics'])
    print('T audit:', t_audit)
    print('CONTROL v0.20 identical:', control)
    print('PRIMARY:', report['primary_status'], report['components'])
    print('CONVERGENCE:', report['convergence'])
    require(report['converged'], 'convergence failed; report preserved')
    require(control is not False, 'gate220 control differs from v0.20 reversible')
    require(t_ok, 'a real respiratory gate opened against its affinity')
    return report


if __name__ == '__main__':
    validate(Path(sys.argv[1]), sys.argv[2] if len(sys.argv) > 2 else None)
