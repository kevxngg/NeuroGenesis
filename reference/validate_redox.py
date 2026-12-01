"""Registered v0.22 sensitivity of the reversible-synthase cell to the fixed
NADH respiration gate energy (nad_redox_j_mol = 210/220/230 kJ/mol).

Registration: docs/science-superpowers/preregistrations/v0.22-redox-gate-sensitivity.md
"""
import hashlib
import json
import math
from pathlib import Path
import sys
from validate_coupled import F, require
import validate_shuttle_enzymes
from validate_shuttle_enzymes import validate as chemistry
from validate_supply import (records, check_supply, expected_conductances, common_convergence,
                             summarize, sample_at, POOL_KEYS)
from validate_activity import check_pair, check_electrode
from validate_basal_pump import check_pump
from validate_outer_membrane import (check_frozen_fixture, check_transport, check_boundary_integral,
                                     expected_outer)
from validate_synthase import check_initial_state, matrix_state

CONDITIONS = ('redox_210', 'redox_220', 'redox_230')
ENERGY = {'redox_210': 210000.0, 'redox_220': 220000.0, 'redox_230': 230000.0}
DEPENDENCE_THRESHOLD = 0.01      # |ATP230 - ATP210| / ATP220
GATE_MARGIN_V = 1e-3             # pmf within 1 mV of nad_energy/(10F)
GATE_DRIVE_LIMIT = 0.1           # nad_drive below this at 10 s
# SHA256 of the v0.20 `reversible_{rest,train}.csv` trajectories on Linux CI,
# recorded in the v0.21 provenance asset (legacy_identity entries 4 and 10).
# Floating-point libraries differ between platforms in the last bit, so byte
# identity is only checked against the same platform: these hashes on Linux,
# or a local v0.20 output directory given as the second argument elsewhere.
V020_REVERSIBLE_LINUX_SHA256 = {
    'rest': 'a3f3c7d8fd5c38f2a2b637d017f7839f073f11d0839eeab40dde235ae7ab6098',
    'train': 'fb5a7f8f541e840d57ece304d1932c49230194fc1ce51f3d37847e62b6e1d098',
}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def condition_of(name):
    return next(c for c in CONDITIONS if name.startswith(c + '_'))


def gate_cap_v(energy):
    return energy / (10 * F)


def evaluate(pairs):
    """Registered components: monotone dependence, magnitude class, gate-bound regime."""
    atp = {c: pairs[c]['rest_atp']['end'] for c in CONDITIONS}
    if any(v is None for v in atp.values()):
        monotone = None
        magnitude = None
    else:
        monotone = atp['redox_210'] < atp['redox_220'] < atp['redox_230']
        magnitude = (atp['redox_230'] - atp['redox_210']) / atp['redox_220']
    bound = {c: pairs[c]['gate_bound'] for c in CONDITIONS}
    return dict(P1_monotone_increasing=monotone, relative_span=magnitude,
                dependence=None if magnitude is None else
                ('gate_dependent' if abs(magnitude) >= DEPENDENCE_THRESHOLD else 'gate_insensitive'),
                P2_all_gate_bound=None if any(v is None for v in bound.values()) else all(bound.values()),
                gate_bound=bound)


def status(components, converged, control_identical):
    # A control that was not run (None) cannot support an interpretation.
    if not converged or control_identical is not True:
        return 'unverified'
    if components['P1_monotone_increasing'] is None:
        return 'indeterminate'
    return 'supported' if components['P1_monotone_increasing'] else 'not_supported'


def validate(root, v020_dir=None):
    validate_shuttle_enzymes.DETAILED_BALANCE.update(checked=0, skipped=0)
    metadata, traces = chemistry(root, diagnosis='redox')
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
    quadrature = {}
    for name, rows in traces.items():
        p, c, s, y = params[name], outer[name], supplies[name], synth[name]
        cond = condition_of(name)
        scale = 2 if name.endswith('_half') else 1
        require(p['steps'] == 4000000 * scale and p['sample_every'] == 400 * scale
                and p['dt_s'] == 2.5e-6 / scale, 'unregistered protocol')
        require(all(abs(r['time_s'] - i * .001) < 1e-7 for i, r in enumerate(rows)), 'sample grid')
        amp = .2 if '_train' in name else 0.0
        require(float(summary[name]['amplitude_a_m2']) == amp, 'wrong stimulus')
        require((summary[name]['failure'] == 'none') == (int(summary[name]['completed_steps']) == p['steps']),
                'failure/completion mismatch')
        # The only registered difference between arms: the NADH gate energy.
        require(p['nad_energy'] == ENERGY[cond] and p['fad_energy'] == 140000.0, 'unregistered redox gate')
        require(p['synthase_reversible'] == 1.0 == y['reversible'] and p['synthase_g0'] == -30500.0
                and p['synthase_href'] == 1e-4 and p['synthase_kd'] == .1 and p['synthase_kp'] == .1
                and p['synthase_kt'] == .1 and p['synthase_kh'] == 1e-4 and p['synthase_max'] == 5e-15
                and math.isclose(p['h_per_atp'], 8 / 3, rel_tol=1e-15), 'synthase R not the registered law')
        gh, gk = expected_outer(p)
        require(math.isclose(c['gH'], gh, rel_tol=1e-12) and math.isclose(c['gK'], gk, rel_tol=1e-12),
                'outer membrane not nominal')
        require(s['enabled'] == 1 and s['glc_boundary'] == 1 and s['o2_boundary'] == .2, 'substrate boundary')
        gg, go = expected_conductances(p['area_m2'], p['temperature_k'])
        require(math.isclose(s['glc_conductance'], gg, rel_tol=1e-12)
                and math.isclose(s['o2_conductance'], go, rel_tol=1e-12), 'substrate conductance')
        check_supply(name, rows, p, s, check_integral=False)
        quadrature[name] = check_boundary_integral(name, rows)
        check_transport(name, rows, p, c)
        for i, row in enumerate(rows):
            check_electrode(row, i, p, amp)
            check_pump(row, p, dict(pumps[name], enabled=1))
        # The fixture is the frozen v0.18/v0.19 one except for the registered
        # intervention, nad_energy, which is checked against ENERGY above.
        check_frozen_fixture(dict(p, nad_energy=220000.0), pumps[name], rows[0])
    anchor = 'redox_220_rest'
    for name, rows in traces.items():
        check_initial_state(rows[0], traces[anchor][0])
        require(pumps[name] == pumps[anchor] and outer[name] == outer[anchor] and synth[name] == synth[anchor],
                'intervention changed pump/outer/synthase')
        ignore = ('dt_s', 'steps', 'sample_every', 'nad_energy')
        require({k: v for k, v in params[name].items() if k not in ignore}
                == {k: v for k, v in params[anchor].items() if k not in ignore}, 'intervention changed kinetics')
    report = dict(scope='conditional model verification; not biological validation', pairs={},
                  boundary_quadrature=quadrature, detailed_balance_rows=balance_rows)
    for condition in CONDITIONS:
        for suffix in (('', '_half') if condition == 'redox_220' else ('',)):
            tn, rn = f'{condition}_train{suffix}', f'{condition}_rest{suffix}'
            check_pair(traces[tn], traces[rn], params[tn], params[rn])
            pair = summarize(traces[tn], traces[rn], {n: summary[n]['failure'] == 'none' for n in (tn, rn)})
            pair['failure'] = {n: summary[n]['failure'] for n in (tn, rn)}
            p = params[rn]
            end = sample_at(traces[rn], 10.0)
            cap = gate_cap_v(p['nad_energy'])
            if end is None:
                pair['gate_bound'] = None
                pair['final_diagnostics'] = None
            else:
                h_o, h_m, pmf = matrix_state(end, p)
                vm = p['matrix_volume']
                pair['gate_bound'] = pmf >= cap - GATE_MARGIN_V and end['nad_drive'] < GATE_DRIVE_LIMIT
                pair['final_diagnostics'] = dict(
                    gate_cap_v=cap, pmf_v=pmf, psi_v=end['psi'], nad_drive=end['nad_drive'],
                    NADH_m_fraction=end['NADH_m'] / (end['NADH_m'] + end['NAD_m']),
                    NAD_c_mM=end['NAD_c'] / p['inside_volume_m3'],
                    ATP_c_mM=end['ATP'] / p['inside_volume_m3'], ATP_m_mM=end['matrix_ATP'] / vm,
                    ADP_m_mM=end['matrix_ADP'] / vm, synth_rate_mol_s=end['synth_rate'],
                    pH_i=-math.log10(h_o / 1000), pH_m=-math.log10(h_m / 1000),
                    O2_consumed_mol=traces[rn][0]['O2'] + end['O2_import'] - end['O2'])
            report['pairs'][condition + suffix] = pair
    report['convergence'] = {m: common_convergence(traces[f'redox_220_{m}'], traces[f'redox_220_{m}_half'],
                                                   POOL_KEYS + ('ims_K',)) for m in ('rest', 'train')}
    report['converged'] = all(v['passed'] for v in report['convergence'].values())
    control = None
    if v020_dir is not None:
        control = all(sha256(root / f'redox_220_{m}.csv') == sha256(Path(v020_dir) / f'reversible_{m}.csv')
                      for m in ('rest', 'train'))
    elif sys.platform.startswith('linux'):
        control = all(sha256(root / f'redox_220_{m}.csv') == V020_REVERSIBLE_LINUX_SHA256[m]
                      for m in ('rest', 'train'))
    report['control_identical_to_v020_reversible'] = control
    report['components'] = evaluate(report['pairs'])
    report['primary_status'] = status(report['components'], report['converged'], control)
    (root / 'analysis.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    for name, pair in report['pairs'].items():
        print(name, 'ATP=', pair['rest_atp'], 'f10=', pair['f10'], 'gate_bound=', pair['gate_bound'],
              'diag=', pair['final_diagnostics'])
    print('CONTROL v0.20 identical:', control)
    print('PRIMARY:', report['primary_status'], report['components'])
    print('CONVERGENCE:', report['convergence'])
    require(report['converged'], 'convergence failed; report preserved')
    require(control is not False, 'redox_220 control differs from v0.20 reversible')
    return report


if __name__ == '__main__':
    validate(Path(sys.argv[1]), sys.argv[2] if len(sys.argv) > 2 else None)
