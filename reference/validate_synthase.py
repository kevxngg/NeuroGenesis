"""Independent checks and registered decision rules for the v0.20 synthase study.

Registration: docs/science-superpowers/preregistrations/2026-12-02-reversible-synthase.md
Per-row reversible kinetics, detailed balance and dissipation are recomputed in
validate_shuttle_enzymes.check_reversible_synthase from exported concentrations.
"""
import json
import math
from pathlib import Path
import sys
from validate_coupled import F, require
import validate_shuttle_enzymes
from validate_shuttle_enzymes import R, synthase_affinity, validate as chemistry
from validate_supply import (records, check_supply, expected_conductances, common_convergence,
                             primary_status, summarize, sample_at, POOL_KEYS)
from validate_activity import check_pair, check_electrode
from validate_basal_pump import check_pump
from validate_outer_membrane import (check_frozen_fixture, check_transport, check_boundary_integral,
                                     expected_outer)

CONDITIONS = ('fixed', 'reversible', 'rev_g0_weak', 'rev_g0_strong', 'rev_no_o2')
G0 = {'reversible': -30500.0, 'rev_g0_weak': -27900.0, 'rev_g0_strong': -33500.0, 'rev_no_o2': -30500.0}
SYNTHASE_KEYS = ('synthase_reversible', 'synthase_g0')


# Instantaneous rates that legitimately differ at t=0 between synthase modes (and
# boundary/transport rates, as in v0.19); every state and extent must be equal.
DERIVED_RATES = {'glc_import_rate', 'O2_import_rate', 'outer_H_rate', 'outer_phi', 'synth_rate', 'food_rate'}


def check_initial_state(a, b):
    require({k: v for k, v in a.items() if k not in DERIVED_RATES}
            == {k: v for k, v in b.items() if k not in DERIVED_RATES}, 'intervention changed initial state')


def condition_of(name):
    return next(c for c in sorted(CONDITIONS, key=len, reverse=True) if name.startswith(c + '_'))


def matrix_state(row, p):
    h_o = row['ims_H'] / p['ims_volume']
    h_m = row['matrix_H'] / p['matrix_volume']
    pmf = row['psi'] + R * p['temperature_k'] / F * math.log(h_o / h_m)
    return h_o, h_m, pmf


def real_affinity(row, p, g0=-30500.0):
    """Synthesis affinity with the real matrix potential, for any arm (J/mol)."""
    h_o, h_m, pmf = matrix_state(row, p)
    return synthase_affinity(row, dict(p, synthase_g0=g0, synthase_href=1e-4), h_o, h_m, pmf)


def thermodynamic_audit(rows, p, g0=-30500.0):
    """Fraction of sampled time a synthase turns over against its real affinity."""
    against = total = 0
    worst = 0.0
    for r in rows:
        a = real_affinity(r, p, g0)
        if a is None or r['synth_rate'] == 0:
            continue
        total += 1
        if r['synth_rate'] * a < 0:
            against += 1
            worst = min(worst, a)
        # Fraction is over samples with defined affinity and nonzero turnover.
    return dict(samples=total, against_affinity=against,
                fraction=None if total == 0 else against / total, most_negative_affinity_j_mol=worst)


def evaluate(pairs):
    """Registered components: C1/C2 on the reversible arm; H1 vs fixed; M in no-O2."""
    rev, fixed, no_o2 = pairs['reversible'], pairs['fixed'], pairs['rev_no_o2']
    a = rev['rest_atp']
    comp = dict(C1_atp_sustained=None if a['end'] is None else a['end'] >= 0.5 * a['max'])
    for key in ('Na_i', 'K_o'):
        d = rev['delta'][key]
        comp['C2_recovery_' + key] = (None if d[0.35] is None else False if abs(d[0.35]) <= 1e-24
                                      else None if d[10.0] is None else abs(d[10.0]) < abs(d[0.35]))
    f_end = fixed['rest_atp']['end']
    h1 = None if a['end'] is None or f_end is None else a['end'] < f_end
    mech = no_o2['min_synth_rate_rest'] < 0
    return comp, dict(H1_reversible_below_fixed=h1, M_hydrolysis_without_o2=mech)


def validate(root):
    validate_shuttle_enzymes.DETAILED_BALANCE.update(checked=0, skipped=0)
    metadata, traces = chemistry(root, diagnosis='synthase')
    balance_rows = dict(validate_shuttle_enzymes.DETAILED_BALANCE)
    require(balance_rows['checked'] > 0, 'detailed balance never checked')
    params = {m['scenario']: {k: float(v) for k, v in m.items() if k != 'scenario'} for m in metadata}

    def table(file):
        rows = records(root / file)
        require(len(rows) == len({r['scenario'] for r in rows}), 'duplicate scenario in ' + file)
        return {r['scenario']: {k: float(v) for k, v in r.items() if k != 'scenario'} for r in rows}
    pumps, supplies, outer, synth = table('pump.csv'), table('supply.csv'), table('outer.csv'), table('synthase.csv')
    summary_rows = records(root / 'activity.csv')
    summary = {r['scenario']: r for r in summary_rows}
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
        # Registered synthase mode and G0; same n, capacity and scales everywhere.
        reversible = cond != 'fixed'
        require(p['synthase_reversible'] == (1.0 if reversible else 0.0) == y['reversible'], 'synthase mode')
        if reversible:
            require(p['synthase_g0'] == G0[cond] == y['g0'], 'unregistered G0')
        require(p['synthase_href'] == 1e-4 and p['synthase_kd'] == .1 and p['synthase_kp'] == .1
                and p['synthase_kt'] == .1 and p['synthase_kh'] == 1e-4, 'unregistered synthase scales')
        require(math.isclose(p['h_per_atp'], 8 / 3, rel_tol=1e-15) and p['atp_load'] == 50000.0
                and p['synthase_max'] == 5e-15, 'unregistered synthase stoichiometry/load/capacity')
        require(math.isclose(y['h_per_atp'], p['h_per_atp'], rel_tol=1e-15) and y['capacity'] == p['synthase_max']
                and y['adp_scale'] == p['synthase_kd'] and y['pi_scale'] == p['synthase_kp']
                and y['h_scale'] == p['synthase_kh'] and y['atp_scale'] == p['synthase_kt'],
                'synthase.csv disagrees with metadata')
        gh, gk = expected_outer(p)
        require(math.isclose(c['gH'], gh, rel_tol=1e-12) and math.isclose(c['gK'], gk, rel_tol=1e-12),
                'outer membrane not nominal')
        require(math.isclose(c['initial_K'], rows[0]['K_i'] / p['inside_volume_m3'] * p['ims_volume'],
                             rel_tol=1e-12), 'initial K reserve')
        require(s['enabled'] == 1 and s['glc_boundary'] == 1
                and s['o2_boundary'] == (0 if cond == 'rev_no_o2' else .2), 'substrate boundary')
        gg, go = expected_conductances(p['area_m2'], p['temperature_k'])
        require(math.isclose(s['glc_conductance'], gg, rel_tol=1e-12)
                and math.isclose(s['o2_conductance'], go, rel_tol=1e-12), 'substrate conductance')
        check_supply(name, rows, p, s, check_integral=False)
        quadrature[name] = check_boundary_integral(name, rows)
        check_transport(name, rows, p, c)
        for i, row in enumerate(rows):
            check_electrode(row, i, p, amp)
            check_pump(row, p, dict(pumps[name], enabled=1))
            if not reversible:
                require(row['synth_rate'] >= 0 and row['synth_ATP'] >= -1e-30, 'fixed-load synthase reversed')
        check_frozen_fixture(p, pumps[name], rows[0])
    anchor = 'fixed_rest'
    for name, rows in traces.items():
        check_initial_state(rows[0], traces[anchor][0])
        require(pumps[name] == pumps[anchor] and outer[name] == outer[anchor], 'intervention changed pump/outer')
        ignore = ('dt_s', 'steps', 'sample_every') + SYNTHASE_KEYS
        require({k: v for k, v in params[name].items() if k not in ignore}
                == {k: v for k, v in params[anchor].items() if k not in ignore}, 'intervention changed kinetics')
    report = dict(scope='conditional model verification; not biological validation', pairs={},
                  boundary_quadrature=quadrature)
    for condition in CONDITIONS:
        for suffix in (('', '_half') if condition == 'reversible' else ('',)):
            tn, rn = f'{condition}_train{suffix}', f'{condition}_rest{suffix}'
            check_pair(traces[tn], traces[rn], params[tn], params[rn])
            pair = summarize(traces[tn], traces[rn], {n: summary[n]['failure'] == 'none' for n in (tn, rn)})
            pair['failure'] = {n: summary[n]['failure'] for n in (tn, rn)}
            pair['spikes'] = {n: int(summary[n]['spikes']) for n in (tn, rn)}
            rest = traces[rn]
            p = params[rn]
            pair['min_synth_rate_rest'] = min(r['synth_rate'] for r in rest)
            pair['hydrolysis_samples_rest'] = sum(r['synth_rate'] < 0 for r in rest)
            # Exploratory (added after review): the registered M rule ("any sample
            # < 0") is also met by the initial transient with O2 present; sustained
            # hydrolysis after the first 50 ms discriminates the O2-free arm.
            pair['hydrolysis_samples_rest_after_50ms'] = sum(
                r['synth_rate'] < 0 for r in rest if r['time_s'] > 0.05)
            # Registered T: every arm, rest and train, against the real affinity.
            pair['thermo_audit_g0_-30.5'] = {m: thermodynamic_audit(traces[n], params[n])
                                             for m, n in (('rest', rn), ('train', tn))}
            end = sample_at(rest, 10.0)
            if end is not None:
                vm = p['matrix_volume']
                a = real_affinity(end, p, p['synthase_g0'] if p['synthase_reversible'] else -30500.0)
                h_o, h_m, pmf = matrix_state(end, p)
                pair['final_diagnostics'] = dict(
                    ATP_c_mM=end['ATP'] / p['inside_volume_m3'], ATP_m_mM=end['matrix_ATP'] / vm,
                    ADP_m_mM=end['matrix_ADP'] / vm, Pi_m_mM=end['matrix_Pi'] / vm,
                    pH_c=-math.log10(end['protons'] / p['inside_volume_m3'] / 1000),
                    pH_i=-math.log10(h_o / 1000), pH_m=-math.log10(h_m / 1000), psi_v=end['psi'], pmf_v=pmf,
                    synthesis_affinity_kj_mol=None if a is None else a / 1000,
                    synth_ATP_mol=end['synth_ATP'], ims_K_mol=end['ims_K'], NAD_c_mM=end['NAD_c'] / p['inside_volume_m3'])
            else:
                pair['final_diagnostics'] = None
            report['pairs'][condition + suffix] = pair
    report['convergence'] = {m: common_convergence(traces[f'reversible_{m}'], traces[f'reversible_{m}_half'],
                                                   POOL_KEYS + ('ims_K',)) for m in ('rest', 'train')}
    report['converged'] = all(v['passed'] for v in report['convergence'].values())
    comp, secondary = evaluate(report['pairs'])
    audits = {c: report['pairs'][c]['thermo_audit_g0_-30.5'] for c in CONDITIONS}
    secondary['T_fixed_turns_against_affinity'] = any(
        (a['against_affinity'] or 0) > 0 for a in audits['fixed'].values())
    secondary['T_reversible_never_against_affinity'] = all(
        a['against_affinity'] == 0 for c in CONDITIONS if c != 'fixed' for a in audits[c].values())
    report['detailed_balance_rows'] = balance_rows
    report['primary_components'] = comp
    refinement_complete = all(summary[f'reversible_{m}{x}']['failure'] == 'none'
                              for m in ('rest', 'train') for x in ('', '_half'))
    status = primary_status(comp, report['converged'])
    report['primary_status'] = 'indeterminate' if status == 'supported' and not refinement_complete else status
    report['registered_secondary'] = secondary
    (root / 'analysis.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    for name, pair in report['pairs'].items():
        print(name, 'ATP=', pair['rest_atp'], 'f10=', pair['f10'], 'min_synth=', pair['min_synth_rate_rest'],
              'audit=', pair['thermo_audit_g0_-30.5'], 'diag=', pair['final_diagnostics'])
    print('DETAILED BALANCE ROWS:', report['detailed_balance_rows'])
    print('PRIMARY:', report['primary_status'], comp)
    print('SECONDARY:', secondary)
    print('CONVERGENCE:', report['convergence'])
    require(report['converged'], 'convergence failed; report preserved')
    return report


if __name__ == '__main__':
    validate(Path(sys.argv[1]))
