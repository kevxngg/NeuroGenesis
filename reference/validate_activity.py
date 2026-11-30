"""Independent paired recovery and ATP/ion accounting; no fitted parameters."""
import csv
import json
import math
from pathlib import Path
import sys
from validate_coupled import F, close, require
from validate_shuttle_enzymes import SPECIES, validate as validate_chemistry

CONDITIONS = ('reference', 'no_oxygen', 'no_glucose', 'no_pump', 'no_atp')


def recovery(stop, end, resolution=1e-24):
    require(all(math.isfinite(v) for v in (stop, end, resolution)) and resolution >= 0, 'invalid recovery inputs')
    fraction = 1 - abs(end) / abs(stop) if abs(stop) > resolution else None
    require(fraction is None or math.isfinite(fraction), 'recovery overflow')
    return fraction, stop != 0 and end != 0 and ((stop < 0) != (end < 0))


def paired_changes(train, rest, key):
    require(train and len(train) == len(rest), 'missing paired samples')
    require(all(abs(a['time_s']-b['time_s']) < 1e-9 for a, b in zip(train, rest)), 'unaligned times')
    require(all(a['time_s'] < b['time_s'] for a, b in zip(train, train[1:])), 'unordered times')
    at_stop = [i for i, row in enumerate(train) if abs(row['time_s']-0.35) < 1e-9]
    require(len(at_stop) == 1 and abs(train[-1]['time_s']-2.0) < 1e-8, 'missing analysis endpoints')
    i = at_stop[0]
    return train[i][key]-rest[i][key], train[-1][key]-rest[-1][key]


def check_ledgers(first, row):
    g = row['G']-first['G']
    a = row['ANT']-first['ANT']
    cycles = row['cycles']-first['cycles']
    ak = row.get('ak_extent', 0.0)-first.get('ak_extent', 0.0)
    require(close(row['ATP']-first['ATP'], 2*g+a+ak-cycles), 'unaccounted ATP')
    require(close(row['ADP']-first['ADP'], cycles-2*ak-2*g-a), 'unaccounted ADP')
    if 'PiC' in row:
        require(close(row['Pi']-first['Pi'], cycles-2*g-row['PiC']+first['PiC']), 'unaccounted Pi')
    require(close(row['Na_i']-first['Na_i'], -row['Na_out']+first['Na_out']-3*cycles), 'unaccounted Na')
    require(close(row['K_o']-first['K_o'], row['K_out']-first['K_out']-2*cycles), 'unaccounted K')


def check_protocol(name, p, rows):
    scale = 2 if name.endswith('_half') else 1
    require(p['dt_s'] == 2.5e-6/scale, f'{name}: incorrect time step')
    require(p['steps'] == 800000*scale and p['sample_every'] == 200*scale, 'incorrect steps/cadence')
    require(len(rows) == 4001, 'incomplete repeated-activity trace')
    require(all(abs(row['time_s']-i*.0005) < 1e-8 for i,row in enumerate(rows)), 'incorrect time grid')


def check_pair(train, rest, train_parameters, rest_parameters):
    require(train_parameters == rest_parameters, 'paired kinetic parameters differ')
    require(train and rest and train[0] == rest[0], 'paired initial states differ')


def check_electrode(row, sample_index, p, amplitude):
    # The applied protocol uses integer intervals, NOT the accumulated RK clock.
    # The time grid is checked separately; sub-ps roundoff at an onset is not
    # an extra fractional integration interval or extra delivered electrode charge.
    scale = round(2.5e-6/p['dt_s'])
    step = sample_index*int(p['sample_every'])
    active_steps = sum(max(0, min(400*scale, step-(40000+j*20000)*scale)) for j in range(5))
    expected = amplitude*active_steps*p['dt_s']*p['area_m2']
    require(abs(row['injected_charge_c']-expected) < 1e-22, 'electrode charge inconsistent with integer pulse protocol')


def check_summary(record, rows):
    counts = [int(record[k]) for k in ('spikes','train_spikes','recovery_spikes')]
    require(all(c >= 0 for c in counts) and counts[0] >= counts[1]+counts[2], 'invalid spike windows')
    minimum = float(record['min_atp_mol'])
    maximum = float(record['max_pump_work_j_mol'])
    require(math.isfinite(minimum) and 0 <= minimum <= min(r['ATP'] for r in rows)+1e-28, 'invalid ATP minimum')
    sampled_work = max(F*(3*r['ENa']-2*r['EK']-r['voltage_v']) for r in rows)
    require(math.isfinite(maximum) and maximum >= sampled_work-1e-7, 'incorrect full-step pump work')
    return counts[0]-counts[1]-counts[2]


def convergence_metrics(coarse, fine, pool_keys):
    require(len(coarse) == len(fine) and coarse, 'missing convergence samples')
    require(all(abs(a['time_s']-b['time_s']) < 1e-8 for a,b in zip(coarse,fine)), 'unaligned convergence times')
    max_voltage = max(abs(a['voltage_v']-b['voltage_v']) for a,b in zip(coarse,fine))
    max_pool = max(abs(a[k]-b[k])/max(abs(coarse[0][k]),abs(a[k]),abs(b[k]),1e-24)
                   for a,b in zip(coarse,fine) for k in pool_keys)
    return dict(max_voltage_v=max_voltage, max_relative_pool=max_pool,
                passed=max_voltage < 2e-4 and max_pool < 1e-3)


def validate(root):
    metadata, traces = validate_chemistry(root, diagnosis='repeated_activity')
    params = {p['scenario']: {k: float(v) for k, v in p.items() if k != 'scenario'} for p in metadata}
    with (root/'activity.csv').open(encoding='utf-8', newline='') as stream:
        records = list(csv.DictReader(stream))
    require(len(records) == len(traces) and {r['scenario'] for r in records} == set(traces), 'invalid repeated-activity artifact')
    record_by_name = {r['scenario']: r for r in records}
    for name, rows in traces.items():
        p = params[name]
        check_protocol(name, p, rows)
        amplitude = 0.2 if '_train' in name else 0.0
        record = record_by_name[name]
        require(float(record['amplitude_a_m2']) == amplitude, 'invalid repeated-activity artifact')
        require(int(record['steps']) == round(2.0/p['dt_s']), 'invalid repeated-activity artifact')
        require(float(record['dt_s']) == p['dt_s'], 'invalid repeated-activity artifact')
        require(float(record['pulse_start_s']) == .1 and float(record['pulse_width_s']) == .001, 'invalid repeated-activity artifact')
        require(float(record['pulse_period_s']) == .05 and int(record['pulse_count']) == 5, 'invalid repeated-activity artifact')
        check_summary(record, rows)
        require(abs(rows[-1]['time_s']-2.0) < 1e-8, 'invalid repeated-activity artifact')
        require(rows[0]['synth_ATP'] == rows[0]['matrix_ATP'] == rows[0]['psi'] == 0, 'invalid repeated-activity artifact')
        for sample_index, row in enumerate(rows):
            check_ledgers(rows[0], row)
            check_electrode(row, sample_index, p, amplitude)
            require(all(0 <= row[k] <= 1 for k in ('m', 'h', 'n')), 'invalid channel gates')
            work = F*(3*row['ENa']-2*row['EK']-row['voltage_v'])
            require(math.isfinite(work), 'invalid repeated-activity artifact')
            # Synthetic fixed-load synthase must never run against its affinity.
            if row['synth_rate'] > 0:
                require(p['h_per_atp']*F*row['pmf'] >= p['atp_load'], 'invalid repeated-activity artifact')
        if name.startswith('no_pump'):
            require(all(r['cycles'] == r['Ipump'] == 0 for r in rows), 'invalid repeated-activity artifact')
        if name.startswith('no_oxygen'):
            require(all(r['O2'] == r['NR'] == r['FR'] == r['Qox'] == r['synth_ATP'] == 0 for r in rows), 'invalid repeated-activity artifact')
        if name.startswith('no_glucose'):
            require(all(r['glucose'] == r['G'] == 0 for r in rows), 'invalid repeated-activity artifact')
        if name.startswith('no_atp'):
            require(rows[0]['ATP'] == rows[0]['Ipump'] == 0, 'invalid repeated-activity artifact')
    report = {'scope': 'deterministic model verification, not biological validation', 'pairs': {}}
    for condition in CONDITIONS:
        for suffix in (('', '_half') if condition == 'reference' else ('',)):
            name = condition+suffix
            train, rest = (traces[f'{condition}_{mode}{suffix}'] for mode in ('train', 'rest'))
            check_pair(train, rest, params[f'{condition}_train{suffix}'], params[f'{condition}_rest{suffix}'])
            pair = {}
            for key in ('Na_i', 'K_o', 'ENa', 'EK', 'ATP', 'voltage_v'):
                stop, end = paired_changes(train, rest, key)
                fraction, crossed = recovery(stop, end, 1e-24 if key in ('Na_i', 'K_o', 'ATP') else 1e-9)
                pair[key] = dict(stop_deviation=stop, end_deviation=end, fraction=fraction, crossed=crossed)
            pair['train'] = {k: train[-1][k] for k in ('ATP','matrix_ATP','food_ATP','synth_ATP','ANT','cycles','O2','glucose')}
            pair['matched_ledgers_mol'] = {}
            for key in ('food_ATP','G','T','synth_ATP','ANT','cycles','NR','FR','glucose','O2'):
                stop, end = paired_changes(train, rest, key)
                pair['matched_ledgers_mol'][key] = dict(stop_deviation=stop, end_deviation=end,
                                                       extra_after_stop=end-stop)
            pair['spikes'] = int(record_by_name[f'{condition}_train{suffix}']['spikes'])
            pair['rest_spikes'] = int(record_by_name[f'{condition}_rest{suffix}']['spikes'])
            pair['prestimulus_spikes'] = check_summary(record_by_name[f'{condition}_train{suffix}'], train)
            resolved = all(pair[k]['fraction'] is not None for k in ('Na_i','K_o'))
            pair['supported_recovery'] = resolved and all(pair[k]['fraction'] > 0 for k in ('Na_i','K_o'))
            pair['recovery_status'] = ('indeterminate' if not resolved else
                                       'supported' if pair['supported_recovery'] else 'not_supported')
            report['pairs'][name] = pair
            print(f"{name}: spikes train/rest={pair['spikes']}/{pair['rest_spikes']}; "
                  f"Na recovery={pair['Na_i']['fraction']}; K recovery={pair['K_o']['fraction']}; "
                  f"ATP={train[-1]['ATP']:.6e} mol")
    convergence = {}
    for mode in ('rest', 'train'):
        coarse, fine = traces[f'reference_{mode}'], traces[f'reference_{mode}_half']
        pool_keys = tuple(SPECIES)+('Na_i','Na_o','K_i','K_o','Cl_i','Cl_o')
        convergence[mode] = convergence_metrics(coarse, fine, pool_keys)
    report['convergence'] = convergence
    converged = all(c['passed'] for c in convergence.values())
    statuses = [report['pairs'][k]['recovery_status'] for k in ('reference','reference_half')]
    report['primary_supported'] = converged and all(s == 'supported' for s in statuses)
    report['primary_status'] = ('unverified_convergence' if not converged else
                                'indeterminate' if 'indeterminate' in statuses else
                                'supported' if report['primary_supported'] else 'not_supported')
    # Derived artifact; raw traces remain unchanged.
    (root/'analysis.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    print('Primary paired recovery criterion:', report['primary_supported'])
    print('Convergence:', convergence)
    require(converged, 'time-step convergence failed; measured discrepancies retained in analysis.json')
    return report


if __name__ == '__main__':
    validate(Path(sys.argv[1] if len(sys.argv)>1 else 'output/repeated_activity'))
