"""Independent dimensional thermodynamics and paired basal-calibration evidence."""
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
from validate_coupled import F, require
from validate_shuttle_enzymes import validate as chemical_validation, SPECIES
from validate_activity import (check_protocol,check_pair,check_summary,check_electrode,
                               check_ledgers,paired_changes,recovery,convergence_metrics)

from constants import R
CONDITIONS=('legacy','thermo_low','healthy_unbalanced','basal_healthy','basal_no_oxygen')


def pump_state(row,p,c):
    vi,vo=p['inside_volume_m3'],p['outside_volume_m3']
    ni,no,ki,ko=(row[k]/vol for k,vol in (('Na_i',vi),('Na_o',vo),('K_i',vi),('K_o',vo)))
    atp,adp,pi,h,w=(row[k]/vi for k in ('ATP','ADP','Pi','protons','water'))
    rt=R*p['temperature_k']
    # Algebraic dimensional implementation, distinct from Rust log-domain arithmetic.
    u=(ni/c['na_scale'])**3*(ko/c['k_scale'])**2*(atp/c['atp_scale'])*w/55000
    v=(no/c['na_scale'])**3*(ki/c['k_scale'])**2*(adp/c['atp_scale'])*(pi/1000)*(h/c['h_ref'])*math.exp((c['g0']-F*row['voltage_v'])/rt)
    df=(1+ni/c['na_scale'])**3*(1+ko/c['k_scale'])**2*(1+atp/c['atp_scale'])*(1+w)/55000
    f,b=c['capacity']*u/(df+v),c['capacity']*v/(df+v)
    affinity=None
    if u>0 and v>0:
        work=F*(3*row['ENa']-2*row['EK']-row['voltage_v'])
        affinity=-c['g0']-rt*math.log(adp*pi/(atp*1000)*h/c['h_ref']/(w/55000))-work
        net=f*(-math.expm1(-affinity/rt)) if affinity>=0 else b*math.expm1(affinity/rt)
    else: net=f-b
    return net,affinity,f,b


def check_pump(row,p,c):
    vm=row['voltage_v']
    if c['enabled']:
        net,a,f,b=pump_state(row,p,c)
        require(math.isclose(row['Ipump']/F,net,rel_tol=1e-10,abs_tol=1e-20),'reversible ATP/ADP/Pi/H pump kinetics')
        if a is not None:
            require((row['Ipump']/F)*a>=-1e-20,'negative measured pump entropy production')
            require(abs(math.log(f/b)-a/(R*p['temperature_k']))<1e-9,'directional detailed balance')
    else:
        sat=lambda n,half,vol:n/(n+half*vol)
        vi,vo=p['inside_volume_m3'],p['outside_volume_m3']
        rate=p['pump_max']*sat(row['Na_i'],p['na_half'],vi)**3*sat(row['K_o'],p['k_half'],vo)**2
        rate*=sat(row['ATP'],p['atp_half'],vi)*sat(row['water'],p['water_half'],vi)
        require(math.isclose(row['Ipump']/F,rate,rel_tol=1e-10,abs_tol=1e-20),'legacy pump changed')
    for key,expected in (
        ('INa',(p['gNa']*row['m']**3*row['h']+c['gNa_background'])*(vm-row['ENa'])),
        ('IK',(p['gK']*row['n']**4+c['gK_background'])*(vm-row['EK'])),
        ('ICl',p['gCl']*(vm-row['ECl'])),
    ):
        require(math.isclose(row[key],expected,rel_tol=1e-10,abs_tol=1e-12),'background/HH current mismatch: '+key)


def primary_status(components,converged):
    if not converged: return 'unverified_convergence'
    if any(v is False for v in components.values()): return 'not_supported'
    if any(v is None for v in components.values()): return 'indeterminate'
    return 'supported'


def check_reference(name,x,p,c):
    fixed=dict(inside_volume_m3=1e-15,outside_volume_m3=1e-15,area_m2=1e-9,
               temperature_k=279.45,gNa=1200.,gK=360.,gCl=3.)
    require(all(p[k]==v for k,v in fixed.items()),'unregistered geometry/HH/temperature')
    require(abs(x['voltage_v']+.065)<1e-12,'unregistered initial voltage')
    low=name.startswith(('legacy_','thermo_low_'))
    expected=dict(ATP=(.02 if low else .8)*1e-15,ADP=(2. if low else 1.22)*1e-15,
                  Pi=(5. if low else 4.22)*1e-15,Na_i=50e-15,K_i=400e-15,
                  water=55000e-15,protons=1e-19,Cl_i=40e-15,glucose=1e-15,
                  O2=0. if name.startswith('basal_no_oxygen_') else .2e-15)
    require(all(math.isclose(x[k],v,rel_tol=1e-12,abs_tol=1e-28) for k,v in expected.items()),
            'unregistered initial resource/ion pool')
    basal=name.startswith('basal_')
    require(abs(x['ECl']-(-.065 if basal else -.0543))<1e-12,'wrong chloride reference')
    if not basal:
        require(c['capacity']==1e-6 and c['gNa_background']==c['gK_background']==0,
                'unbalanced/legacy pump configuration changed')


def validate(root,legacy_root=None):
    metadata,traces=chemical_validation(root,diagnosis='basal_pump')
    params={r['scenario']:{k:float(v) for k,v in r.items() if k!='scenario'} for r in metadata}
    def records(path):
        with path.open(encoding='utf-8',newline='') as stream: return list(csv.DictReader(stream))
    pump_rows=records(root/'pump.csv'); summary_rows=records(root/'activity.csv')
    require(len(pump_rows)==len(summary_rows)==len(traces),'missing pump metadata')
    configs={r['scenario']:{k:float(v) for k,v in r.items() if k!='scenario'} for r in pump_rows}
    summary={r['scenario']:r for r in summary_rows}
    require(set(configs)==set(summary)==set(traces),'incorrect pump scenario coverage')
    report=dict(scope='conditional model verification; not measured neuronal calibration',pairs={})
    for name,rows in traces.items():
        p,c=params[name],configs[name]
        check_reference(name,rows[0],p,c)
        require(all(math.isfinite(v) for v in c.values()) and c['capacity']>=0,'invalid conditional parameters')
        require(c['enabled']==(0 if name.startswith('legacy_') else 1),'wrong pump mode')
        require(c['g0']==-30500 and c['h_ref']==1e-4 and c['na_scale']==10
                and c['k_scale']==2 and c['atp_scale']==.001,'unregistered kinetic constants')
        require(c['gNa_background']>=0 and c['gK_background']==0,'invalid passive background')
        check_protocol(name,p,rows); check_summary(summary[name],rows)
        amplitude=.2 if '_train' in name else 0.
        require(float(summary[name]['amplitude_a_m2'])==amplitude,'wrong stimulus amplitude')
        for i,row in enumerate(rows):
            check_electrode(row,i,p,amplitude);check_ledgers(rows[0],row);check_pump(row,p,c)
        if name.startswith('basal_'):
            x=rows[0]
            require(abs(x['INa']+3*x['Ipump'])<1e-11 and abs(x['IK']-2*x['Ipump'])<1e-11
                    and abs(x['ICl'])<1e-11,'basal species closure failed')
        if name.startswith('basal_no_oxygen'):
            require(all(r['O2']==r['NR']==r['FR']==r['Qox']==r['synth_ATP']==0 for r in rows),'oxygen bypass')
    # Lock the joint intervention, not just equality inside each train/rest pair.
    reference=traces['legacy_rest'][0]
    reference_parameters={k:v for k,v in params['legacy_rest'].items() if k not in ('dt_s','steps','sample_every')}
    inventory_keys=tuple(SPECIES)+('Na_i','Na_o','K_i','K_o','Cl_i','Cl_o')
    for name,rows in traces.items():
        require({k:v for k,v in params[name].items() if k not in ('dt_s','steps','sample_every')}==reference_parameters,
                'cross-condition kinetic parameters differ')
        allowed={'ATP','ADP','Pi'} if not name.startswith(('legacy_','thermo_low_')) else set()
        if name.startswith('basal_'): allowed.add('Cl_o')
        if name.startswith('basal_no_oxygen_'): allowed.add('O2')
        require(all(rows[0][k]==reference[k] for k in inventory_keys if k not in allowed),
                'cross-condition initial inventory changed')
        if name.startswith('basal_'):
            require(configs[name]==configs['basal_healthy_rest'],'basal capacity or backgrounds differ across arms')
            require(rows[0]['Cl_o']==traces['basal_healthy_rest'][0]['Cl_o'],'basal chloride state differs across arms')
    for condition in CONDITIONS:
        for suffix in (('','_half') if condition=='basal_healthy' else ('',)):
            tn,rn=(f'{condition}_{m}{suffix}' for m in ('train','rest'))
            train,rest=traces[tn],traces[rn]
            check_pair(train,rest,params[tn],params[rn])
            require(configs[tn]==configs[rn],'paired pump parameters differ')
            pair=dict(metrics={},rest_drift_mol={},matched_ledgers_mol={})
            for key in ('Na_i','K_o','ATP','ENa','EK','voltage_v'):
                stop,end=paired_changes(train,rest,key)
                frac,crossed=recovery(stop,end,1e-24 if key in ('Na_i','K_o','ATP') else 1e-9)
                pair['metrics'][key]=dict(stop=stop,end=end,fraction=frac,crossed=crossed)
            for key in ('Na_i','K_o'):
                pair['rest_drift_mol'][key]=max(abs(r[key]-rest[0][key]) for r in rest)
            for key in ('food_ATP','G','T','synth_ATP','ANT','cycles'):
                stop,end=paired_changes(train,rest,key)
                pair['matched_ledgers_mol'][key]=dict(stop=stop,end=end,after_stop=end-stop)
            pair['final']={k:train[-1][k] for k in ('ATP','ADP','Pi','cycles','synth_ATP','O2','glucose')}
            pair['spikes_train']=int(summary[tn]['spikes']); pair['spikes_rest']=int(summary[rn]['spikes'])
            report['pairs'][condition+suffix]=pair
            print(condition+suffix, 'drift=',pair['rest_drift_mol'],'recovery=',
                  {k:pair['metrics'][k]['fraction'] for k in ('Na_i','K_o')},'ATP=',pair['final']['ATP'])
    report['convergence']={}
    for m in ('rest','train'):
        report['convergence'][m]=convergence_metrics(traces[f'basal_healthy_{m}'],traces[f'basal_healthy_{m}_half'],
            tuple(SPECIES)+('Na_i','Na_o','K_i','K_o','Cl_i','Cl_o'))
    a,b=report['pairs']['basal_healthy'],report['pairs']['healthy_unbalanced']
    report['primary_components']={}
    for k in ('Na_i','K_o'):
        report['primary_components']['less_drift_'+k]=a['rest_drift_mol'][k]<b['rest_drift_mol'][k]
        ra,rb=a['metrics'][k]['fraction'],b['metrics'][k]['fraction']
        report['primary_components']['better_recovery_'+k]=None if ra is None or rb is None else ra>rb
    report['converged']=all(c['passed'] for c in report['convergence'].values())
    report['primary_status']=primary_status(report['primary_components'],report['converged'])
    report['primary_supported']=report['primary_status']=='supported'
    report['chloride_initial_mM']={c:traces[c+'_rest'][0]['Cl_o']/params[c+'_rest']['outside_volume_m3']
                                  for c in ('healthy_unbalanced','basal_healthy')}
    report['configs']=configs
    if legacy_root is not None:
        for m in ('rest','train'):
            require((root/f'legacy_{m}.csv').read_bytes()==(legacy_root/f'reference_{m}.csv').read_bytes(),
                    'legacy trajectory regression')
        report['legacy_csv_identical']=True
    (root/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('PRIMARY:',report['primary_supported'],report['primary_components'])
    print('CONVERGENCE:',report['convergence'])
    require(report['converged'],'convergence failed; evidence saved in analysis.json')
    return report


if __name__=='__main__':
    validate(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else None)
