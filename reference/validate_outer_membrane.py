"""Independent passive H/K checks and frozen v0.19 decision rules."""
import json
import math
from pathlib import Path
import sys
from validate_coupled import require
from validate_shuttle_enzymes import validate as chemistry
from validate_supply import (records, check_supply, expected_conductances,
                             common_convergence, primary_status, summarize, sample_at)
from validate_activity import check_pair, check_electrode
from validate_basal_pump import check_pump
from validate_supply import POOL_KEYS

CONDITIONS=('blocked','open','low','high','no_o2')


def check_initial_state(a,b):
    # State and extents agree; initial rates can differ with boundary/transport.
    derived={'glc_import_rate','O2_import_rate','outer_H_rate','outer_phi'}
    require({k:v for k,v in a.items() if k not in derived}==
            {k:v for k,v in b.items() if k not in derived},'intervention changed initial state')


def check_frozen_fixture(p,pump,first):
    frozen=json.loads(Path(__file__).with_name('outer_membrane_v018_fixture.json').read_text(encoding='utf-8'))
    for key,value in frozen['parameters'].items():
        if key not in ('steps','sample_every','dt_s'):
            require(math.isclose(p[key],value,rel_tol=1e-12,abs_tol=0),f'changed v0.18 fixture: {key}')
    for key,value in frozen['pump'].items():
        require(math.isclose(pump[key],value,rel_tol=1e-12,abs_tol=0),f'changed v0.18 pump: {key}')
    for key,value in frozen['initial_state'].items():
        require(key in first and (first[key]==0 if value==0 else math.isclose(first[key],value,rel_tol=1e-12,abs_tol=1e-35)),f'changed initial inventory/state: {key}')
    for key,c in (('ATP',.8),('ADP',1.22),('Pi',4.22),('Na_i',50),('K_i',400),('glucose',1),('O2',.2),('protons',1e-4)):
        require(math.isclose(first[key]/p['inside_volume_m3'],c,rel_tol=1e-12),f'changed initial {key}')
    require(first['lactate']==0 and p['ldh_max']==0,'LDH enabled')
    require(abs(first['INa']+3*first['Ipump'])<1e-11 and abs(first['IK']-2*first['Ipump'])<1e-11 and abs(first['ICl'])<1e-11,'basal currents not balanced')


def passive_rate(hc,hi,kc,ki,gh,gk):
    # Independent logarithmic-mean Nernst--Planck reduction, ordinary precision.
    require(all(math.isfinite(x) and x>0 for x in (hc,hi,kc,ki)), 'invalid outer concentrations')
    require(all(math.isfinite(x) and x>=0 for x in (gh,gk)), 'invalid outer conductances')
    xh,xk=math.log(hc/hi),math.log(kc/ki)
    mean=lambda a,b,x:a if a==b else (a-b)/x
    lh,lk=gh*mean(hc,hi,xh),gk*mean(kc,ki,xk)
    if lh+lk==0:
        return 0.0,0.0
    phi=-(lh*xh+lk*xk)/(lh+lk)
    return lh*lk/(lh+lk)*(xh-xk),phi


def expected_outer(p):
    volume=p['matrix_volume']+p['ims_volume']
    area=4*math.pi*(3*volume/(4*math.pi))**(2/3)
    pores=area*5000e12
    scale=.6*(p['temperature_k']/298.15)*(.8900/1.463)
    geometric=pores*math.pi*1e-18/5e-9
    return 9.3e-9*scale*geometric,1.95e-9*scale*geometric


def check_transport(name,rows,p,c):
    total=max(abs(r['outer_H']) for r in rows)
    integral=0.0
    for index,r in enumerate(rows):
        hc,hi=r['protons']/p['inside_volume_m3'],r['ims_H']/p['ims_volume']
        kc,ki=r['K_i']/p['inside_volume_m3'],r['ims_K']/p['ims_volume']
        j,phi=passive_rate(hc,hi,kc,ki,c['gH'],c['gK'])
        tolerance=1e-10*max(c['gH']*hc,c['gH']*hi,abs(j))+1e-35
        require(abs(r['outer_H_rate']-j)<=tolerance,f'{name}: passive H rate')
        require(abs(r['outer_phi']-phi)<1e-12,f'{name}: eliminated H/K potential')
        affinity=math.log(hc/hi)-math.log(kc/ki)
        require(r['outer_H_rate']*affinity>=-1e-30,f'{name}: negative dissipation')
        # Recompute K flux from its own electrochemical force, independently.
        xk=math.log(kc/ki)
        lm=kc if kc==ki else (kc-ki)/xk
        jk=c['gK']*lm*(xk+r['outer_phi'])
        require(abs(jk+r['outer_H_rate'])<tolerance+1e-25,f'{name}: nonzero outer current')
        require(math.isclose(r['ims_K'],c['initial_K']-r['outer_H'],rel_tol=1e-12,abs_tol=1e-28),f'{name}: finite K donor')
        require(math.isclose(r['K_i']-rows[0]['K_i'],-r['K_out']+2*r['cycles']+r['outer_H'],rel_tol=1e-9,abs_tol=1e-27),f'{name}: cytosolic K routing')
        if index:
            a=rows[index-1]
            integral+=.5*(a['outer_H_rate']+r['outer_H_rate'])*(r['time_s']-a['time_s'])
            require(abs(r['outer_H']-integral)<=.01*abs(integral)+1e-4*total+1e-30,f'{name}: outer extent integral')


def evaluate(pairs):
    a,b=pairs['open']['rest_atp'],pairs['blocked']['rest_atp']
    result=dict(P1_atp_sustained=None if a['end'] is None else a['end']>=.5*a['max'],
                P1_above_blocked=None if a['end'] is None or b['end'] is None else a['end']>b['end'])
    for key in ('Na_i','K_o'):
        d=pairs['open']['delta'][key]
        result['P2_recovery_'+key]=(None if d[.35] is None else False if abs(d[.35])<=1e-24
                                     else None if d[10.0] is None else abs(d[10.0])<abs(d[.35]))
    return result


def classify(components,converged,refinement_complete):
    status=primary_status(components,converged)
    return 'indeterminate' if status=='supported' and not refinement_complete else status


def check_boundary_integral(name,rows):
    """Cumulative trapezoids with endpoint-variation resolution allowance.

    Monotone-within-bin quadrature error <= dt*abs(rate_b-rate_a)/2.
    This diagnoses CSV resolution, not hidden sub-bin oscillations; exact RK
    state/stoichiometric ledgers and pointwise Fick checks remain independent.
    Unlike a whole-trace floor, the allowance works for a rejected prefix.
    """
    bounds={}
    for key,rate in (('glc_import','glc_import_rate'),('O2_import','O2_import_rate')):
        integral=variation=0.0
        total=max(abs(r[key]-rows[0][key]) for r in rows)
        for a,b in zip(rows,rows[1:]):
            dt=b['time_s']-a['time_s']
            integral+=.5*dt*(a[rate]+b[rate])
            variation+=.5*dt*abs(b[rate]-a[rate])
            tolerance=variation+.01*abs(integral)+1e-4*total+1e-30
            require(abs(b[key]-rows[0][key]-integral)<=tolerance,f'{name}: {key} integral outside sampling allowance')
        bounds[key]=dict(trapezoid_mol=integral,endpoint_variation_mol=variation,
                         extent_mol=rows[-1][key]-rows[0][key])
    return bounds


def validate(root):
    metadata,traces=chemistry(root,diagnosis='outer_membrane')
    params={m['scenario']:{k:float(v) for k,v in m.items() if k!='scenario'} for m in metadata}
    def table(file):
        rows=records(root/file)
        require(len(rows)==len({r['scenario'] for r in rows}),'duplicate scenario in '+file)
        return {r['scenario']:{k:float(v) for k,v in r.items() if k!='scenario'} for r in rows}
    pumps,supplies,outer=table('pump.csv'),table('supply.csv'),table('outer.csv')
    summary_rows=records(root/'activity.csv')
    summary={r['scenario']:r for r in summary_rows}
    require(len(summary)==len(summary_rows),'duplicate activity scenario')
    require(set(pumps)==set(supplies)==set(outer)==set(summary)==set(traces),'incomplete study files')
    quadrature={}
    for name,rows in traces.items():
        p,c,s=params[name],outer[name],supplies[name]
        scale=2 if name.endswith('_half') else 1
        require(p['steps']==4000000*scale and p['sample_every']==400*scale and p['dt_s']==2.5e-6/scale,'unregistered protocol')
        require(all(abs(r['time_s']-i*.001)<1e-7 for i,r in enumerate(rows)),'sample grid')
        amp=.2 if '_train' in name else 0.0
        require(float(summary[name]['amplitude_a_m2'])==amp,'wrong stimulus')
        for key,value in (('dt_s',p['dt_s']),('steps',p['steps']),('pulse_start_s',.1),('pulse_width_s',.001),('pulse_period_s',.05),('pulse_count',5)):
            require(float(summary[name][key])==value,'wrong pulse metadata: '+key)
        require(int(summary[name]['completed_steps'])<=p['steps'],'invalid completion')
        require((summary[name]['failure']=='none')==(int(summary[name]['completed_steps'])==p['steps']),'failure/completion mismatch')
        gh,gk=expected_outer(p)
        factor=0.0 if name.startswith('blocked_') else .1 if name.startswith('low_') else 10.0 if name.startswith('high_') else 1.0
        require(math.isclose(c['gH'],gh*factor,rel_tol=1e-12) and math.isclose(c['gK'],gk*factor,rel_tol=1e-12),'unregistered outer parameters')
        require(math.isclose(c['initial_K'],rows[0]['K_i']/p['inside_volume_m3']*p['ims_volume'],rel_tol=1e-12),'initial K reserve')
        require(s['enabled']==1 and s['glc_boundary']==1 and s['o2_boundary']==(0 if name.startswith('no_o2_') else .2),'substrate boundary')
        gg,go=expected_conductances(p['area_m2'],p['temperature_k'])
        require(math.isclose(s['glc_conductance'],gg,rel_tol=1e-12) and math.isclose(s['o2_conductance'],go,rel_tol=1e-12),'substrate conductance')
        check_supply(name,rows,p,s,check_integral=False)
        quadrature[name]=check_boundary_integral(name,rows)
        check_transport(name,rows,p,c)
        for i,row in enumerate(rows):
            check_electrode(row,i,p,amp)
            check_pump(row,p,dict(pumps[name],enabled=1))
        initial=rows[0]
        check_frozen_fixture(p,pumps[name],initial)
        require(abs(initial['ECl']-initial['voltage_v'])<1e-12,'chloride closure')
        require((initial['Na_o']+initial['K_o']-initial['Cl_o'])/p['outside_volume_m3']>0,'unphysical extracellular chloride closure')
    anchor='open_rest'
    for name,rows in traces.items():
        check_initial_state(rows[0],traces[anchor][0])
        require(pumps[name]==pumps[anchor],'intervention changed pump')
        # Kinetic metadata differs only in integration resolution and labels.
        require({k:v for k,v in params[name].items() if k not in ('dt_s','steps','sample_every')}=={k:v for k,v in params[anchor].items() if k not in ('dt_s','steps','sample_every')},'intervention changed kinetics')
    report=dict(scope='conditional model verification; not biological validation',pairs={},boundary_quadrature=quadrature)
    for condition in CONDITIONS:
        for suffix in (('','_half') if condition=='open' else ('',)):
            tn,rn=f'{condition}_train{suffix}',f'{condition}_rest{suffix}'
            check_pair(traces[tn],traces[rn],params[tn],params[rn])
            require(outer[tn]==outer[rn] and supplies[tn]==supplies[rn],'paired transport differs')
            pair=summarize(traces[tn],traces[rn],{n:summary[n]['failure']=='none' for n in (tn,rn)})
            pair['failure']={n:summary[n]['failure'] for n in (tn,rn)}
            pair['spikes']={n:int(summary[n]['spikes']) for n in (tn,rn)}
            end=sample_at(traces[rn],10.0)
            p=params[rn]
            pair['final_diagnostics']=None if end is None else dict(
                pH_c=-math.log10(end['protons']/p['inside_volume_m3']/1000),
                pH_i=-math.log10(end['ims_H']/p['ims_volume']/1000),
                pH_m=-math.log10(end['matrix_H']/p['matrix_volume']/1000),
                matrix_Pi_mM=end['matrix_Pi']/p['matrix_volume'],psi_v=end['psi'],
                phi_v=end['outer_phi']*8.31446261815324*p['temperature_k']/96485.33212331002,
                NAD_c_mM=end['NAD_c']/p['inside_volume_m3'],outer_H_mol=end['outer_H'])
            tend=sample_at(traces[tn],10.0)
            pair['ATP_train_end_mM']=None if tend is None else tend['ATP']/p['inside_volume_m3']
            pair['net_pump_ATP_mol']=None if tend is None else tend['cycles']
            pair['ATP_production_mol']=None if tend is None else tend['food_ATP']
            pair['oxygen_consumed_mol']=None if tend is None else traces[tn][0]['O2']+tend['O2_import']-tend['O2']
            pair['PiC_rate_rest_end_mol_s']=None if end is None else end['PiC_rate']
            report['pairs'][condition+suffix]=pair
    report['convergence']={m:common_convergence(traces[f'open_{m}'],traces[f'open_{m}_half'],POOL_KEYS+('ims_K',)) for m in ('rest','train')}
    report['converged']=all(v['passed'] for v in report['convergence'].values())
    report['full_completion']={name:summary[name]['failure']=='none' for name in traces}
    report['f10_open_minus_blocked']={k:None if any(report['pairs'][c]['f10'][k] is None for c in ('open','blocked')) else report['pairs']['open']['f10'][k]-report['pairs']['blocked']['f10'][k] for k in ('Na_i','K_o')}
    report['primary_components']=evaluate(report['pairs'])
    refinement_complete=all(summary[f'open_{mode}{suffix}']['failure']=='none' for mode in ('rest','train') for suffix in ('','_half'))
    report['primary_status']=classify(report['primary_components'],report['converged'],refinement_complete)
    report['outer_parameters']=outer
    (root/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    for name,pair in report['pairs'].items():
        print(name,'ATP=',pair['rest_atp'],'f10=',pair['f10'],'diagnostics=',pair['final_diagnostics'])
    print('PRIMARY:',report['primary_status'],report['primary_components'])
    print('CONVERGENCE:',report['convergence'])
    require(report['converged'],'convergence failed; report preserved')
    return report

if __name__=='__main__':
    validate(Path(sys.argv[1]))
