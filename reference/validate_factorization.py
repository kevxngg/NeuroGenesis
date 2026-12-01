"""Frozen v0.21 contrasts; explicit constitutive intervention after common warmup."""
import csv,json,math
from pathlib import Path
import sys
from validate_coupled import F,require
import validate_shuttle_enzymes as chemical
from validate_supply import records,check_supply,expected_conductances,common_convergence,summarize,sample_at,POOL_KEYS
from validate_activity import check_pair,check_electrode
from validate_basal_pump import check_pump
from validate_outer_membrane import check_frozen_fixture,check_transport,check_boundary_integral,expected_outer
from validate_synthase import matrix_state,real_affinity,DERIVED_RATES,thermodynamic_audit
from synthase_controls import control_rates,direct_gate_bound
CONDITIONS={'fixed_after_warmup':3,'mass_action':0,'proton_saturated':1,'real_gate':2}
def effective_mode(mode,time):
    require(mode in (0,1,2,3),'unknown control')
    return 0 if time<.05-1e-9 else mode
def contrast(left,right,converged):
    values=[v for a in (left,right) for v in (a['coarse'],a['fine'])]
    require(all(v is None or math.isfinite(v) and v>=0 for v in values),'invalid ATP endpoint')
    d=None if left['fine'] is None or right['fine'] is None else left['fine']-right['fine']
    coarse=None if left['coarse'] is None or right['coarse'] is None else left['coarse']-right['coarse']
    e=None if any(v is None for v in values) else max(1e-24,2*(abs(left['fine']-left['coarse'])+abs(right['fine']-right['coarse'])))
    status=('unverified_convergence' if not converged else 'indeterminate_incomplete' if not left['complete'] or not right['complete'] or e is None
            else 'supported' if d>e else 'not_supported' if d< -e else 'indeterminate_resolution')
    return dict(difference_mol=d,coarse_difference_mol=coarse,resolution_mol=e,status=status)

def trace_diagnostics(rows,p):
    end=sample_at(rows,10)
    if end is None:return None
    v,vc=p['matrix_volume'],p['inside_volume_m3'];hi,hm,pmf=matrix_state(end,p)
    a=real_affinity(end,p)
    return dict(ATP_c_mM=end['ATP']/vc,ATP_m_mM=end['matrix_ATP']/v,
        ADP_m_mM=end['matrix_ADP']/v,Pi_m_mM=end['matrix_Pi']/v,
        ATP_retention=end['ATP']/max(r['ATP'] for r in rows) if max(r['ATP'] for r in rows)>0 else None,
        pH_i=-math.log10(hi/1000),pH_m=-math.log10(hm/1000),pH_c=-math.log10(end['protons']/vc/1000),
        psi_v=end['psi'],pmf_v=pmf,affinity_kj_mol=None if a is None else a/1000,
        NAD_c_mM=end['NAD_c']/vc,NADH_c_mM=end['NADH_c']/vc,
        NAD_m_mM=end['NAD_m']/v,NADH_m_mM=end['NADH_m']/v,nad_drive=end['nad_drive'],
        net_synthase_ATP_mol=end['synth_ATP'],net_pump_ATP_mol=end['cycles'],
        O2_consumed_mol=rows[0]['O2']+end['O2_import']-end['O2'],food_ATP_mol=end['food_ATP'],
        signed_ionic_drift_mM={k:(end[k]-rows[0][k])/p['inside_volume_m3' if k=='Na_i' else 'outside_volume_m3'] for k in ('Na_i','K_o')})

def validate(root,smoke=False):
    chemical.DETAILED_BALANCE.update(checked=0,skipped=0)
    metadata,traces=chemical.validate(root,diagnosis='factorization')
    params={r['scenario']:{k:float(v) for k,v in r.items() if k!='scenario'} for r in metadata}
    def table(name,numeric=True):
        rows=records(root/name)
        require(len(rows)==len({r['scenario'] for r in rows}),'duplicate '+name)
        return {r['scenario']:({k:float(v) for k,v in r.items() if k!='scenario'} if numeric else r) for r in rows}
    pumps,supplies,outer,synth,controls=(table(f) for f in ('pump.csv','supply.csv','outer.csv','synthase.csv','factorization.csv'))
    summary=table('activity.csv',False)
    require(all(set(t)==set(traces) for t in (pumps,supplies,outer,synth,controls,summary)),'incomplete metadata')
    names={f'{c}_{m}{x}':c for c in CONDITIONS for m in ('rest','train') for x in ('','_half')}
    quadrature={};max_gate_bound=0.0;terminal_unresolved=[]
    for name,rows in traces.items():
        c=names[name];kind=CONDITIONS[c];p=params[name];s=supplies[name];control=controls[name]
        scale=2 if name.endswith('_half') else 1
        require(p['dt_s']==2.5e-6/scale and p['sample_every']==400*scale,'timestep/cadence')
        if not smoke:require(p['steps']==4000000*scale,'unregistered duration')
        require(all(abs(r['time_s']-i*.001)<1e-7 for i,r in enumerate(rows)),'sample grid')
        require(control==dict(kinetics=float(kind),switch_s=.05,proton_half=1e-6,gate_resolution_limit=.05),'unregistered control')
        require(p['synthase_kinetics']==kind and p['synthase_proton_half']==1e-6,'selector disagrees')
        require(p['synthase_reversible']==1 and p['synthase_g0']==-30500 and p['synthase_href']==1e-4
            and p['synthase_kd']==p['synthase_kp']==p['synthase_kt']==.1 and p['synthase_kh']==1e-4,'changed synthase chemistry/scales')
        require(p['synthase_max']==5e-15 and math.isclose(p['h_per_atp'],8/3,rel_tol=1e-15) and p['atp_load']==50000,'capacity/stoichiometry/load')
        y=synth[name]
        require(y==dict(reversible=1,g0=-30500,h_ref=1e-4,adp_scale=.1,pi_scale=.1,atp_scale=.1,h_scale=1e-4,h_per_atp=p['h_per_atp'],capacity=5e-15),'thermodynamic sidecar')
        require(p['nad_energy']==220000 and p['fad_energy']==140000,'respiration changed')
        gh,gk=expected_outer(p);gg,go=expected_conductances(p['area_m2'],p['temperature_k'])
        require(math.isclose(outer[name]['gH'],gh,rel_tol=1e-12) and math.isclose(outer[name]['gK'],gk,rel_tol=1e-12),'outer G changed')
        require(math.isclose(outer[name]['initial_K'],4e-14,rel_tol=1e-12),'IMS K changed')
        require(s['enabled']==1 and s['glc_boundary']==1 and s['o2_boundary']==.2 and math.isclose(s['glc_conductance'],gg,rel_tol=1e-12) and math.isclose(s['o2_conductance'],go,rel_tol=1e-12),'substrate boundary changed')
        check_frozen_fixture(p,pumps[name],rows[0]);check_transport(name,rows,p,outer[name])
        check_supply(name,rows,p,s,check_integral=False);quadrature[name]=check_boundary_integral(name,rows)
        sm=summary[name];amp=.2 if '_train' in name else 0
        for key,v in (('dt_s',p['dt_s']),('steps',p['steps']),('pulse_start_s',.1),('pulse_width_s',.001),('pulse_period_s',.05),('pulse_count',5),('amplitude_a_m2',amp)):
            require(float(sm[key])==v,'protocol '+key)
        completed=int(sm['completed_steps'])
        require(0<=completed<=p['steps'] and (sm['failure']=='none')==(completed==p['steps']),'invalid completion')
        for i,row in enumerate(rows):
            check_electrode(row,i,p,amp);check_pump(row,p,dict(pumps[name],enabled=1))
            if effective_mode(kind,row['time_s'])==2:
                hi,hm,pmf=matrix_state(row,p)
                rate_bound=direct_gate_bound(row,p,hi,hm,pmf)
                resolved=math.isfinite(rate_bound) and rate_bound*p['dt_s']<=.05*(1+1e-10)
                if i*int(p['sample_every'])<completed:
                    require(resolved,'unresolved sampled state was advanced')
                elif not resolved:
                    terminal_unresolved.append(dict(scenario=name,time_s=row['time_s'],bound_s_inv=rate_bound if math.isfinite(rate_bound) else None))
                if math.isfinite(rate_bound):max_gate_bound=max(max_gate_bound,rate_bound)
    anchor='mass_action_rest';ignored={'dt_s','steps','sample_every','synthase_kinetics'}
    for name,rows in traces.items():
        require({k:v for k,v in params[name].items() if k not in ignored}=={k:v for k,v in params[anchor].items() if k not in ignored},'shared parameters drifted')
        require(rows[0]==traces[anchor][0] and pumps[name]==pumps[anchor] and outer[name]==outer[anchor],'initial fixture changed')
        scale_suffix='_half' if name.endswith('_half') else ''
        counterpart=traces['mass_action_rest'+scale_suffix]
        common=min(50,len(rows),len(counterpart))
        require(rows[:common]==counterpart[:common],'warmup not common')
        a,b=sample_at(rows,.05),sample_at(counterpart,.05)
        if a is not None and b is not None:
            require({k:v for k,v in a.items() if k not in DERIVED_RATES}=={k:v for k,v in b.items() if k not in DERIVED_RATES},'switch reset state/history')
    report=dict(scope='conditional constitutive interventions, not biological validation',smoke=smoke,pairs={},boundary_quadrature=quadrature,max_sampled_gate_bound_s_inv=max_gate_bound,terminal_unresolved_samples=terminal_unresolved)
    for c in CONDITIONS:
        for x in ('','_half'):
            rn,tn=c+'_rest'+x,c+'_train'+x
            check_pair(traces[tn],traces[rn],params[tn],params[rn])
            require(controls[tn]==controls[rn] and supplies[tn]==supplies[rn],'paired control mismatch')
            pair=summarize(traces[tn],traces[rn],{n:summary[n]['failure']=='none' for n in (tn,rn)})
            pair['failure']={n:summary[n]['failure'] for n in (tn,rn)}
            pair['spikes']={n:int(summary[n]['spikes']) for n in (tn,rn)}
            pair['final_diagnostics']={m:trace_diagnostics(traces[n],params[n]) for m,n in (('rest',rn),('train',tn))}
            pair['fixed_thermodynamic_audit']={m:thermodynamic_audit([r for r in traces[n] if r['time_s']>=.05-1e-9],params[n]) for m,n in (('rest',rn),('train',tn))} if c=='fixed_after_warmup' else None
            report['pairs'][c+x]=pair
    report['convergence']={c:{m:common_convergence(traces[f'{c}_{m}'],traces[f'{c}_{m}_half'],POOL_KEYS+('ims_K',)) for m in ('rest','train')} for c in CONDITIONS}
    cv={c:all(v['passed'] for v in modes.values()) for c,modes in report['convergence'].items()}
    report['converged']=all(cv.values())
    report['full_completion']={n:summary[n]['failure']=='none' and sample_at(rows,10) is not None for n,rows in traces.items()}
    def endpoints(c):
        a,b=report['pairs'][c]['rest_atp']['end'],report['pairs'][c+'_half']['rest_atp']['end']
        return dict(coarse=a,fine=b,complete=all(report['full_completion'][f'{c}_{m}{x}'] for m in ('rest','train') for x in ('','_half')))
    report['contrasts']=dict(E=contrast(endpoints('fixed_after_warmup'),endpoints('real_gate'),cv['fixed_after_warmup'] and cv['real_gate']),
                              K=contrast(endpoints('proton_saturated'),endpoints('mass_action'),cv['proton_saturated'] and cv['mass_action']))
    common={}
    for mode in ('rest','train'):
        for suffix in ('','_half'):
            name='mass_action_'+mode+suffix;p=params[name]
            rows=[r for r in traces[name] if r['time_s']>=.05-1e-9]
            totals={k:0.0 for k in CONDITIONS};previous=None;count_different=defined=0
            for row in rows:
                hi,hm,pmf=matrix_state(row,p);rates={}
                for c,k in CONDITIONS.items():
                    rates[c]=(chemical.reversible_synthase_rate(row,p,hi,hm,row['psi']) if k==0 else control_rates(row,dict(p,synthase_kinetics=k),hi,hm,pmf))
                    rates[c]=rates[c][0]-rates[c][1]
                count_different+=not math.isclose(rates['fixed_after_warmup'],rates['real_gate'],rel_tol=1e-9,abs_tol=1e-30)
                defined+=real_affinity(row,p) is not None
                if previous:
                    a,old=previous;dt=row['time_s']-a['time_s']
                    for c in totals:totals[c]+=.5*dt*(old[c]+rates[c])
                previous=(row,rates)
            duration=0 if len(rows)<2 else rows[-1]['time_s']-rows[0]['time_s']
            common[name]=dict(samples=len(rows),duration_s=duration,integral_rates_mol=totals,mean_rate_mol_s={c:None if not duration else v/duration for c,v in totals.items()},different_F_G_samples=count_different,different_F_G_fraction=None if not rows else count_different/len(rows),defined_affinity_samples=defined,undefined_affinity_samples=len(rows)-defined)
    report['common_state_rates']=common
    report['detailed_balance_rows']=dict(chemical.DETAILED_BALANCE)
    (root/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('CONTRASTS:',report['contrasts']);print('CONVERGENCE:',report['convergence'])
    for c,pair in report['pairs'].items():print(c,'ATP=',pair['rest_atp'],'f10=',pair['f10'],'diagnostics=',pair['final_diagnostics'],'failure=',pair['failure'])
    require(report['converged'],'numerical convergence failed; analysis preserved')
    return report
if __name__=='__main__':validate(Path(sys.argv[1]),smoke='--smoke' in sys.argv[2:])
