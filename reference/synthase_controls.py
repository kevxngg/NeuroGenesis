"""Algebraic independent constitutive controls; never calls Rust code."""
import math
from validate_coupled import F,require
from constants import R
def chemistry(row,p,hi,hm,pmf):
    v=p['matrix_volume']
    t,d,pi,w=(row[k]/v for k in ('matrix_ATP','matrix_ADP','matrix_Pi','matrix_water'))
    require(hi>0 and hm>0,'kinetic controls require positive H')
    a=None if min(t,d,pi,w)==0 else (p['synthase_g0']+R*p['temperature_k']*math.log((d*pi/(1000*t))*(hm/p['synthase_href'])/(w/55000))+p['h_per_atp']*F*pmf)
    return t,d,pi,w,a
def control_rates(row,p,hi,hm,pmf):
    mode=p['synthase_kinetics']
    require(mode in (1,2,3),'unknown kinetic control')
    t,d,pi,w,a=chemistry(row,p,hi,hm,pmf)
    rt=R*p['temperature_k'];kh=p['synthase_proton_half'];cap=p['synthase_max']
    sh,si=hm/(hm+kh),hi/(hi+kh)
    if mode==1:
        s=(d/p['synthase_kd'])*(pi/p['synthase_kp'])*sh*si
        product=(t/p['synthase_kt'])*(w/55000)
        l=(p['synthase_g0']/rt-math.log(1000)+math.log(p['synthase_kd'])+math.log(p['synthase_kp'])
           -math.log(p['synthase_kt'])+math.log(p['synthase_kh']/p['synthase_href'])
           +p['h_per_atp']*F*row['psi']/rt+math.log(hm/p['synthase_kh'])
           +p['h_per_atp']*math.log(hi/hm)-math.log(sh)-math.log(si))
        sigmoid=lambda x:1/(1+math.exp(-x)) if x>=0 else math.exp(x)/(1+math.exp(x))
        return cap*sigmoid(l)*s/(1+s+product),cap*sigmoid(-l)*product/(1+s+product)
    pref=cap*d/(d+.1)*pi/(pi+.1)*sh*si
    if pref==0:return 0.0,0.0
    force=p['h_per_atp']*F*pmf-p['atp_load'] if mode==3 else math.inf if t==0 or w==0 else a
    return (pref*-math.expm1(-force/rt) if force is not None and force>0 else 0.0),0.0

def direct_gate_bound(row,p,hi,hm,pmf):
    """Local scalar derivative upper bound, independently expressed in Python."""
    if p['synthase_max']==0:return 0.0
    t,d,pi,w,a=chemistry(row,p,hi,hm,pmf)
    if d==0 or pi==0:return 0.0
    if a is None:return math.inf
    if a<0:return 0.0
    v,vi=p['matrix_volume'],p['ims_volume'];n=p['h_per_atp'];kh=p['synthase_proton_half']
    bm=1/(1+(p['matrix_buffer']/v)*p['matrix_kd']/(hm+p['matrix_kd'])**2)
    bi=1/(1+(p['ims_buffer']/vi)*p['ims_kd']/(hi+p['ims_kd'])**2)
    pref=p['synthase_max']*d/(d+.1)*pi/(pi+.1)*hm/(hm+kh)*hi/(hi+kh)
    b=1/row['matrix_ADP']+1/row['matrix_Pi']+1/row['matrix_ATP']+1/row['matrix_water']+(n-1)**2*bm/row['matrix_H']+n*n*bi/row['ims_H']+n*n*F*F/(R*p['temperature_k']*p['mito_capacitance'])
    dl=.1/(d*(d+.1)*v)+.1/(pi*(pi+.1)*v)+abs(n-1)*bm*kh/(hm*(hm+kh)*v)+n*bi*kh/(hi*(hi+kh)*vi)
    e=math.exp(-a/(R*p['temperature_k']))
    return pref*(dl*(1-e)+e*b)
