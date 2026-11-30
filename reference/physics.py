"""Executable reference model, SI units; standard library only."""
from dataclasses import dataclass
from math import pi, sqrt, exp, cos, sin, isfinite
E = 1.602176634e-19
ME, MP, MN = 9.1093837139e-31, 1.67262192595e-27, 1.6749275e-27
K = 1/(4*pi*8.8541878188e-12)
HBAR = 6.62607015e-34/(2*pi)
C = 299792458
PARTICLES = {'proton': (MP,E), 'neutron': (MN,0.), 'electron': (ME,-E)}
A = HBAR**2/(ME*MP/(ME+MP)*K*E**2)
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def scale(a,s): return tuple(x*s for x in a)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
@dataclass(frozen=True)
class Body:
    kind: str
    x: tuple
    v: tuple = (0.,0.,0.)
    def __post_init__(self):
        if self.kind not in PARTICLES or len(self.x)!=3 or len(self.v)!=3 or not all(map(isfinite,(*self.x,*self.v))) or sqrt(dot(self.v,self.v))>=.01*C: raise ValueError('invalid or nonrelativistic-domain state')
    @property
    def mass(self): return PARTICLES[self.kind][0]
    @property
    def charge(self): return PARTICLES[self.kind][1]
def pair(a,b,cutoff=1e-12):
    if not isfinite(cutoff) or cutoff<=0: raise ValueError('invalid cutoff')
    d=sub(a.x,b.x); r=sqrt(dot(d,d)); q=a.charge*b.charge
    if q==0: return (0.,0.,0.),0.
    if not isfinite(r) or r<cutoff: raise ValueError('close encounter outside model domain')
    u=K*q/r; f=scale(d,u/r**2)
    if not all(map(isfinite,(*f,u))): raise ValueError('nonfinite interaction')
    return f,u
class World:
    def __init__(self,bodies,cutoff=1e-12):
        self.bodies=tuple(bodies); self.cutoff=cutoff; self.time=0.
        if not isfinite(cutoff) or cutoff<=0: raise ValueError('invalid cutoff')
        self.forces()
    def forces(self,bodies=None):
        b=self.bodies if bodies is None else bodies; f=[(0.,0.,0.) for _ in b]; u=0.
        for i in range(len(b)):
            for j in range(i+1,len(b)):
                p,v=pair(b[i],b[j],self.cutoff); f[i]=add(f[i],p); f[j]=sub(f[j],p); u+=v
        return f,u
    def energy(self): return self.forces()[1]+sum(.5*b.mass*dot(b.v,b.v) for b in self.bodies)
    def momentum(self): return tuple(sum(b.mass*b.v[i] for b in self.bodies) for i in range(3))
    def step(self,dt):
        if not isfinite(dt) or dt<=0 or not isfinite(self.time+dt) or self.time+dt<=self.time: raise ValueError('invalid timestep')
        f0,_=self.forces(); half=[]
        for b,f in zip(self.bodies,f0):
            v=add(b.v,scale(f,.5*dt/b.mass)); half.append(Body(b.kind,add(b.x,scale(v,dt)),v))
        f1,_=self.forces(half)
        result=tuple(Body(b.kind,b.x,add(b.v,scale(f,.5*dt/b.mass))) for b,f in zip(half,f1))
        self.bodies=result; self.time+=dt

def energy_ev(n):
    if not isinstance(n,int) or n<=0: raise ValueError('invalid quantum number')
    return -K*E/(2*A*n*n)
def density(r,t,c1=1.,c2=0.):
    if not all(map(isfinite,(r,t,c1,c2))) or min(r,t)<0 or abs(c1*c1+c2*c2-1)>1e-12: raise ValueError('invalid state')
    x=r/A
    if x>700: return 0.
    c=1/sqrt(pi*A**3); p=c1*c*exp(-x); q=c2*c*(2-x)*exp(-x/2)/(4*sqrt(2)); phase=(energy_ev(2)-energy_ev(1))*E*t/HBAR
    return (p+q*cos(phase))**2+(q*sin(phase))**2
def radial(r,t,c1=1.,c2=0.):
    d=density(r,t,c1,c2)
    return 0. if d==0 else 4*pi*r*r*d
