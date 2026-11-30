from physics import *
import csv
from pathlib import Path
out=Path('output'); out.mkdir(exist_ok=True)
w=World([Body('proton',(0,0,0)),Body('proton',(1e-9,0,0))]); e0=w.energy()
with (out/'repulsion.csv').open('w',newline='') as f:
    writer=csv.writer(f); writer.writerow(['time_s','separation_m','energy_J','relative_energy_error'])
    for i in range(1001):
        if i%10==0: writer.writerow([w.time,sqrt(dot(sub(w.bodies[0].x,w.bodies[1].x),sub(w.bodies[0].x,w.bodies[1].x))),w.energy(),w.energy()/e0-1])
        if i<1000: w.step(1e-17)
with (out/'hydrogen.csv').open('w',newline='') as f:
    writer=csv.writer(f); writer.writerow(['r_m','radial_1s_per_m','radial_mix_t0_per_m','radial_mix_t1e-16_per_m'])
    for i in range(1001):
        r=A*i/100; writer.writerow([r,radial(r,0),radial(r,0,.6,.8),radial(r,1e-16,.6,.8)])
print(f'H ground energy: {energy_ev(1):.8f} eV; 1s-2s gap: {energy_ev(2)-energy_ev(1):.8f} eV')
print(f'Relative energy error (repulsion): {w.energy()/e0-1:.3e}')
print('CSV files:',out.resolve())
