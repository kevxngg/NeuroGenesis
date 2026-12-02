"""Independent checks of the `electronic` and `pump` demonstration outputs.

electronic: recomputes each ground-state configuration from Z and charge with
the Madelung filling order and Hund's rule (valid for the light ions listed),
then the outer-shell and unpaired electron counts.
pump: checks the prescribed stoichiometry of every cycle (3 Na+ out, 2 K+ in,
1 ATP -> ADP + Pi), conservation of every species, the stop on ATP depletion
and the Nernst potentials of the final counts at 310.15 K in 1e-18 m3.
"""
import math
import sys
from constants import N_A, K_B, E

Z = {'H': 1, 'C': 6, 'N': 7, 'O': 8, 'P': 15, 'S': 16, 'Na': 11, 'K': 19, 'Mg': 12, 'Ca': 20, 'Cl': 17}
ORDER = [(1, 's'), (2, 's'), (2, 'p'), (3, 's'), (3, 'p'), (4, 's'), (3, 'd'), (4, 'p')]
CAPACITY = {'s': 2, 'p': 6, 'd': 10}
ORBITALS = {'s': 1, 'p': 3, 'd': 5}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def configuration(electrons):
    shells = []
    for n, l in ORDER:
        if electrons == 0:
            break
        k = min(electrons, CAPACITY[l])
        shells.append((n, l, k))
        electrons -= k
    require(electrons == 0, 'configuration beyond 4p')
    return shells


def unpaired(shells):
    total = 0
    for _, l, k in shells:
        orbitals = ORBITALS[l]
        total += k if k <= orbitals else 2 * orbitals - k
    return total


def check_electronic(lines):
    rows = [l for l in lines if 'charge=' in l]
    require(len(rows) == 11, 'expected 11 species')
    for line in rows:
        parts = line.split()
        label = parts[0]
        symbol = label.rstrip('+-0123456789')
        charge = int(parts[1].split('=')[1].rstrip('e'))
        shells = configuration(Z[symbol] - charge)
        expected = ' '.join(f'{n}{l}{k}' for n, l, k in shells)
        config = ' '.join(p for p in parts[2:] if '=' not in p)
        require(config == expected, f'{label}: {config} != {expected}')
        top = max(n for n, _, _ in shells)
        outer = sum(k for n, _, k in shells if n == top)
        fields = dict(p.split('=') for p in parts if '=' in p and not p.startswith('charge'))
        require(int(fields['outer-shell']) == outer, f'{label}: outer shell')
        require(int(fields['unpaired']) == unpaired(shells), f'{label}: unpaired electrons')
    return len(rows)


def check_pump(lines):
    header = 'cycle,Na_inside,Na_outside,K_inside,K_outside,ATP,ADP,phosphate'
    i = lines.index(header)
    rows = [list(map(int, l.split(','))) for l in lines[i + 1:] if l and l[0].isdigit()]
    require(len(rows) == 21 and rows[0] == [0, 300, 700, 800, 200, 20, 0, 0], 'pump table shape or start')
    for a, b in zip(rows, rows[1:]):
        d = [y - x for x, y in zip(a, b)]
        require(d == [1, -3, 3, 2, -2, -1, 1, 1], f'cycle {b[0]}: stoichiometry')
    for r in rows:
        require(r[1] + r[2] == 1000 and r[3] + r[4] == 1000 and r[5] + r[6] == 20 and r[6] == r[7],
                f'cycle {r[0]}: conservation')
    require(rows[-1][5] == 0 and 'Stopped: ATP depleted; no further ions transported.' in lines, 'ATP stop')
    last = [l for l in lines if l.startswith('Fixed illustrative volumes')]
    require(len(last) == 1, 'Nernst line')
    thermal = K_B * 310.15 / E
    na, k = rows[-1][1:3], rows[-1][3:5]
    e_na = thermal * math.log(na[1] / na[0]) * 1000
    e_k = thermal * math.log(k[1] / k[0]) * 1000
    got = last[0].replace('mV', '').replace(';', '').split()
    got_na = float([g for g in got if g.startswith('E_Na=')][0].split('=')[1])
    got_k = float([g for g in got if g.startswith('E_K=')][0].split('=')[1])
    require(abs(got_na - e_na) < 5e-4 and abs(got_k - e_k) < 5e-4, f'Nernst {got_na},{got_k} vs {e_na:.3f},{e_k:.3f}')
    _ = N_A  # counts cancel in the ratio; volumes are equal
    return len(rows)


def read(path):
    with open(path, encoding='utf-8') as f:
        return [l.rstrip('\n') for l in f]


if __name__ == '__main__':
    n = check_electronic(read(sys.argv[1]))
    m = check_pump(read(sys.argv[2]))
    print(f'electronic: {n} configurations recomputed; pump: {m} cycles, stoichiometry, conservation and Nernst checked')
