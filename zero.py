"""D_m, B_m and D'_m of the full model in its ground state (T = 0), at nu_m = 2 pi m k_B T for 200 and 100 K.
python zero.py P N [level ...]   P a doping label of model.json, N the electron number of the ground state (20, or 18 at 0.26)."""
import sys
import time

import numpy as np

from impurity import PHASE, Sector, dot, ground, kB, lanczos, load, one_body
from response import apply_moved, bubble_zero, dipole, moved

p, n = sys.argv[1], int(sys.argv[2]) // 2
m = load(p, tuple(map(int, sys.argv[3:])) or (0, 1, 2))
h, U = one_body(m), m['U']
t = time.time()
STEPS = 120


def levels(al, be, norm):
    e, y = np.linalg.eigh(np.diag(al) + np.diag(be, 1) + np.diag(be, -1))
    return e, (norm * y[0]) ** 2


def say(*a):
    print(*a, f' [{time.time() - t:.0f} s]', flush=True)


sec = Sector(h, U, n, n)
e0, x, res = ground(sec)
say(f'p {p}  N {2 * n}  E0 {e0:.9f} eV  residual {res:.1e}')
y = dipole(sec) * x
say(f'  <P> {dot(x, y):.1e}  <P^2> {dot(y, y):.6f}')
chain = lanczos(sec, y, STEPS)
y = apply_moved(sec, x, moved(len(h)))
say(f"  <P'> {dot(x, y):.1e}  <P'^2> {dot(y, y):.6f}")
chain2 = lanczos(sec, y, STEPS)
del y
sec.D = None
poles = {}
for K in ('(0,0)', '(pi,0)', '(pi,pi)'):
    w, parts = np.r_[PHASE[K], np.zeros(len(h) - 4)], []
    for dn in (1, -1):
        other = Sector(h, U, n + dn, n)
        c = sec.up.create(w, other.up) if dn == 1 else other.up.create(w, sec.up).T
        e, a = levels(*lanczos(other, c @ x, STEPS))
        parts.append((dn * (e - e0), a))
        say(f'  K {K}  {n + dn}+{n}: weight {a.sum():.6f}, lowest level {e[0] - e0:+.6f} eV')
        del other
    poles[K] = tuple(np.concatenate(q) for q in zip(*parts))
poles['(0,pi)'] = poles['(pi,0)']
for T in (200, 100):
    nu = 2 * np.pi * kB * T * np.arange(1, 4)
    B = bubble_zero(poles, nu)
    for steps in (3 * STEPS // 4, STEPS):
        D, D2 = (np.array([(a * 2 * (e - e0) / ((e - e0) ** 2 + v ** 2)).sum() for v in nu])
                 for e, a in (levels(c[0][:steps], c[1][:steps - 1], c[2]) for c in (chain, chain2)))
        print(f'  T {T:3d} K  Lanczos steps {steps}  D', *(f'{d:.5f}' for d in D), ' B', *(f'{b:.5f}' for b in B), ' D/B', *(f'{r:.4f}' for r in D / B), " D'", *(f'{d:.5f}' for d in D2), flush=True)
