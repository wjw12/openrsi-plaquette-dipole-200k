"""Exact thermal D_m, B_m and D'_m with one bath level per momentum (8 orbitals, 65,536 states). python small.py P [level]"""
import json
import sys

import numpy as np

from impurity import MOMENTA, PHASE, Sector, kB, load, one_body
from response import bin_poles, bubble, dipole, moved

p, level = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 1
m = load(p, (level,))
h, U, L = one_body(m), m['U'], 8
if len(sys.argv) > 3:                                     # another U, for the check D = B at U = 0
    U = float(sys.argv[3])
sectors, eig = {}, {}
for nu, nd in sorted(((a, b) for a in range(L + 1) for b in range(L + 1)), key=lambda x: x[0] < x[1]):
    s = sectors[nu, nd] = Sector(h, U, nu, nd)
    a, b = s.shape
    if nu >= nd:
        full = np.kron(s.hu.toarray(), np.eye(b)) + np.kron(np.eye(a), s.hd.toarray()) + np.diag(s.D.ravel())
        eig[nu, nd] = np.linalg.eigh(full)
    else:                                                 # spin reversal
        e, y = eig[nd, nu]
        eig[nu, nd] = e, y.reshape(b, a, -1).transpose(1, 0, 2).reshape(a * b, -1)
e0 = min(e[0] for e, _ in eig.values())
out = dict(p=p, level=level, U=U, E0=e0)
for T in (200, 400, 800):
    beta = 1 / (kB * T)
    nu_m = 2 * np.pi / beta * np.arange(1, 4)
    Z = sum(np.exp(-beta * (e - e0)).sum() for e, _ in eig.values())
    number = sum((a + b) * np.exp(-beta * (e - e0)).sum() for (a, b), (e, _) in eig.items()) / Z
    D, D2 = np.zeros(3), np.zeros(3)
    for key, (e, y) in eig.items():
        x = dipole(sectors[key]).ravel()
        amp = (y.T @ (x[:, None] * y)) ** 2               # <f|P|e>^2
        one = moved(L)
        a, b = sectors[key].up, sectors[key].dn
        full = np.kron(a.hopping(one).toarray(), np.eye(len(b))) + np.kron(np.eye(len(a)), b.hopping(one).toarray())
        amp2 = (y.T @ (full @ y)) ** 2                    # <f|P'|e>^2
        gap, boltz = e[:, None] - e[None, :], np.exp(-beta * (e - e0))[None, :]
        D += [(amp * boltz * 2 * gap / (gap ** 2 + v ** 2)).sum() / Z for v in nu_m]
        D2 += [(amp2 * boltz * 2 * gap / (gap ** 2 + v ** 2)).sum() / Z for v in nu_m]
    poles = {}
    for K in MOMENTA:
        w, at, weight = np.r_[PHASE[K], np.zeros(4)], [], []
        for (a, b), (e, y) in eig.items():
            if a == L:
                continue
            f, x = eig[a + 1, b]
            c = sectors[a, b].up.create(w, sectors[a + 1, b].up)
            amp = (x.T @ (c @ y.reshape(len(sectors[a, b].up), -1)).reshape(-1, len(e))) ** 2
            boltz = np.exp(-beta * (f - e0))[:, None] + np.exp(-beta * (e - e0))[None, :]
            x1, w1 = bin_poles((f[:, None] - e[None, :]).ravel(), (amp * boltz / Z).ravel())
            at.append(x1); weight.append(w1)
        poles[K] = bin_poles(np.concatenate(at), np.concatenate(weight))
    B = bubble(poles, kB * T)
    out[str(T)] = dict(N=number, Z=Z, nu=nu_m.tolist(), D=D.tolist(), B=B.tolist(), R=(D / B).tolist(), D_moved=D2.tolist())
    print(T, json.dumps(out[str(T)]), flush=True)
if len(sys.argv) <= 3:
    json.dump(out, open(f'small_{p}_{level}.json', 'w'), indent=1)
