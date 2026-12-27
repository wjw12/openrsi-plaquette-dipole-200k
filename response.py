"""Dipole operator of the four interacting sites, with or without the bath levels, and the product of two Green functions.

P = sum_i x_i n_i, x_i = -1/2, 1/2, -1/2, 1/2 for the sites (0,0), (1,0), (0,1), (1,1), spins summed.
P' = P + (3/2) sum_l sum_i x_i b+_il b_il,  b_il = (1/2) sum_K exp(i K.r_i) b_Kl: every bath orbital sits at 3/2 of the position of its site.
D_m = int_0^beta dtau exp(i nu_m tau) <P(tau) P>,   nu_m = 2 pi m k_B T,   D'_m the same with P'.
B_m = -2 k_B T sum_n sum_ij x_i x_j G_ij(i w_n + i nu_m) G_ji(i w_n) = -(k_B T / 2) sum_n sum_K G_K(i w_n + i nu_m) G_{K+(pi,0)}(i w_n).
"""
import numpy as np

from impurity import MOMENTA, PHASE

X = np.array([-.5, .5, -.5, .5])
PARTNER = {'(0,0)': '(pi,0)', '(pi,0)': '(0,0)', '(0,pi)': '(pi,pi)', '(pi,pi)': '(0,pi)'}


def dipole(sector):
    """P on the configurations [up, down] of a sector (P is diagonal there)."""
    up, dn = ((f.masks[:, None] >> np.arange(4) & 1) @ X for f in (sector.up, sector.dn))
    return up[:, None] + dn[None, :]


def moved(n, reach=1.5):
    """P' as a one-body matrix in the orbital order of one_body (sites, then the levels momentum by momentum)."""
    x = np.zeros((n, n))
    x[:4, :4] = np.diag(X)
    m, levels = np.array([PHASE[k] for k in MOMENTA]), (n - 4) // 4
    for l in range(levels):
        j = 4 + l + levels * np.arange(4)
        x[np.ix_(j, j)] = reach * m @ np.diag(X) @ m.T
    return x


def apply_moved(sector, y, x):
    """P' y for a state y[up, down], x = moved(...)."""
    return sector.up.hopping(x) @ y + (sector.dn.hopping(x) @ y.T).T


def bin_poles(x, w, width=1e-5):
    """Merge poles of G closer than width (eV) into one with the same weight and first moment."""
    k = np.round(x / width).astype(np.int64)
    k -= k.min()
    s, first = np.bincount(k, w), np.bincount(k, w * x)
    keep = s > 1e-16
    return first[keep] / s[keep], s[keep]


def bubble_zero(poles, nu):
    """B_m at T = 0 from G_K(z) = sum_i w_i / (z - x_i), poles[K] = (x, w). The frequency integral is done in closed form."""
    out = np.zeros(len(nu))
    for K, other in PARTNER.items():
        (x, a), (y, b) = poles[K], poles[other]
        d, f = y[None, :] - x[:, None], (y < 0)[None, :] * 1. - (x < 0)[:, None]
        for m, v in enumerate(nu):
            out[m] -= .5 * (a[:, None] * b[None, :] * f * d / (d ** 2 + v ** 2)).sum()     # the imaginary part cancels in the sum over K
    return out


def bubble(poles, T, bosons=(1, 2, 3), n=2000):
    """B_m at temperature T (eV) from 2n frequencies. One pole per K with the exact first moment is summed in closed form, so that the
    omitted frequencies contribute at order w^-4."""
    w = np.pi * T * (2 * np.arange(-n, n + max(bosons)) + 1)
    fermi = lambda x: .5 * (1 - np.tanh(x / T / 2))
    g, g0, mean = {}, {}, {}
    for K, (x, a) in poles.items():
        half = np.array([(a / (1j * v - x)).sum() for v in w[w > 0]])
        g[K] = np.concatenate([half[:n][::-1].conj(), half])
        mean[K] = (a * x).sum() / a.sum()
        g0[K] = 1 / (1j * w - mean[K])
    out = []
    for m in bosons:
        total = 0
        for K, other in PARTNER.items():
            d = mean[other] - mean[K]
            total += T * (g[K][m:m + 2 * n] * g[other][:2 * n] - g0[K][m:m + 2 * n] * g0[other][:2 * n]).sum()
            total += (fermi(mean[other]) - fermi(mean[K])) / (2j * np.pi * m * T + d)
        out.append(-.5 * total.real)
    return np.array(out)
