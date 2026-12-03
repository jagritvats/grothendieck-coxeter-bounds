"""Third, independent re-computation of the band-limited jitter bound (double precision, no interval arithmetic, no shared code).
Reads only certificate.json and signs.npz as described in FORMAT.md.  Gives the bound W/(X v) to about 10 digits."""
import sys, json, math, numpy as np
from fractions import Fraction
from numpy.polynomial.legendre import leggauss, legval
from scipy.optimize import brentq
d = sys.argv[1]; c = json.load(open(d + "/certificate.json")); S = np.load(d + "/signs.npz"); A, B = S["A"].astype(np.float64), S["B"].astype(np.float64)
L, nzh, nphi = int(c["L"]), int(c["nzh"]), int(c["nphi"]); zb = np.array([float.fromhex(h) for h in c["zb_hex"]])
w = np.array([float(Fraction(s)) for s in c["weights"]]); beta = {int(k): float(Fraction(v)) for k, v in c["beta"].items()}; KR = float(Fraction(c["krivine_upper"])); claim = Fraction(c["claim"])
assert A.shape == B.shape == (len(w), nzh, nphi) and set(np.unique(A)) <= {-1.0, 1.0} and zb[0] == 1 and zb[-1] == 0 and np.all(np.diff(zb) < 0)
assert all(l % 2 == 1 and l <= L for l in beta) and KR >= math.pi / (2 * math.log(1 + math.sqrt(2)))
# fully normalised associated Legendre functions Pbar_lm(cos th) = N_lm (1-z^2)^(m/2) P_l^(m)(z), integrated over each band in theta
th = np.arccos(zb); g, gw = leggauss(40)
TH = ((th[:-1] + th[1:]) / 2)[:, None] + ((th[1:] - th[:-1]) / 2)[:, None] * g[None, :]; WT = ((th[1:] - th[:-1]) / 2)[:, None] * gw[None, :] * np.sin(TH)
ct, st = np.cos(TH), np.sin(TH); Z = {}                      # Z[(l,m)] = array over bands of  int_band Pbar_lm dz
Pmm = np.ones_like(TH)
for m in range(0, L + 1):
    if m == 1: Pmm = math.sqrt(3) * st
    elif m >= 2: Pmm = math.sqrt((2 * m + 1) / (2 * m)) * st * Pmm
    Pa = Pmm.copy(); Pb = math.sqrt(2 * m + 3) * ct * Pmm
    if m % 2 == 1 and m <= L: Z[(m, m)] = (Pa * WT).sum(1)
    if (m + 1) % 2 == 1 and m + 1 <= L: Z[(m + 1, m)] = (Pb * WT).sum(1)
    for l in range(m + 2, L + 1):
        a = math.sqrt((4 * l * l - 1) / (l * l - m * m)); b = math.sqrt(((l - 1) ** 2 - m * m) / (4 * (l - 1) ** 2 - 1))
        Pc = a * (ct * Pb - b * Pa); Pa, Pb = Pb, Pc
        if l % 2 == 1: Z[(l, m)] = (Pc * WT).sum(1)
ph = 2 * np.pi * np.arange(nphi + 1) / nphi; ms = np.arange(1, L + 1)
PhiC = np.concatenate([np.full((nphi, 1), 2 * np.pi / nphi), (np.sin(np.outer(ph[1:], ms)) - np.sin(np.outer(ph[:-1], ms))) / ms], 1)        # (nphi, L+1)
PhiS = np.concatenate([np.zeros((nphi, 1)), (np.cos(np.outer(ph[:-1], ms)) - np.cos(np.outer(ph[1:], ms))) / ms], 1)
FAc, FAs, FBc, FBs = A @ PhiC, A @ PhiS, B @ PhiC, B @ PhiS                                                                                    # (K, nzh, L+1)
odd = list(range(1, L + 1, 2)); cl = np.zeros((len(w), len(odd)))
for li, l in enumerate(odd):
    for m in range(0, l + 1):
        z = Z[(l, m)] * (2 / (4 * np.pi))
        cl[:, li] += (FAc[:, :, m] @ z) * (FBc[:, :, m] @ z) + (FAs[:, :, m] @ z) * (FBs[:, :, m] @ z)
v = float(w @ cl[:, 0]); r = w @ cl
bl = np.zeros(L + 1); Qc = np.zeros(L + 2)                    # q in the Legendre basis and its antiderivative
for l, bv in beta.items(): bl[l] = bv
for l, bv in beta.items(): Qc[l + 1] += bv / (2 * l + 1); Qc[l - 1] -= bv / (2 * l + 1)
q = lambda t: legval(t, bl); Qa = lambda t: legval(t, Qc)
grid = np.linspace(0, 1, 400001); qv = q(grid); idx = np.nonzero(qv[:-1] * qv[1:] < 0)[0]; roots = [brentq(q, grid[i], grid[i + 1], xtol=1e-15) for i in idx]
pts = [0.0] + roots + [1.0]; I = sum(abs(Qa(b_) - Qa(a_)) for a_, b_ in zip(pts[:-1], pts[1:]))
X = beta[1] / 3; Sres = sum(abs(beta.get(l, 0.0) / (2 * l + 1) * r[li]) for li, l in enumerate(odd) if l >= 3)
W = I * np.abs(w).sum() + KR * Sres; bound = W / (X * v)
print(f"{d.split('/')[-1]}: L={L}, {len(w)} strategy pairs, {nzh}x{nphi} cells, {len(roots)} roots of q in (0,1)")
print(f"   v = {v:.12f}   x = X/I = {X/I:.10f}   residual sum = {Sres:.3e}   max |c_l| for even-check skipped (odd strategies)")
print(f"   bound W/(X v) = {bound:.10f}    claim {claim} = {float(claim):.6f}   ->  {'consistent' if bound <= float(claim) else 'NOT consistent'} (margin {float(claim)-bound:.2e})")
