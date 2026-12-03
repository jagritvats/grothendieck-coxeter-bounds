"""Monte Carlo test of the local model itself (not of the formula): simulate model M_k directly --
shared random rotation R, Alice answers A_k(Ra), Bob jitters b -> b' with density kappa(b.b') and answers B_k(Rb') --
and compare the simulated correlation with the predicted  sum_l (Q_l/I) c_l^k P_l(a.b)."""
import sys, json, math, numpy as np
from fractions import Fraction
from numpy.polynomial.legendre import legval
exec(open("kg3_jitter_third_check.py").read().split("v = float(w @ cl[:, 0])")[0].replace('print(', '(lambda *a, **k: None)('))          # reuse my own loader/overlaps only
bl = np.zeros(L + 1)
for l, bv in beta.items(): bl[l] = bv
tg = np.linspace(-1, 1, 2000001); qg = legval(tg, bl); kap = np.abs(qg) + qg; cdf = np.cumsum(kap); cdf /= cdf[-1]; I = np.trapezoid(np.abs(qg), tg) / 2
rng = np.random.default_rng(0)
def lookup(Sg, P):                                            # value of an odd cell-wise strategy at points P (N,3)
    z = P[:, 2]; s = np.where(z >= 0, 1.0, -1.0); Q = P * s[:, None]; zz = np.clip(Q[:, 2], 0, 1)
    i = np.clip(np.searchsorted(-zb, -zz, side="left") - 1, 0, nzh - 1); phi = np.mod(np.arctan2(Q[:, 1], Q[:, 0]), 2 * np.pi); j = np.minimum((phi * nphi / (2 * np.pi)).astype(int), nphi - 1)
    return s * Sg[i, j]
def randrot(N):
    q4 = rng.normal(size=(N, 4)); q4 /= np.linalg.norm(q4, axis=1)[:, None]; a, b, c_, d_ = q4.T
    return np.stack([np.stack([a*a+b*b-c_*c_-d_*d_, 2*(b*c_-a*d_), 2*(b*d_+a*c_)], 1), np.stack([2*(b*c_+a*d_), a*a-b*b+c_*c_-d_*d_, 2*(c_*d_-a*b)], 1), np.stack([2*(b*d_-a*c_), 2*(c_*d_+a*b), a*a-b*b-c_*c_+d_*d_], 1)], 1)
N = 1500000
for k, t in ((0, 1.0), (0, 0.6), (3, 0.2), (5, -0.8)):
    a = np.array([0, 0, 1.0]); b = np.array([math.sqrt(1 - t * t), 0, t])
    tp = np.interp(rng.random(N), cdf, tg); psi = rng.uniform(0, 2 * np.pi, N)                      # b' = t' b + sqrt(1-t'^2)(cos psi e1 + sin psi e2)
    e1 = np.array([-t, 0, math.sqrt(1 - t * t)]) if abs(t) < 1 else np.array([1.0, 0, 0]); e2 = np.cross(b, e1)
    bp = tp[:, None] * b + np.sqrt(1 - tp * tp)[:, None] * (np.cos(psi)[:, None] * e1 + np.sin(psi)[:, None] * e2)
    R = randrot(N); Ra = R[:, :, 2]; Rbp = np.einsum("nij,nj->ni", R, bp)
    prod = lookup(A[k], Ra) * lookup(B[k], Rbp); sim = prod.mean(); err = prod.std() / math.sqrt(N)
    pred = sum(beta.get(l, 0.0) / (2 * l + 1) / I * cl[k, li] * legval(t, np.eye(L + 1)[l]) for li, l in enumerate(odd))
    print(f"pair {k}, a.b = {t:+.1f}:  simulated {sim:+.5f} +- {err:.5f}    predicted {pred:+.5f}    difference {sim-pred:+.5f} ({abs(sim-pred)/err:.1f} sigma)")
