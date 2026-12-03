"""Self-tests for verify2.py harmonics (some rigorous, some floating-point/heuristic, labelled)."""
import sys, time, math, random
import numpy as np
from flint import arb, fmpq, fmpq_poly, ctx
import verify2 as V

random.seed(1)
CERT = sys.argv[1] if len(sys.argv) > 1 else 'E:/dev/kg3/audit/certs/c61_original'
C = V.load_cert(CERT)
zb = C['zb']; nzh = C['nzh']; nphi = C['nphi']


def Y_all(l, z, phi):
    """real harmonics Y_lm at (z,phi) using verify2's polynomials, arb."""
    Pl = fmpq_poly.legendre_p(l)
    ders = [Pl]
    for m in range(1, l + 1):
        ders.append(ders[-1].derivative())
    s = (1 - z * z).sqrt()
    out = []
    for m in range(l + 1):
        kind, p = V.assoc_poly(l, m, ders)
        val = V.arb_eval(p, z) * (s if kind == 'odd' else 1)
        N = arb(V.norm_sq(l, m)).sqrt()
        if m == 0:
            out.append(N * val)
        else:
            out.append(N * val * (m * phi).cos())
            out.append(N * val * (m * phi).sin())
    return out


# 1. addition theorem (arb, at random rational points)
ctx.prec = 1500
worst = 0.0
for trial in range(4):
    z1 = arb(fmpq(random.randint(-999, 999), 1000)); p1 = arb(fmpq(random.randint(0, 6283), 1000))
    z2 = arb(fmpq(random.randint(-999, 999), 1000)); p2 = arb(fmpq(random.randint(0, 6283), 1000))
    dot = (1 - z1 * z1).sqrt() * (1 - z2 * z2).sqrt() * (p1 - p2).cos() + z1 * z2
    for l in (1, 3, 5, 21, 61, 101):
        y1 = Y_all(l, z1, p1); y2 = Y_all(l, z2, p2)
        lhs = sum((a * b for a, b in zip(y1, y2)), arb(0))
        rhs = (2 * l + 1) * V.arb_eval(fmpq_poly.legendre_p(l), dot)
        dlt = abs(float((lhs - rhs).mid()))
        worst = max(worst, dlt)
        assert (lhs - rhs).contains(0) or dlt < 1e-30, (l, lhs, rhs)
print(f'[1] addition theorem l<=101 at random points: max |diff| = {worst:.2e}')

# 2. orthonormality (float Gauss-Legendre in z x uniform phi), odd l<=11 -- heuristic
xg, wg = np.polynomial.legendre.leggauss(80)
nph = 64
ph = (np.arange(nph) + 0.5) * 2 * np.pi / nph
ctx.prec = 300
rows = []
for l in range(1, 12, 2):
    vals = np.zeros((2 * l + 1, len(xg), nph))
    for a, z in enumerate(xg):
        for b, p in enumerate(ph):
            pass
    # vectorised: evaluate polynomials in float
    Pl = fmpq_poly.legendre_p(l); ders = [Pl]
    for m in range(1, l + 1):
        ders.append(ders[-1].derivative())
    idx = 0
    for m in range(l + 1):
        kind, p = V.assoc_poly(l, m, ders)
        cf = [float(c) for c in p.coeffs()]
        zz = np.polynomial.polynomial.polyval(xg, cf) * (np.sqrt(1 - xg ** 2) if kind == 'odd' else 1)
        N = math.sqrt(float(V.norm_sq(l, m)))
        if m == 0:
            vals[idx] = N * zz[:, None]; idx += 1
        else:
            vals[idx] = N * zz[:, None] * np.cos(m * ph)[None, :]; idx += 1
            vals[idx] = N * zz[:, None] * np.sin(m * ph)[None, :]; idx += 1
    rows.append(vals.reshape(2 * l + 1, -1))
Ymat = np.vstack(rows)
wts = np.repeat(wg / 2, nph) / nph
G = (Ymat * wts) @ Ymat.T
print(f'[2] orthonormality odd l<=11 (float quadrature): max |G - I| = {np.abs(G - np.eye(len(G))).max():.2e}')


# 3. z-integrals vs an independent float recurrence for normalised P_l^m + Gauss-Legendre per band -- heuristic
def nlegendre_float(L, x):
    """fully independent: orthonormal (w.r.t. (1/2)dz) associated Legendre via standard stable recurrence
    returns array [l][m] of sqrt((2l+1)(l-m)!/(l+m)!) P_l^m(x), no Condon-Shortley sign."""
    s = np.sqrt(1 - x * x)
    P = np.zeros((L + 1, L + 1) + x.shape)
    P[0, 0] = 1.0
    for m in range(1, L + 1):
        P[m, m] = P[m - 1, m - 1] * s * math.sqrt((2 * m + 1) / (2 * m))
    for m in range(0, L):
        P[m + 1, m] = math.sqrt(2 * m + 3) * x * P[m, m]
    for m in range(0, L + 1):
        for l in range(m + 2, L + 1):
            a = math.sqrt((4 * l * l - 1) / (l * l - m * m))
            b = math.sqrt(((l - 1) ** 2 - m * m) / (4 * (l - 1) ** 2 - 1))
            P[l, m] = a * (x * P[l - 1, m] - b * P[l - 2, m])
    return P


Lt = C['L']
t = time.time()
Z, zrad = V.z_integrals(Lt, zb)
print(f'    z_integrals L={Lt}: {time.time()-t:.1f}s, max radius {zrad.str(5)}')
xg, wg = np.polynomial.legendre.leggauss(120)
worst = 0.0
for i in list(range(0, 6)) + [40, 90, nzh - 1]:
    a = float(zb[i + 1]); b = float(zb[i])
    # integrate in theta to cope with sqrt singularity at z=1
    ta, tb = math.acos(b), math.acos(a)
    th = (tb - ta) / 2 * xg + (tb + ta) / 2
    zz = np.cos(th); jac = np.sin(th) * (tb - ta) / 2
    P = nlegendre_float(Lt, zz)
    for l in range(1, Lt + 1, 2):
        for m in range(0, l + 1):
            ref = (P[l, m] * jac * wg).sum() * (math.sqrt(2) if m > 0 else 1.0)
            mine = float(Z[(l, m)][i].mid())
            worst = max(worst, abs(ref - mine))
print(f'[3] z-integrals vs independent float recurrence (all odd l<={Lt}, all m, 9 bands): max |diff| = {worst:.2e}')

# 4. hemisphere A=B=+1: c_l = (2l+1) (int_0^1 P_l)^2 exactly
ctx.prec = V.MAT_PREC
Phi = V.phi_matrix(nphi, Lt)
ones = np.ones((1, nzh, nphi), dtype=np.int64)
ca = V.harmonic_coeffs(ones, Z, Lt, nzh, nphi, Phi)
cl = V.c_l_all(ca, ca, Lt, 1)
print(f'[4] hemisphere c_1 = {cl[1][0].str(30, radius=True)}  (contains 3/4: {cl[1][0].contains(arb(fmpq(3,4)))})')
bad = 0
for l in range(1, Lt + 1, 2):
    e = fmpq_poly.legendre_p(l).integral()(fmpq(1))
    ex = (2 * l + 1) * e * e
    if not cl[l][0].contains(arb(ex)):
        bad += 1
print(f'    hemisphere c_l exact formula contained for all odd l<={Lt}: {bad == 0}')

# 5. "rotated" test: A = sign(cos phi) on upper hemisphere (x>0 half of upper hemisphere +, else -), odd ext.
# Its c_1: m_A = int A x dmu.  Exact: x-component = 2 * (1/4pi) * int_0^1 sqrt(1-z^2) dz * int |cos| = 2*(1/4pi)*(pi/4)*4 = 1/2
# (z-component 0, y 0) -> c_1(A,A) = 3 * 1/4 = 3/4  (it's the hemisphere x>0).
j = np.arange(nphi)
phc = (j + 0.5) * 2 * np.pi / nphi
if nphi % 4 == 0:
    sgnp = np.where(np.cos(phc) > 0, 1, -1)
    A2 = np.broadcast_to(sgnp, (1, nzh, nphi)).astype(np.int64).copy()
    ca2 = V.harmonic_coeffs(A2, Z, Lt, nzh, nphi, Phi)
    cl2 = V.c_l_all(ca2, ca2, Lt, 1)
    # rotation invariance: c_l for hemisphere x>0 equals hemisphere z>0
    worst = max(abs(float((cl2[l][0] - cl[l][0]).mid())) for l in range(1, Lt + 1, 2))
    print(f'[5] hemisphere x>0 (uses m>0 harmonics): c_1 = {cl2[1][0].str(20)}; max_l |c_l - c_l(z-hemisphere)| = {worst:.2e}')
