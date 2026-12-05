"""Independent verifier for a band-limited-jitter upper bound on K_G(3).

Written separately from the generator (shares no code with kg3lib.py / sht.py / cg.py / gen_cert.py).
Dependencies: Python stdlib (fractions), numpy (int64 exact integer matmul only), mpmath (interval arithmetic).

THEOREM CHECKED.  Let A_k, B_k (k=1..K) be odd functions S^2 -> {+1,-1}, constant on the cells of the
partition described in the certificate, with rational weights w_k.  Let q = sum_{odd l<=L} beta_l P_l with
rational beta_l.  Put  c_l^k = int int A_k(x) (2l+1) P_l(x.y) B_k(y) dmu dmu  (= sum_m a_lm b_lm),
v = sum_k w_k c_1^k,  r_l = sum_k w_k c_l^k,  X = int_0^1 t q(t) dt,  Q_l = int_0^1 q P_l dt = beta_l/(2l+1),
I = int_0^1 |q|.  If v > 0 and X > 0 then
      K_G(3) <= ( I * sum_k |w_k|  +  K_R * sum_{odd 3<=l<=L} |Q_l r_l| ) / (X v),     K_R = pi / (2 ln(1+sqrt 2)).
The verifier encloses every quantity rigorously and checks that this is <= the claimed rational.
(The model behind the theorem is described in STATEMENT.md next to this file.)

Cells: upper hemisphere z>0 split into bands  zb[i+1] <= z <= zb[i]  (zb[0]=1 > ... > zb[nzh]=0, exact dyadic
rationals given as hex floats) times phi-intervals [j*2pi/nphi, (j+1)*2pi/nphi]; the value on the antipodal
cell is minus the value on the cell (oddness).  signs[k, i, j] in {+1,-1}.

Usage: python verify.py cert_dir
"""
import sys, json, math, time
from fractions import Fraction as Fr
import numpy as np
import mpmath
from mpmath import iv

iv.prec = 320
mpmath.mp.prec = 400
SC = 50                     # fixed-point scale 2^SC for cell integrals


def die(msg):
    print("REJECT:", msg); sys.exit(1)


def ivfr(f):                # exact rational -> interval
    return iv.mpf(f.numerator) / iv.mpf(f.denominator)


def iv_to_int_interval(x, scale_bits):
    """interval x -> integers (lo, hi) with lo <= 2^s x.a and 2^s x.b <= hi (outward)."""
    a = mpmath.mpf(x.a) * mpmath.mpf(2) ** scale_bits; b = mpmath.mpf(x.b) * mpmath.mpf(2) ** scale_bits
    return int(mpmath.floor(a)), int(mpmath.ceil(b))


def asin_enclosure(z):
    """rigorous interval for asin(z), 0 <= z <= 1 exact (mpf)."""
    if z == 0: return iv.mpf(0)
    if z == 1: return iv.pi / 2
    t0 = mpmath.asin(mpmath.mpf(z))                   # non-rigorous guess, then certify a bracket
    eps = mpmath.mpf(2) ** (-280)
    lo, hi = t0 - eps, t0 + eps
    s_lo, s_hi = iv.sin(iv.mpf(lo)), iv.sin(iv.mpf(hi))
    if not (s_lo.b < z and s_hi.a > z): die("asin bracket failed")
    if not mpmath.mpf(hi) < (iv.pi / 2).a: die("asin bracket beyond pi/2")
    return iv.mpf([lo, hi])                            # sin increasing on [0, pi/2] -> asin(z) in [lo, hi]


def mpf_to_fr(x):           # exact value of a binary mpf as a Fraction
    man, exp = mpmath.mpf(x).man_exp
    return Fr(man) * (Fr(2) ** exp)


def legendre_coeffs(l):     # exact monomial coefficients of P_l
    c = [Fr(0)] * (l + 1)
    for j in range(l // 2 + 1):
        c[l - 2 * j] = Fr((-1) ** j * math.comb(l, j) * math.comb(2 * l - 2 * j, l), 2 ** l)
    return c


def deriv(c, m):
    for _ in range(m):
        c = [c[k] * k for k in range(1, len(c))] or [Fr(0)]
    return c


def polymul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): out[i + j] += x * y
    return out


def main(cdir):
    T0 = time.time()
    meta = json.load(open(f"{cdir}/certificate.json"))
    data = np.load(f"{cdir}/signs.npz")
    L, nzh, nphi = int(meta["L"]), int(meta["nzh"]), int(meta["nphi"])
    rawA, rawB = data["A"], data["B"]
    if not (np.all((rawA == 1) | (rawA == -1)) and np.all((rawB == 1) | (rawB == -1))): die("signs must be exactly +-1 (checked before any cast)")
    SA, SB = rawA.astype(np.int64), rawB.astype(np.int64)
    K = SA.shape[0]
    if SA.shape != (K, nzh, nphi) or SB.shape != SA.shape: die("sign array shape")
    if not (np.all(np.abs(SA) == 1) and np.all(np.abs(SB) == 1)): die("signs must be +-1")
    if nphi % 2: die("nphi must be even")
    zb = [Fr(float.fromhex(h)) for h in meta["zb_hex"]]
    if len(zb) != nzh + 1 or zb[0] != 1 or zb[-1] != 0 or any(zb[i + 1] >= zb[i] for i in range(nzh)): die("band boundaries")
    w = [Fr(s) for s in meta["weights"]]
    if len(w) != K: die("weights length")
    beta = {int(l): Fr(s) for l, s in meta["beta"].items()}
    if any(l % 2 == 0 or l > L or l < 1 for l in beta): die("beta must be on odd l <= L")
    KR = Fr(meta["krivine_upper"]); claim = Fr(meta["claim"])
    kr_iv = iv.pi / (2 * iv.log(1 + iv.sqrt(2)))
    if not ivfr(KR).a >= kr_iv.b: die("krivine_upper is not >= pi/(2 ln(1+sqrt2))")
    odd = list(range(1, L + 1, 2))
    print(f"certificate: L={L}, {K} strategy pairs, cells {nzh} x {nphi} (upper hemisphere), claim {claim} = {float(claim):.9f}")

    # ---- phi integrals: Phi_m(j) = (1/2pi) int_{j D}^{(j+1) D} cos(m phi) dphi (and sin), D = 2 pi / nphi
    D = 2 * iv.pi / nphi
    Pc = np.zeros((L + 1, nphi, 2), dtype=np.int64); Ps = np.zeros((L + 1, nphi, 2), dtype=np.int64)
    for m in range(L + 1):
        for j in range(nphi):
            if m == 0:
                c = iv.mpf(1) / nphi; s = iv.mpf(0)
            else:
                c = (iv.sin(m * (j + 1) * D) - iv.sin(m * j * D)) / (2 * iv.pi * m)
                s = (iv.cos(m * j * D) - iv.cos(m * (j + 1) * D)) / (2 * iv.pi * m)
            Pc[m, j] = iv_to_int_interval(c, SC); Ps[m, j] = iv_to_int_interval(s, SC)
    if max(np.abs(Pc).max(), np.abs(Ps).max()) * nphi >= 2 ** 62: die("int64 overflow risk (phi)")
    print(f"  phi integrals enclosed ({time.time()-T0:.0f}s)", flush=True)

    # ---- z-band integrals: Z_lm(i) = N_lm int_{zb[i+1]}^{zb[i]} (1-z^2)^{m/2} P_l^{(m)}(z) dz
    #      N_lm^2 = (2l+1)(2-delta_m0)(l-m)!/(l+m)!   (so that Y = N U trig(m phi) has unit mean square)
    kmax = L + 2
    Zb = [ivfr(z) for z in zb]
    pw, Ik = [], []
    for z, zf in zip(Zb, zb):
        p = [iv.mpf(1)]
        for k in range(kmax + 1): p.append(p[-1] * z)
        pw.append(p)
        s = iv.sqrt(1 - z * z) if zf < 1 else iv.mpf(0)
        I = [None] * (kmax + 1)
        I[0] = (z * s + asin_enclosure(mpmath.mpf(zf.numerator) / zf.denominator)) / 2
        I[1] = (1 - (1 - z * z) * s) / 3
        for k in range(2, kmax + 1):
            I[k] = ((k - 1) * I[k - 2] - p[k - 1] * (1 - z * z) * s) / (k + 2)
        Ik.append(I)
    rows = []                     # (l, m) in the order used for coefficient vectors
    Zint = []                     # per row: array (nzh, 2) int intervals scaled 2^SC
    for l in odd:
        Pl = legendre_coeffs(l)
        for m in range(l + 1):
            Pm = deriv(Pl, m)
            N2 = Fr((2 * l + 1) * (1 if m == 0 else 2) * math.factorial(l - m), math.factorial(l + m))
            N = iv.sqrt(ivfr(N2))
            h = (m - (m % 2)) // 2
            fac = [Fr(0)] * (2 * h + 1)
            for s_ in range(h + 1): fac[2 * s_] = Fr((-1) ** s_ * math.comb(h, s_))
            u = polymul(fac, Pm)             # (1-z^2)^h P^{(m)}; times sqrt(1-z^2) if m odd
            ui = [ivfr(x) for x in u]
            G = []
            for b in range(nzh + 1):
                if m % 2 == 0:
                    g = sum((ui[k] * pw[b][k + 1] / (k + 1) for k in range(len(ui)) if u[k]), iv.mpf(0))
                else:
                    g = sum((ui[k] * Ik[b][k] for k in range(len(ui)) if u[k]), iv.mpf(0))
                G.append(g)
            Zrow = np.array([iv_to_int_interval(N * (G[i] - G[i + 1]), SC) for i in range(nzh)], dtype=object)
            rows.append((l, m)); Zint.append(Zrow)
    print(f"  band integrals enclosed for {len(rows)} (l,m) pairs ({time.time()-T0:.0f}s)", flush=True)

    # ---- coefficients of each strategy: a^c_lm = sum_i Z_lm(i) sum_j S_ij Phic_m(j)  (scaled 2^(2 SC))
    def coeffs(S):
        Sp, Sm = (S > 0).astype(np.int64), (S < 0).astype(np.int64)
        out = {}
        for trig, P in (("c", Pc), ("s", Ps)):
            lo = Sp @ P[:, :, 0].T - Sm @ P[:, :, 1].T       # (nzh, L+1) exact int64
            hi = Sp @ P[:, :, 1].T - Sm @ P[:, :, 0].T
            out[trig] = (lo, hi)
        res = {}
        for (l, m), Z in zip(rows, Zint):
            for trig in (("c",) if m == 0 else ("c", "s")):
                Flo, Fhi = out[trig][0][:, m], out[trig][1][:, m]
                tot_lo = 0; tot_hi = 0
                for i in range(nzh):
                    zl, zh = Z[i]; fl, fh = int(Flo[i]), int(Fhi[i])
                    pr = (zl * fl, zl * fh, zh * fl, zh * fh)
                    tot_lo += min(pr); tot_hi += max(pr)
                res[(l, m, trig)] = (tot_lo, tot_hi)
        return res

    def imul(a, b):
        pr = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]); return (min(pr), max(pr))

    cl = []                       # per pair: dict l -> (lo, hi) Fractions
    den = Fr(1, 2 ** (4 * SC))
    for k in range(K):
        ca, cb = coeffs(SA[k]), coeffs(SB[k])
        d = {}
        for l in odd:
            lo = hi = 0
            for m in range(l + 1):
                for trig in (("c",) if m == 0 else ("c", "s")):
                    p = imul(ca[(l, m, trig)], cb[(l, m, trig)]); lo += p[0]; hi += p[1]
            d[l] = (lo * den, hi * den)
        cl.append(d)
        if k == 0 or (k + 1) % 10 == 0: print(f"  pair {k+1}/{K}: c_1 in [{float(d[1][0]):.12f}, {float(d[1][1]):.12f}] ({time.time()-T0:.0f}s)", flush=True)

    # ---- weighted overlaps
    def wsum(l):
        lo = hi = Fr(0)
        for wk, d in zip(w, cl):
            a, b = d[l]
            if wk >= 0: lo += wk * a; hi += wk * b
            else: lo += wk * b; hi += wk * a
        return lo, hi
    v_lo, v_hi = wsum(1)
    if v_lo <= 0: die("v not certified positive")
    rabs = {l: max(abs(x) for x in wsum(l)) for l in odd if l >= 3}

    # ---- jitter polynomial q: X = int_0^1 t q, Q_l = beta_l/(2l+1), I <= upper bound of int_0^1 |q|
    qc = [Fr(0)] * (L + 1)
    for l, b in beta.items():
        for k, c in enumerate(legendre_coeffs(l)): qc[k] += b * c
    X = sum(c / (k + 2) for k, c in enumerate(qc))
    if X <= 0: die("X not positive")
    Q = {l: beta.get(l, Fr(0)) / (2 * l + 1) for l in odd}
    # cross-check Q_l = int_0^1 q P_l exactly
    for l in odd[:6]:
        prod = polymul(qc, legendre_coeffs(l)); ex = sum(c / (k + 1) for k, c in enumerate(prod))
        if ex != Q[l]: die(f"Q_{l} identity failed")
    Qint = [c / (k + 1) for k, c in enumerate(qc)]               # antiderivative coefficients (shifted)
    def qint(t):  # int_0^t q
        return sum(c * t ** (k + 1) for k, c in enumerate(Qint))
    def q_iv(a, b):  # interval enclosure of q on [a,b] by interval Horner (a,b >= 0 rational)
        x = iv.mpf([mpmath.mpf(a.numerator) / a.denominator, mpmath.mpf(b.numerator) / b.denominator])
        acc = iv.mpf(0)
        for c in reversed(qc): acc = acc * x + ivfr(c)
        return acc
    # I = int_0^1 |q|: exact real-root isolation of q on [0,1] (sympy, rational isolating intervals of width
    # <= 1e-30), exact integrals between isolating intervals (constant sign there), and a Lipschitz bound
    # |q(t)| <= |q(mid)| + D*halfwidth on each tiny isolating interval (Markov: |P_l'| <= l(l+1)/2 on [-1,1]).
    import sympy
    Dlip = sum(abs(b) * Fr(l * (l + 1), 2) for l, b in beta.items())
    def qval(t):
        return sum(c * t ** k for k, c in enumerate(qc))
    xs = sympy.Symbol("x")
    den = 1
    for c in qc: den = den * c.denominator // math.gcd(den, c.denominator)
    poly = sympy.Poly([int(c * den) for c in reversed(qc)], xs)            # integer coefficients, same roots
    ivs = poly.intervals(inf=0, sup=1, eps=sympy.Rational(1, 10 ** 30))
    ivs = sorted((Fr(int(sympy.fraction(a)[0]), int(sympy.fraction(a)[1])), Fr(int(sympy.fraction(b)[0]), int(sympy.fraction(b)[1]))) for (a, b), mult in ivs)
    for (a1, b1), (a2, b2) in zip(ivs[:-1], ivs[1:]):
        if not b1 < a2: die("root isolating intervals overlap")
    I_up = Fr(0); prev = Fr(0); unsure = len(ivs)
    for a_, b_ in ivs:
        a_, b_ = max(a_, Fr(0)), min(b_, Fr(1))
        if a_ > prev: I_up += abs(qint(a_) - qint(prev))                  # no root in (prev, a_): exact
        mid = (a_ + b_) / 2
        I_up += (b_ - a_) * (abs(qval(mid)) + Dlip * (b_ - a_) / 2)      # tiny root interval
        prev = max(prev, b_)
    if prev < 1: I_up += abs(qint(Fr(1)) - qint(prev))
    print(f"  jitter: X = {float(X):.10f}, I <= {float(I_up):.12f} ({unsure} root cells), x = X/I >= {float(X / I_up):.10f}", flush=True)

    W = I_up * sum(abs(x) for x in w) + KR * sum(abs(Q[l]) * rabs[l] for l in rabs)
    bound = W / (X * v_lo)
    print(f"  v in [{float(v_lo):.12f}, {float(v_hi):.12f}],  sum|w| = {float(sum(abs(x) for x in w)):.12f},  "
          f"residual term = {float(KR * sum(abs(Q[l]) * rabs[l] for l in rabs)):.3e}")
    print(f"  certified: K_G(3) <= {float(bound):.10f}   (exact rational upper bound computed; claim {float(claim):.10f})")
    if bound <= claim:
        print(f"ACCEPT: K_G(3) <= {claim}  ({time.time()-T0:.0f}s)")
        return 0
    die(f"computed bound {float(bound):.12f} exceeds claim {float(claim):.12f}")


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
