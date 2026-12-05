"""Rigorous verifier for band-limited-jitter upper bounds on K_G(4) (S^3 certificates, FORMAT3.md).

Theorem checked (STATEMENT3.md): with c_l^k = sum_m a_lm conj(b_lm), v = sum_k w_k c_1^k, r_l = sum_k w_k c_l^k,
I = (4/pi) int_0^1 |q| sqrt(1-t^2) dt, X = beta_1/2, Q_l = beta_l/(l+1), and v, X > 0:
      K_G(4) <= W/(X v),   W = I sum|w_k| + K_R sum_{odd 3<=l<=L} |Q_l r_l|.

Harmonic basis (complex, orthonormal in L^2(mu)), a=|m1|, b=|m2|, l = a+b+2k:
      Y = N cos^a(e) sin^b(e) P_k^(b,a)(cos 2e) exp(i(m1 xi1 + m2 xi2)),  N^2 = (l+1) k!(k+a+b)!/((k+a)!(k+b)!).
For an odd strategy S stored on cells (i, j1 < n1/2, j2):
      a_m = int S conj(Y) dmu = C1(m1) C2(m2) * ahat_m,   ahat_m = sum_i z_abk(i) D_i(m1, m2),
      D_i(m1,m2) = sum_{j1<n1/2, j2} S[i,j1,j2] exp(-2 pi i (m1 j1/n1 + m2 j2/n2))       (2-D DFT of +-1 data)
      z_abk(i)  = 2 N int_{band i} ((1+u)/2)^{a/2} ((1-u)/2)^{b/2} P_k^(b,a)(u) du/2      (factor 2 = oddness)
      C(m)      = (1/2pi) int_0^{2pi/n} exp(-i m xi) dxi,   |C(m)|^2 = sin^2(pi m/n)/(pi m)^2  (1/n^2 if m=0).
Hence c_l = sum_{m} |C1|^2 |C2|^2 Re(ahat conj(bhat)) (phases cancel), summed over half the m-set times 2.
Since l is odd, exactly one of a, b is odd and the band integral is a polynomial in w = sqrt((1-u)/2) (b odd) or
v = sqrt((1+u)/2) (a odd): no arcsin is needed.  All enclosures:
  * z: exact integer arithmetic (math.isqrt enclosures of sqrt of dyadic rationals, exact binomial coefficients);
  * trig tables, |C|^2, pi, K_R: mpmath interval arithmetic (iv.prec = 320), rounded outward;
  * DFT and band contraction: exact int64 fixed-point matrix products (limb-split, every partial sum proven
    < 2^63 at run time) with explicit, rigorously accounted rounding at the stage boundaries;
  * c_l assembly: exact Python integers; v, r_l, W, X, final test: exact Fractions;
  * I: sympy exact real-root isolation, closed-form antiderivative (polynomial in sqrt(1-t^2)), 1000-bit intervals.

Usage: python verify3.py cert_dir [--dump out.json]
"""
import sys, json, math, time
from fractions import Fraction as Fr
import numpy as np
import mpmath
from mpmath import iv

iv.prec = 320
mpmath.mp.prec = 320
G = 400            # fixed-point bits for z computation
GR = 300           # fixed-point bits for |C|^2
TWO62 = 1 << 62
DEBUG = {}                 # last chunk's coefficients (for the heuristic cross-check scripts only)


class Reject(Exception):
    pass


def die(msg):
    raise Reject(msg)


def ivfr(f):
    return iv.mpf(f.numerator) / iv.mpf(f.denominator)


def mpf_to_fr(x):          # exact value of a finite binary mpf
    sign, man, exp, bc = mpmath.mpf(x)._mpf_
    if man == 0 and exp != 0: die("non-finite mpf")
    v = Fr(int(man)) * (Fr(2) ** int(exp))
    return -v if sign else v


def iv_up_to_fr(x):        # exact value of an interval's upper endpoint (no re-rounding)
    sign, man, exp, bc = x._mpi_[1]
    if man == 0 and exp != 0: die("non-finite interval endpoint")
    v = Fr(int(man)) * (Fr(2) ** int(exp))
    return -v if sign else v


def iv_round(x, P):
    """interval x -> (int r, Fraction err) with |r - 2^P x_true| <= err for every x_true in x."""
    a = mpf_to_fr(x.a) * (1 << P); b = mpf_to_fr(x.b) * (1 << P)
    r = round((a + b) / 2)
    return r, max(abs(r - a), abs(b - r))


def iv_int_interval(x, P):
    a = mpf_to_fr(x.a) * (1 << P); b = mpf_to_fr(x.b) * (1 << P)
    return math.floor(a), math.ceil(b)


def clog2(n):
    return max(0, (int(n) - 1).bit_length())


# ------------------------------------------------------------------ exact int64 limb matmul
def split_limbs(X, w):
    """balanced base-2^w digits: X = sum_t d_t 2^(w t), |d_t| <= 2^(w-1)."""
    limbs = []; r = X.copy(); t = 0
    half = np.int64(1 << (w - 1)); mask = np.int64((1 << w) - 1)
    while np.any(r != 0):
        d = ((r + half) & mask) - half
        limbs.append((d, w * t)); r = (r - d) >> w; t += 1
        if t > 8: die("limb split runaway")
    if not limbs: limbs.append((np.zeros_like(X), 0))
    return limbs


def imatmul(A, B, shift):
    """C ~ (A @ B) / 2^shift for int64 A (p x n), B (n x q).  Exact integer limb products (each partial sum
    proven < 2^63), rounded right shifts.  Returns (C int64, err) with |C - (A@B)/2^shift| <= err (Fraction)."""
    n = A.shape[1]
    w = (63 - clog2(n)) // 2           # n * 2^(w-1) * 2^(w-1) <= 2^(2w-2+log n) <= 2^61
    LA = split_limbs(A, w); LB = split_limbs(B, w)
    acc = None; err = Fr(0); bound = 0
    for da, sa in LA:
        ma = int(np.abs(da).max())
        if ma == 0: continue
        for db, sb in LB:
            mb = int(np.abs(db).max())
            if mb == 0: continue
            if n * ma * mb >= (1 << 63) - 1: die("int64 overflow risk in limb product")
            F = da @ db                                   # exact: every partial sum <= n*ma*mb < 2^63
            s = sa + sb - shift
            if s >= 0:
                bound += n * ma * mb << s
                if bound >= TWO62: die("int64 overflow risk in accumulation")
                F = F << s
            else:
                d = -s
                if d >= 63:              # drop: |F / 2^d| <= n ma mb / 2^d < 1, accounted in err
                    err += Fr(n * ma * mb, 1 << d)
                    if acc is None: acc = np.zeros_like(F)
                    continue
                F = (F + (1 << (d - 1))) >> d             # floor(F/2^d + 1/2): error <= 1/2
                err += Fr(1, 2); bound += (n * ma * mb >> d) + 1
                if bound >= TWO62: die("int64 overflow risk in accumulation")
            acc = F if acc is None else acc + F
    if acc is None: acc = np.zeros((A.shape[0], B.shape[1]), dtype=np.int64)
    return acc, err


# ------------------------------------------------------------------ band integrals z_abk(i)
def sqrt_pow_enclosure(y, e, j):
    """y = p/2^e exact dyadic in [0,1].  Integer interval for sqrt(y)^(2j+1) * 2^G."""
    p = y
    num = p ** (2 * j + 1); sh = 2 * G - e * (2 * j + 1)
    X = num << sh if sh >= 0 else num >> (-sh)          # floor(y^(2j+1) 2^(2G))
    s = math.isqrt(X)
    return s, s + 1


def build_z(ub, L, Pz):
    """returns dict (a,b,k) -> (z_int array int64 (nu,), ) and global error bound (Fraction), at scale 2^Pz."""
    nu = len(ub) - 1
    jmax = (L + 1) // 2 + 1
    # dyadic representation of y_w = (1-u)/2 and y_v = (1+u)/2 at each boundary
    def dy(f):
        d = f.denominator; e = d.bit_length() - 1
        if d != 1 << e: die("band boundary not dyadic")
        return f.numerator, e
    Ww = [[None] * (nu + 1) for _ in range(jmax + 1)]; Wv = [[None] * (nu + 1) for _ in range(jmax + 1)]
    for t, u in enumerate(ub):
        pw, ew = dy((1 - u) / 2); pv, ev = dy((1 + u) / 2)
        for j in range(jmax + 1):
            Ww[j][t] = sqrt_pow_enclosure(pw, ew, j); Wv[j][t] = sqrt_pow_enclosure(pv, ev, j)
    zt = {}; zerr = Fr(0)
    for l in range(1, L + 1, 2):
        for s_ in range(1, l + 1, 2):          # s = a + b odd
            k = (l - s_) // 2
            for a in range(s_ + 1):
                b = s_ - a
                # polynomial (in y) R/2 = coefficients rr[j]
                rr = [0] * (jmax + 2)
                if b % 2 == 1:   # w-case: y^((b+1)/2) (1-y)^(a/2) sum_s C C (-y)^s (1-y)^(k-s)
                    e1, e2 = (b + 1) // 2, a // 2
                    for s in range(k + 1):
                        c = math.comb(k + b, k - s) * math.comb(k + a, s) * (-1) ** s
                        pe = e2 + k - s
                        for t in range(pe + 1):
                            rr[e1 + s + t] += c * math.comb(pe, t) * (-1) ** t
                else:            # v-case: y^((a+1)/2) (1-y)^(b/2) sum_s C C (-(1-y))^s y^(k-s)
                    e1, e2 = (a + 1) // 2, b // 2
                    for s in range(k + 1):
                        c = math.comb(k + b, k - s) * math.comb(k + a, s) * (-1) ** s
                        pe = e2 + s
                        for t in range(pe + 1):
                            rr[e1 + k - s + t] += c * math.comb(pe, t) * (-1) ** t
                # exact check of the normalisation: N^2 int_{-1}^1 ((1+u)/2)^a ((1-u)/2)^b P_k^(b,a)(u)^2 du/2 = 1,
                # i.e. int_0^1 y^b (1-y)^a P(y)^2 dy = den/num with P(y) = P_k^(b,a)(1-2y) (integer coefficients)
                Py = [0] * (k + 1)
                for s in range(k + 1):
                    c = math.comb(k + b, k - s) * math.comb(k + a, s) * (-1) ** s
                    for t in range(k - s + 1): Py[s + t] += c * math.comb(k - s, t) * (-1) ** t
                P2y = [0] * (2 * k + 1)
                for i1, x in enumerate(Py):
                    if x:
                        for i2, y_ in enumerate(Py): P2y[i1 + i2] += x * y_
                # int_0^1 y^(b+j) (1-y)^a dy = (b+j)! a! / (a+b+j+1)!
                nrm = sum((Fr(c * math.factorial(b + j) * math.factorial(a), math.factorial(a + b + j + 1))
                           for j, c in enumerate(P2y) if c), Fr(0))
                if nrm * (l + 1) * math.factorial(k) * math.factorial(k + a + b) != math.factorial(k + a) * math.factorial(k + b):
                    die(f"normalisation identity failed for (a,b,k)=({a},{b},{k})")
                Dn = 1
                for j in range(len(rr)):
                    if rr[j]: Dn = Dn * (2 * j + 1) // math.gcd(Dn, 2 * j + 1)
                rp = [(j, 2 * rr[j] * (Dn // (2 * j + 1))) for j in range(len(rr)) if rr[j]]
                W = Ww if b % 2 == 1 else Wv
                Fb = []
                for t in range(nu + 1):     # antiderivative at boundary t, times Dn 2^G, integer interval
                    lo = hi = 0
                    for j, c in rp:
                        wl, wh = W[j][t]
                        if c > 0: lo += c * wl; hi += c * wh
                        else: lo += c * wh; hi += c * wl
                    Fb.append((lo, hi))
                # N * 2^G enclosure
                num = (l + 1) * math.factorial(k) * math.factorial(k + a + b)
                den = math.factorial(k + a) * math.factorial(k + b)
                Nl = math.isqrt((num << (2 * G)) // den); Nh = Nl + 1
                zi = np.zeros(nu, dtype=np.int64)
                for i in range(nu):
                    if b % 2 == 1:   # J = F(w(ub[i+1])) - F(w(ub[i]))
                        Jl = Fb[i + 1][0] - Fb[i][1]; Jh = Fb[i + 1][1] - Fb[i][0]
                    else:            # J = F(v(ub[i])) - F(v(ub[i+1]))
                        Jl = Fb[i][0] - Fb[i + 1][1]; Jh = Fb[i][1] - Fb[i + 1][0]
                    pr = (Nl * Jl, Nl * Jh, Nh * Jl, Nh * Jh)
                    D = Dn << (2 * G - Pz)     # z 2^Pz = 2 * prod / (Dn 2^(2G)) * 2^Pz
                    zlo = (2 * min(pr)) // D; zhi = -((-2 * max(pr)) // D)
                    r = (zlo + zhi) // 2
                    zerr = max(zerr, Fr(max(r - zlo, zhi - r)))
                    if abs(r) >= 1 << 62: die("z overflow")
                    zi[i] = r
                zt[(a, b, k)] = zi
    return zt, zerr


# ------------------------------------------------------------------ the I integral
def U_coeffs(n):
    a, b = [Fr(1)], [Fr(0), Fr(2)]
    if n == 0: return a
    for _ in range(n - 1):
        c = [Fr(0)] + [2 * x for x in b]
        for i, x in enumerate(a): c[i] -= x
        a, b = b, c
    return b


def jitter(beta, L):
    import sympy
    qc = [Fr(0)] * (L + 1)
    for l, bl in beta.items():
        for k, c in enumerate(U_coeffs(l)): qc[k] += bl * c
    while len(qc) > 1 and qc[-1] == 0: qc.pop()
    # exact check of the Funk-Hecke/closed forms: (2/pi) int_{-1}^1 q U_l sqrt(1-t^2) = beta_l, moments Catalan/4^n
    def mom(j):
        if j % 2: return Fr(0)
        n = j // 2; return Fr(math.comb(2 * n, n), (n + 1) * 4 ** n)
    for l in range(0, L + 1):
        Ul = U_coeffs(l); s = Fr(0)
        for i, x in enumerate(qc):
            if x:
                for j, y in enumerate(Ul):
                    if y: s += x * y * mom(i + j)
        if s != beta.get(l, Fr(0)): die(f"orthogonality identity failed at l={l}")
    X = beta.get(1, Fr(0)) / 2
    # antiderivative: q odd => q(t) sqrt(1-t^2) dt = - sum_n q_{2n+1} (1-s^2)^n s^2 ds, s = sqrt(1-t^2)
    # F(t) := int_0^t q sqrt(1-t^2) = H(1) - H(s(t)),  H(s) = sum_n q_{2n+1} sum_r C(n,r)(-1)^r s^(2r+3)/(2r+3) = s^3 h(s^2)
    if any(qc[k] for k in range(0, len(qc), 2)): die("q not odd")
    h = {}
    for k in range(1, len(qc), 2):
        n = (k - 1) // 2
        for r in range(n + 1):
            h[r] = h.get(r, Fr(0)) + qc[k] * math.comb(n, r) * (-1) ** r / (2 * r + 3)
    old = iv.prec; iv.prec = 1000
    def hval(y):   # exact rational
        return sum((c * y ** r for r, c in h.items()), Fr(0))
    H1 = ivfr(hval(Fr(1)))
    def F(t):
        y = 1 - t * t
        s = iv.sqrt(ivfr(y)) if y > 0 else iv.mpf(0)
        return H1 - s * ivfr(y) * ivfr(hval(y))
    def q_iv(a, b):
        x = ivfr(a) + (ivfr(b) - ivfr(a)) * iv.mpf([0, 1]) if a != b else ivfr(a)   # outward-rounded hull of [a, b]
        acc = iv.mpf(0)
        for c in reversed(qc): acc = acc * x + ivfr(c)
        return acc
    xs = sympy.Symbol("x"); den = 1
    for c in qc: den = den * c.denominator // math.gcd(den, c.denominator)
    poly = sympy.Poly([int(c * den) for c in reversed(qc)], xs)
    ivs = poly.intervals(inf=0, sup=1, eps=sympy.Rational(1, 10 ** 30))
    ivs = sorted((Fr(int(sympy.fraction(a)[0]), int(sympy.fraction(a)[1])),
                  Fr(int(sympy.fraction(b)[0]), int(sympy.fraction(b)[1]))) for (a, b), mult in ivs)
    for (a1, b1), (a2, b2) in zip(ivs[:-1], ivs[1:]):
        if not b1 < a2: die("root isolating intervals overlap")
    tot = iv.mpf(0); prev = Fr(0); segs = 0
    for a_, b_ in ivs:
        a_, b_ = max(a_, Fr(0)), min(b_, Fr(1))
        if a_ > prev:
            d = F(a_) - F(prev); tot += iv.mpf([0, max(abs(d.a), abs(d.b))]); segs += 1
        if b_ > a_:
            m = q_iv(a_, b_); tot += iv.mpf([0, max(abs(m.a), abs(m.b))]) * ivfr(b_ - a_)   # sqrt(1-t^2) <= 1
        prev = max(prev, b_)
    if prev < 1:
        d = F(Fr(1)) - F(prev); tot += iv.mpf([0, max(abs(d.a), abs(d.b))]); segs += 1
    Iiv = 4 * tot / iv.pi
    I_up = iv_up_to_fr(Iiv)     # outward: exact upper endpoint at iv.prec=1000
    # tight lower enclosure (for reporting only): sum of |F| differences on sign-constant segments
    iv.prec = old
    return qc, X, I_up, len(ivs), segs


# ------------------------------------------------------------------ main
def load(cdir):
    try:
        meta = json.load(open(f"{cdir}/certificate.json"))
        data = np.load(f"{cdir}/signs.npz")
        SA, SB = data["A"], data["B"]
    except Exception as e:
        die(f"cannot read certificate: {e!r}")
    try:
        L, nu, n1, n2 = (int(meta[k]) for k in ("L", "nu", "n1", "n2"))
        for k in ("L", "nu", "n1", "n2"):
            if not isinstance(meta[k], int): die(f"{k} not an integer")
        if L < 1 or nu < 1 or n1 < 2 or n2 < 2: die("bad sizes")
        if n1 % 2 or n2 % 2: die("n1 and n2 must be even")
        ub = [Fr(float.fromhex(h)) for h in meta["ub_hex"]]
        w = [Fr(s) for s in meta["weights"]]
        beta = {}
        for ls, s in meta["beta"].items():
            l = int(ls)
            if str(l) != ls.strip(): die("bad beta key")
            if l in beta: die("duplicate beta key")
            beta[l] = Fr(s)
        KR = Fr(meta["krivine_upper"]); claim = Fr(meta["claim"])
    except Reject:
        raise
    except Exception as e:
        die(f"malformed certificate.json: {e!r}")
    if len(ub) != nu + 1 or ub[0] != 1 or ub[-1] != -1 or any(ub[i + 1] >= ub[i] for i in range(nu)):
        die("ub must be strictly decreasing from 1 to -1 with nu+1 entries")
    if any(l % 2 == 0 or l < 1 or l > L for l in beta): die("beta entries must be on odd l <= L")
    K = len(w)
    if K < 1: die("no strategy pairs")
    shp = (K, nu, n1 // 2, n2)
    if SA.shape != shp or SB.shape != shp: die(f"sign array shape {SA.shape}/{SB.shape} != {shp}")
    if not (np.issubdtype(SA.dtype, np.integer) and np.issubdtype(SB.dtype, np.integer)): die("signs not integer")
    if not (np.all(np.abs(SA.astype(np.int64)) == 1) and np.all(np.abs(SB.astype(np.int64)) == 1)): die("signs must be +-1")
    return L, nu, n1, n2, ub, w, beta, KR, claim, SA.astype(np.int8), SB.astype(np.int8)


def main(cdir, dump=None, chunk=16, quiet=False):
    T0 = time.time()
    log = (lambda *a: None) if quiet else (lambda *a: print(*a, flush=True))
    L, nu, n1, n2, ub, w, beta, KR, claim, SA, SB = load(cdir)
    K = len(w); h1 = n1 // 2
    kr_iv = iv.pi / (2 * iv.log(1 + iv.sqrt(2)))
    if not ivfr(KR).a >= kr_iv.b: die("krivine_upper is not >= pi/(2 ln(1+sqrt2))")
    if claim <= 0: die("claim must be positive")
    log(f"certificate: L={L}, K={K}, cells {nu} x {n1}/2 x {n2}, claim {claim} = {float(claim):.10f}")
    M1, M2 = L + 1, 2 * L + 1
    odd = list(range(1, L + 1, 2))

    # ---- jitter polynomial first (cheap)
    qc, X, I_up, nroots, nsegs = jitter(beta, L)
    if X <= 0: die("X not positive")
    Q = {l: beta.get(l, Fr(0)) / (l + 1) for l in odd}
    log(f"  jitter: X = {X} = {float(X):.12f}, I <= {float(I_up):.15f} ({nroots} root intervals) ({time.time()-T0:.1f}s)")

    # ---- fixed-point scales
    P2 = 55 - clog2(n2)                       # xi2 table scale: |Pc| <= n2 (2^P2 + 1) < 2^56
    P1 = 54                                   # xi1 table scale
    SD = 55 - clog2(h1 * n2) - 1              # D scale: |D| <= h1 n2
    Pz = 54                                   # z scale: |z| <= 2
    Sa = 61 - clog2(2 * h1 * n2) - 1          # ahat scale: |ahat| <= sum|z| |D| <= 2 h1 n2 (+err)
    # ---- trig tables cos/sin(2 pi r / n), rounded, with error eps
    def trig(n, P):
        c = np.zeros(n, dtype=np.int64); s = np.zeros(n, dtype=np.int64); e = Fr(0)
        for r in range(n):
            th = 2 * iv.pi * r / n
            rc, ec = iv_round(iv.cos(th), P); rs, es = iv_round(iv.sin(th), P)
            c[r], s[r] = rc, rs; e = max(e, ec, es)
        return c, s, e
    c1, s1, eps1 = trig(n1, P1); c2, s2, eps2 = trig(n2, P2)
    # stage-1 table: cols m2 = -L..L, value exp(-2 pi i m2 j2 / n2) = cos - i sin
    j2 = np.arange(n2); m2v = np.arange(-L, L + 1)
    idx2 = np.mod(np.outer(j2, m2v), n2)
    T2 = np.concatenate([c2[idx2], -s2[idx2]], axis=1)          # (n2, 2 M2)
    j1 = np.arange(h1); m1v = np.arange(0, L + 1)
    idx1 = np.mod(np.outer(m1v, j1), n1)
    Lft = np.concatenate([c1[idx1], s1[idx1]], axis=1)          # (M1, 2 h1): Re = C Pc + S Ps, Im = C Ps - S Pc
    # ---- |C(m)|^2 at scale 2^GR (integer intervals)
    def csq(m, n):
        if m % n == 0 and m != 0: return (0, 0)
        if m == 0: x = iv.mpf(1) / (n * n)
        else: x = iv.sin(iv.pi * m / n) ** 2 / (iv.pi * m) ** 2
        return iv_int_interval(x, GR)
    C1 = [csq(m, n1) for m in range(M1)]; C2 = [csq(m, n2) for m in range(M1)]
    log(f"  tables enclosed (eps1={float(eps1):.3f}, eps2={float(eps2):.3f} units) ({time.time()-T0:.1f}s)")

    # ---- band integrals
    zt, zerr = build_z(ub, L, Pz)
    zsum = max(int(np.abs(z).sum()) for z in zt.values())
    if zsum > 2 ** (Pz + 1) + 2 ** 20: die("sum|z| larger than the a-priori bound 2")
    groups = {}                                   # (a,b) -> list of k
    for (a, b, k) in zt: groups.setdefault((a, b), []).append(k)
    for g in groups.values(): g.sort()
    Zmat = {ab: np.stack([zt[(ab[0], ab[1], k)] for k in ks]) for ab, ks in groups.items()}
    log(f"  band integrals for {len(zt)} (a,b,k) triples, z error <= {float(zerr):.3f} units ({time.time()-T0:.1f}s)")

    # ---- a-priori error accounting (all in integer units of the respective scale)
    maxP = n2 * ((1 << P2) + int(math.ceil(eps2)))            # |Pc_int|, |Ps_int|
    eP = n2 * eps2                                              # |P_int - 2^P2 P_true|
    eD_pre = eps1 * 2 * h1 * maxP + 2 * h1 * (1 << P1) * eP     # units 2^-(P1+P2)
    shift2 = P1 + P2 - SD
    # eD = eD_pre / 2^shift2 + rounding (added once known)
    # ---- coefficients
    def coeffs(S_chunk):
        ns = S_chunk.shape[0]
        S = S_chunk.astype(np.int64).reshape(ns * nu * h1, n2)
        if n2 * (1 << 0) * int(np.abs(T2).max()) >= 1 << 63: die("overflow stage 1")
        P = S @ T2                                   # exact: |sum| <= n2 max|T2| < 2^63
        P = P.reshape(ns, nu, h1, 2, M2)
        Pc = P[:, :, :, 0, :].transpose(2, 0, 1, 3).reshape(h1, -1)
        Ps = P[:, :, :, 1, :].transpose(2, 0, 1, 3).reshape(h1, -1)
        if max(int(np.abs(Pc).max()), int(np.abs(Ps).max())) > maxP: die("stage-1 bound violated")
        Dre, r1 = imatmul(Lft, np.concatenate([Pc, Ps], axis=0), shift2)
        Dim, r2 = imatmul(Lft, np.concatenate([Ps, -Pc], axis=0), shift2)
        del P, Pc, Ps
        eD = eD_pre / (1 << shift2) + max(r1, r2)
        Dre = Dre.reshape(M1, ns, nu, M2); Dim = Dim.reshape(M1, ns, nu, M2)
        if max(int(np.abs(Dre).max()), int(np.abs(Dim).max())) > h1 * n2 * (1 << SD) + eD + 1: die("D bound violated")
        out = {}; ea = Fr(0)
        shift3 = Pz + SD - Sa
        for (a, b), Z in Zmat.items():
            m2s = [b] if a == 0 else ([b, -b] if b > 0 else [0])
            cols = [m2 + L for m2 in m2s]
            sel = np.concatenate([Dre[a][:, :, cols], Dim[a][:, :, cols]], axis=2)     # (ns, nu, 2*nm2)
            B_ = sel.transpose(1, 0, 2).reshape(nu, -1)
            R, re = imatmul(Z, B_, shift3)
            zs = int(np.abs(Z).sum(axis=1).max())
            e = (eD * zs + zerr * nu * h1 * n2 * (1 << SD)) / (1 << shift3) + re
            ea = max(ea, e)
            out[(a, b)] = R.reshape(len(groups[(a, b)]), ns, 2, len(m2s))           # [k, strat, re/im, m2]
        return out, eD, ea

    # ---- c_l per pair (exact integer assembly)
    keys = sorted(groups)
    rho = {}
    for (a, b) in keys:
        p = C1[a]; q = C2[b]; rho[(a, b)] = (p[0] * q[0], p[1] * q[1])        # nonnegative intervals, scale 2^(2GR)
    cl = []; EA = Fr(0); ED = Fr(0)
    den = Fr(1, 1 << (2 * Sa + 2 * GR))
    for k0 in range(0, K, chunk):
        k1 = min(K, k0 + chunk)
        ca, eDa, eaa = coeffs(SA[k0:k1]); cb, eDb, eab = coeffs(SB[k0:k1])
        DEBUG["ca"] = ca; DEBUG["Sa"] = Sa
        ea = max(eaa, eab); EA = max(EA, ea); ED = max(ED, eDa, eDb)
        ei = math.ceil(ea)
        for kk in range(k1 - k0):
            lo = {l: 0 for l in odd}; hi = {l: 0 for l in odd}
            for (a, b) in keys:
                A_ = ca[(a, b)][:, kk].astype(object); B_ = cb[(a, b)][:, kk].astype(object)  # (nk, 2, nm2)
                Pm = (A_ * B_).sum(axis=(1, 2))
                E = ((np.abs(A_) * ei + np.abs(B_) * ei + ei * ei)).sum(axis=(1, 2))
                rl, rh = rho[(a, b)]
                for t, k in enumerate(groups[(a, b)]):
                    l = a + b + 2 * k
                    plo, phi = Pm[t] - E[t], Pm[t] + E[t]
                    lo[l] += 2 * (rl * plo if plo >= 0 else rh * plo)
                    hi[l] += 2 * (rh * phi if phi >= 0 else rl * phi)
            cl.append({l: (lo[l] * den, hi[l] * den) for l in odd})
        log(f"  pairs {k1}/{K}: c_1 in [{float(cl[k0][1][0]):.13f}, {float(cl[k0][1][1]):.13f}] "
            f"(eD={float(ED):.2f}, ea={float(EA):.2f} units) ({time.time()-T0:.1f}s)")

    # ---- weighted sums, final test (exact rationals)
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
    sw = sum(abs(x) for x in w)
    resid = KR * sum(abs(Q[l]) * rabs[l] for l in rabs)
    W = I_up * sw + resid
    bound = W / (X * v_lo)
    res = dict(v_lo=v_lo, v_hi=v_hi, X=X, I_up=I_up, sumw=sw, resid=resid, bound=bound, claim=claim,
               cl=cl, time=time.time() - T0, eD=ED, ea=EA, L=L, K=K)
    log(f"  v in [{float(v_lo):.15f}, {float(v_hi):.15f}]  (width {float(v_hi - v_lo):.2e})")
    log(f"  sum|w| = {float(sw):.15f}, residual term K_R sum|Q_l r_l| <= {float(resid):.6e}")
    log(f"  certified: K_G(4) <= W/(X v) <= {float(bound):.13f}   (claim {float(claim):.13f})")
    if dump:
        json.dump({"cl": [{str(l): [float(x[0]), float(x[1])] for l, x in d.items()} for d in cl],
                   "bound": float(bound)}, open(dump, "w"))
    if bound <= claim:
        res["verdict"] = "ACCEPT"
    else:
        res["verdict"] = "REJECT"; res["reason"] = f"computed bound {float(bound):.13f} exceeds claim {float(claim):.13f}"
    return res


if __name__ == "__main__":
    args = sys.argv[1:]
    dump = None
    if "--dump" in args:
        i = args.index("--dump"); dump = args[i + 1]; del args[i:i + 2]
    try:
        r = main(args[0], dump)
    except Reject as e:
        print("REJECT:", e); sys.exit(1)
    except Exception as e:                      # anything unexpected is a rejection, never an acceptance
        print("REJECT: internal error / malformed input:", repr(e)); sys.exit(1)
    if r["verdict"] == "ACCEPT":
        print(f"ACCEPT: K_G(4) <= {r['claim']}  ({r['time']:.1f}s)"); sys.exit(0)
    print("REJECT:", r["reason"]); sys.exit(1)
