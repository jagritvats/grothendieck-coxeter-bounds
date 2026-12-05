"""Independent rigorous verifier for S^3 (K_G(4)) band-limited jitter certificates (STATEMENT3.md / FORMAT3.md).

Arithmetic: python-flint only for every quantity entering the decision (exact fmpq/fmpz/fmpq_poly, Arb balls).
numpy is used only for EXACT integer bookkeeping (sign sums; float32/int64 arithmetic on integers far below
2^24 resp. 2^63, hence exact) -- never for an irrational value.

Mathematics (derived and validated in mathcheck_float.py, selftest_s3.py):
  Y_{m1,m2,k} = N cos^b(eta) sin^a(eta) P_k^{(a,b)}(u) e^{i(m1 xi1 + m2 xi2)},  a=|m2|, b=|m1|, u=cos 2eta,
  l = a+b+2k, N^2 = (l+1) k!(k+a+b)!/((k+a)!(k+b)!).  Orthonormal in L^2(dmu); sum_m Y(x)conj Y(y)=(l+1)U_l(x.y).
  For odd l exactly one of a,b is odd, so the u-integrand is sqrt(1+-u) * rational polynomial: exact
  antiderivative sqrt(s) H(s), s = 1+-u, only sqrt(s_endpoint) enclosed in Arb.
  xi-cell integral: (1/2pi) int e^{-i m xi} = i(alpha^{j+1}-alpha^j)/(2 pi m), alpha = e^{-2 pi i m/n}  (m != 0),
  1/n (m = 0).  Hence sum_cells s * E1 * E2 = pf1 pf2 * sum_r B[r] zeta_N^{-r} with EXACT integer bucket sums B.
  Antipodal cells (j1+n1/2, j2+n2/2) contribute the same as the stored ones for odd l (factor 2).
  c_l = sum_m a conj b = sum_{half set} 2 Re(a_m conj b_m)  (Y_{-m} = conj Y_m), and the unimodular part of
  pf1 pf2 cancels in a_m conj b_m.

Usage:  python verify2s3.py CERTDIR [CERTDIR ...]   (exit code 1 if any certificate is rejected)
"""
import json, re, sys, time, math
import numpy as np
from flint import arb, arb_mat, arb_poly, fmpq, fmpq_poly, fmpz, fmpz_mat, fmpz_poly, ctx

BAND_PREC = 768     # band (u) integrals
MAT_PREC = 256      # harmonic coefficients and c_l
I_PREC = 1024       # |q| integral
FP_LIMB = 29        # fixed-point limb size (bits)
FP_BITS = 3 * FP_LIMB


class Reject(Exception):
    pass


# ---------------------------------------------------------------- parsing / validation
_RAT = re.compile(r'^[+-]?\d+(/\d+)?$')


def parse_rat(x, what):
    if isinstance(x, bool):
        raise Reject(f'{what}: boolean is not a rational')
    if isinstance(x, int):
        return fmpq(x)
    if not isinstance(x, str) or not _RAT.match(x.strip()):
        raise Reject(f'{what}: not an exact rational string: {x!r}')
    s = x.strip()
    if '/' in s:
        p, q = s.split('/')
        if int(q) == 0:
            raise Reject(f'{what}: zero denominator')
        return fmpq(int(p), int(q))
    return fmpq(int(s))


def _no_dup(pairs):
    d = {}
    for k, v in pairs:
        if k in d:
            raise Reject(f'duplicate JSON key {k!r}')
        d[k] = v
    return d


def as_int(x, what, lo=1):
    if isinstance(x, bool) or not isinstance(x, int) or x < lo:
        raise Reject(f'{what}: must be an integer >= {lo}, got {x!r}')
    return x


def hexfloat_to_fmpq(s):
    if not isinstance(s, str):
        raise Reject('ub_hex entry not a string')
    try:
        f = float.fromhex(s)
    except ValueError:
        raise Reject(f'ub_hex entry not a hex float: {s!r}')
    if f != f or f in (float('inf'), float('-inf')):
        raise Reject('ub_hex entry not finite')
    n, d = f.as_integer_ratio()
    return fmpq(n, d)


def load_cert(d, arrays=None):
    with open(f'{d}/certificate.json', 'r', encoding='utf-8') as f:
        c = json.load(f, object_pairs_hook=_no_dup)
    for key in ('L', 'nu', 'n1', 'n2', 'ub_hex', 'weights', 'beta', 'krivine_upper', 'claim'):
        if key not in c:
            raise Reject(f'missing key {key}')
    L = as_int(c['L'], 'L')
    nu = as_int(c['nu'], 'nu')
    n1 = as_int(c['n1'], 'n1', 2)
    n2 = as_int(c['n2'], 'n2', 2)
    if n1 % 2 or n2 % 2:
        raise Reject(f'n1={n1}, n2={n2} must both be even')
    ubh = c['ub_hex']
    if not isinstance(ubh, list) or len(ubh) != nu + 1:
        raise Reject(f'ub_hex must be a list of nu+1={nu + 1} entries')
    ub = [hexfloat_to_fmpq(s) for s in ubh]
    if ub[0] != 1 or ub[-1] != -1:
        raise Reject('ub must start at exactly 1.0 and end at exactly -1.0')
    for i in range(nu):
        if not ub[i] > ub[i + 1]:
            raise Reject(f'ub not strictly decreasing at index {i}')
    Wl = c['weights']
    if not isinstance(Wl, list) or len(Wl) == 0:
        raise Reject('weights must be a non-empty list')
    w = [parse_rat(x, f'weight[{i}]') for i, x in enumerate(Wl)]
    K = len(w)
    Bd = c['beta']
    if not isinstance(Bd, dict):
        raise Reject('beta must be a dict')
    beta = {}
    for k, x in Bd.items():
        if not isinstance(k, str) or not re.match(r'^[1-9]\d*$', k):
            raise Reject(f'beta key not a canonical positive integer: {k!r}')
        l = int(k)
        if l % 2 == 0:
            raise Reject(f'beta entry on even l={l}')
        if l > L:
            raise Reject(f'beta entry on l={l} > L={L}')
        beta[l] = parse_rat(x, f'beta[{l}]')
    KR = parse_rat(c['krivine_upper'], 'krivine_upper')
    claim = parse_rat(c['claim'], 'claim')
    if not claim > 0:
        raise Reject('claim must be positive')
    if arrays is None:
        with np.load(f'{d}/signs.npz', allow_pickle=False) as z:
            if 'A' not in z.files or 'B' not in z.files:
                raise Reject('signs.npz must contain arrays A and B')
            A = z['A']
            Bs = z['B']
    else:
        A, Bs = arrays
    shape = (K, nu, n1 // 2, n2)
    for name, arr in (('A', A), ('B', Bs)):
        if arr.dtype != np.int8:
            raise Reject(f'{name} has dtype {arr.dtype}, expected int8')
        if arr.shape != shape:
            raise Reject(f'{name} has shape {arr.shape}, expected (K, nu, n1/2, n2) = {shape}')
        if not np.all((arr == 1) | (arr == -1)):
            raise Reject(f'{name} contains values other than +-1')
    return dict(L=L, nu=nu, n1=n1, n2=n2, ub=ub, w=w, K=K, beta=beta, KR=KR, claim=claim, A=A, B=Bs)


# ---------------------------------------------------------------- exact helpers
def arb_upper_q(x):
    """Exact rational >= every point of the ball x."""
    u = x.upper()
    if not u.rad() == 0:
        raise RuntimeError('upper endpoint not exact')
    m, e = u.mid().man_exp()
    m, e = int(m), int(e)
    return fmpq(m * 2 ** e) if e >= 0 else fmpq(m, 2 ** (-e))


def arb_lower_q(x):
    return -arb_upper_q(-x)


def binom(n, k):
    if k < 0 or k > n:
        return 0
    return math.comb(n, k)


def cheb_u_list(L):
    """U_0..U_L as exact fmpq_poly via U_{n+1} = 2t U_n - U_{n-1}."""
    U = [fmpq_poly([1]), fmpq_poly([0, 2])]
    while len(U) <= L:
        U.append(fmpq_poly([0, 2]) * U[-1] - U[-2])
    return U[:L + 1]


def sqrt_weight_antideriv(p):
    """Exact (d0, h) with d/dt[-d0 acos t - sqrt(1-t^2) h(t)] = sqrt(1-t^2) p(t);
    equivalently d0 + t h - (1-t^2) h' = (1-t^2) p.  Verified exactly."""
    if p == 0:
        return fmpq(0), fmpq_poly([0])
    r = fmpq_poly([1, 0, -1]) * p
    rc = r.coeffs()
    D = r.degree()
    h = [fmpq(0)] * (D + 2)
    # coefficient of t^j (j>=1) in t h - (1-t^2) h' :  h_{j-1} - (j+1) h_{j+1} + (j-1) h_{j-1} = j h_{j-1} - (j+1) h_{j+1}
    for j in range(D, 0, -1):
        h[j - 1] = (rc[j] + (j + 1) * h[j + 1]) / j
    d0 = rc[0] + h[1]
    hp = fmpq_poly(h[:max(D, 1)])
    chk = fmpq_poly([d0]) + fmpq_poly([0, 1]) * hp - fmpq_poly([1, 0, -1]) * hp.derivative()
    if chk != r:
        raise RuntimeError('sqrt-weight antiderivative construction failed')
    return d0, hp


def weighted_integral_m1_1(p):
    """Exact value of (2/pi) int_{-1}^1 p(t) sqrt(1-t^2) dt  (= 2 d0, since acos(-1)=pi, acos(1)=0)."""
    d0, _ = sqrt_weight_antideriv(p)
    return 2 * d0


# ---------------------------------------------------------------- jitter polynomial
def q_poly(beta, L):
    U = cheb_u_list(max(L, 1))
    q = fmpq_poly([0])
    for l, b in beta.items():
        q += b * U[l]
    return q, U


def sgn_exact(g, t):
    v = g(t)
    return 0 if v == 0 else (1 if v > 0 else -1)


def I_enclosure(q):
    """Rigorous ball for I = (4/pi) int_0^1 |q(t)| sqrt(1-t^2) dt.
    Roots of q in (0,1): FLINT certified complex root isolation (real roots have exactly zero imaginary part),
    brackets refined by exact rational bisection, distinct-root count cross-checked with sympy's exact
    real-root counting.  Between consecutive odd-multiplicity roots q has constant sign, so the piece equals
    |F(r_{j+1}) - F(r_j)| with F the exact sqrt-weight antiderivative, evaluated on balls containing the roots."""
    old = ctx.prec
    ctx.prec = 300
    c = q.coeffs()
    k0 = 0
    while c[k0] == 0:
        k0 += 1
    g = fmpq_poly(c[k0:])                      # q = t^k0 g, g(0) != 0
    gz = g.numer()
    if fmpq_poly(gz) / g.denom() != g:
        raise RuntimeError('numerator extraction failed')
    real_in = []
    for r, mult in gz.complex_roots():
        if not r.imag.is_zero():
            continue                               # certified nonreal
        x = r.real
        if x.upper() < 0 or x.lower() > 1:
            continue
        if x.contains(0):
            raise RuntimeError('root ball contains 0 although g(0) != 0')
        if x.contains(1):
            if g(fmpq(1)) == 0:
                continue                           # root exactly at the endpoint 1
            raise RuntimeError('root ball straddles 1; increase precision')
        real_in.append((arb_lower_q(x), arb_upper_q(x), mult))
    real_in.sort()
    brackets = []
    for lo, hi, mult in real_in:
        sl, sh = sgn_exact(g, lo), sgn_exact(g, hi)
        if mult % 2 == 0:
            if sl != sh or sl == 0:
                raise RuntimeError('even-multiplicity root shows a sign change')
            continue
        if sl == 0 or sh == 0 or sl == sh:
            raise RuntimeError('odd-multiplicity root bracket has no strict sign change')
        while hi - lo > fmpq(1, 2 ** 400):
            mid = (lo + hi) / 2
            sm = sgn_exact(g, mid)
            if sm == 0:
                lo = hi = mid
                break
            if sm == sl:
                lo = mid
            else:
                hi = mid
        brackets.append((lo, hi))
    for a in range(len(brackets) - 1):
        if not brackets[a][1] < brackets[a + 1][0]:
            raise RuntimeError('overlapping root brackets')
    n_distinct_flint = len(real_in)
    n_distinct_sympy = sympy_root_count(g)
    if n_distinct_flint != n_distinct_sympy:
        raise RuntimeError(f'root count mismatch FLINT {n_distinct_flint} vs sympy {n_distinct_sympy}')
    ctx.prec = I_PREC
    d0, h = sqrt_weight_antideriv(q)
    hpoly = arb_poly([arb(cc) for cc in h.coeffs()])
    ad0 = arb(d0)

    def F(t):
        return -(ad0 * t.acos()) - (1 - t * t).sqrt() * hpoly(t)

    pts = [arb(0)] + [arb((lo + hi) / 2, (hi - lo) / 2) for lo, hi in brackets] + [arb(1)]
    Fv = [F(p) for p in pts]
    S = arb(0)
    for a in range(len(Fv) - 1):
        S += abs(Fv[a + 1] - Fv[a])
    I = 4 * S / arb.pi()
    ctx.prec = old
    return I, len(brackets), n_distinct_flint


def sympy_root_count(g):
    """Distinct real roots of g in the open interval (0,1), exact (sympy)."""
    import sympy as sp
    t = sp.symbols('t')
    expr = sum(sp.Rational(int(cc.p), int(cc.q)) * t ** i for i, cc in enumerate(g.coeffs()))
    P = sp.Poly(expr, t)
    sqf = sp.Poly(sp.quo(P, sp.gcd(P, P.diff(t))), t)
    n = sqf.count_roots(0, 1)
    n -= (1 if sqf.eval(0) == 0 else 0) + (1 if sqf.eval(1) == 0 else 0)
    return n


def krivine_ok(KR):
    old = ctx.prec
    ctx.prec = 300
    kk = arb.pi() / (2 * (1 + arb(2).sqrt()).log())
    d = arb(KR) - kk
    ctx.prec = old
    if d > 0:
        return True, kk
    if d < 0:
        return False, kk
    raise RuntimeError('cannot decide krivine_upper vs constant at 300 bits')


# ---------------------------------------------------------------- band (u) integrals
_BAND_CACHE = {}


def jacobi_in_s(k, a, b, case):
    """P_k^{(a,b)}(x) as exact fmpq_poly in s, with x = s-1 (case 'p', s=1+u) or x = 1-s (case 'm', s=1-u).
    Explicit formula P_k = sum_t C(k+a,k-t) C(k+b,t) ((x-1)/2)^t ((x+1)/2)^(k-t)."""
    if case == 'p':
        xm, xp = fmpq_poly([-1, fmpq(1, 2)]), fmpq_poly([0, fmpq(1, 2)])       # (s-2)/2, s/2
    else:
        xm, xp = fmpq_poly([0, fmpq(-1, 2)]), fmpq_poly([1, fmpq(-1, 2)])      # -s/2, (2-s)/2
    P = fmpq_poly([0])
    for t in range(k + 1):
        P += binom(k + a, k - t) * binom(k + b, t) * xm ** t * xp ** (k - t)
    return P


def band_matrix(a, b, L, ub):
    """For a=|m2|, b=|m1| (a+b odd): rows kJ = 0..(L-a-b)//2 (l = a+b+2kJ), columns = u-bands i.
    Entry = N int_{ub[i+1]}^{ub[i]} (1/2) cos^b(eta) sin^a(eta) P_kJ^{(a,b)}(u) du  (cos^2 eta=(1+u)/2).
    Returns (ls, arb_mat, rowabs) with rowabs[j] = sum_i |entry| (ball)."""
    key = (a, b, L, tuple(ub))
    if key in _BAND_CACHE:
        return _BAND_CACHE[key]
    old = ctx.prec
    ctx.prec = BAND_PREC
    nu = len(ub) - 1
    if b % 2 == 1 and a % 2 == 0:
        case = 'p'
        svals = [1 + x for x in ub]
    elif a % 2 == 1 and b % 2 == 0:
        case = 'm'
        svals = [1 - x for x in ub]
    else:
        raise RuntimeError('a+b must be odd')
    sq = [arb(s).sqrt() for s in svals]
    two_m_s = fmpq_poly([2, -1])
    s_poly = fmpq_poly([0, 1])
    ls, rows = [], []
    for kJ in range(0, (L - a - b) // 2 + 1):
        l = a + b + 2 * kJ
        Nsq = fmpq((l + 1) * math.factorial(kJ) * math.factorial(kJ + a + b),
                   math.factorial(kJ + a) * math.factorial(kJ + b))
        C = arb(Nsq / fmpq(2 ** (a + b))).sqrt() / 2          # (1/2) N 2^{-(a+b)/2}
        J = jacobi_in_s(kJ, a, b, case)
        if case == 'p':     # (1+u)^{b/2} (1-u)^{a/2} = sqrt(s) s^{(b-1)/2} (2-s)^{a/2}
            p = s_poly ** ((b - 1) // 2) * two_m_s ** (a // 2) * J
        else:               # (1-u)^{a/2} (1+u)^{b/2} = sqrt(s) s^{(a-1)/2} (2-s)^{b/2}
            p = s_poly ** ((a - 1) // 2) * two_m_s ** (b // 2) * J
        pc = p.coeffs()
        H = fmpq_poly([0] + [fmpq(2, 2 * j + 3) * pc[j] for j in range(len(pc))])
        if H / 2 + s_poly * H.derivative() != s_poly * p:     # d/ds[sqrt(s) H] = sqrt(s) p
            raise RuntimeError('band antiderivative check failed')
        Hv = [H(s) for s in svals]                              # exact rationals
        Gv = [sq[i] * arb(Hv[i]) for i in range(nu + 1)]
        if case == 'p':     # u from ub[i+1] to ub[i] <-> s from s[i+1] to s[i]
            row = [C * (Gv[i] - Gv[i + 1]) for i in range(nu)]
        else:               # s = 1-u reverses orientation
            row = [C * (Gv[i + 1] - Gv[i]) for i in range(nu)]
        ls.append(l)
        rows.append(row)
    ctx.prec = MAT_PREC
    M = arb_mat(len(rows), nu)
    rowabs = []
    for j, row in enumerate(rows):
        s = arb(0)
        for i, x in enumerate(row):
            M[j, i] = x
            s += abs(x)
        rowabs.append(s)
    ctx.prec = old
    _BAND_CACHE[key] = (ls, M, rowabs)
    return _BAND_CACHE[key]


# ---------------------------------------------------------------- phases (exact integer bucket sums)
def phase_limbs(N):
    """Fixed-point cos/sin(2 pi r/N), r<N, scaled by 2^FP_BITS, rounded; |err| <= 2^-FP_BITS certified.
    Returns int64 array (N, 6): limbs (hi, mid, lo) of cos then of sin, value = hi 2^58 + mid 2^29 + lo."""
    old = ctx.prec
    ctx.prec = 300
    out = np.zeros((N, 6), dtype=np.int64)
    scale = 2 ** FP_BITS
    tol = arb(fmpq(1, scale))
    for r in range(N):
        for col, fn in ((0, arb.cos_pi_fmpq), (3, arb.sin_pi_fmpq)):
            v = fn(fmpq(2 * r, N))
            m, e = (v * scale).mid().man_exp()
            m, e = int(m), int(e)
            iv = m << e if e >= 0 else ((m + (1 << (-e - 1))) >> (-e))   # midpoint rounded to nearest
            if not abs(arb(fmpq(iv, scale)) - v) < tol:
                raise RuntimeError('fixed-point phase rounding not certified')
            hi = iv >> (2 * FP_LIMB)
            rem = iv - (hi << (2 * FP_LIMB))
            mid, lo = rem >> FP_LIMB, rem & ((1 << FP_LIMB) - 1)
            assert (hi << (2 * FP_LIMB)) + (mid << FP_LIMB) + lo == iv and abs(hi) <= 2 ** FP_LIMB
            out[r, col:col + 3] = (hi, mid, lo)
    ctx.prec = old
    return out


def half_set_pairs(L):
    """(m1, m2) with |m1|+|m2| odd <= L and (m2 > 0 or (m2 == 0 and m1 > 0)); grouped by m2."""
    by_m2 = {}
    for m2 in range(0, L + 1):
        lst = []
        for m1 in range(-(L - m2), L - m2 + 1):
            if (abs(m1) + m2) % 2 == 1 and (m2 > 0 or m1 > 0):
                lst.append(m1)
        if lst:
            by_m2[m2] = lst
    return by_m2


def bucket_transform(S, L, n1, n2, by_m2):
    """S: int8 (Kc, nu, n1/2, n2) stored signs.  Yields (m1, m2, Bint (N, Kc*nu) int64, wt) where, for row
    index (k, i) of the cells of band i of strategy k,
      sum_{stored cells} s * E1_{m1}(j1) E2_{m2}(j2) = pf1 pf2 sum_r Bint[r, (k,i)] zeta_N^{-r}   EXACTLY,
    and sum_r |Bint[r, .]| <= wt.  pf = i/(2 pi m) for m != 0, 1/n for m = 0.
    Same content as bucket_transform_reference (checked in selftest), with the cyclic shift done as two
    contiguous slice additions on the strided view out[(b_ rho' + c)] = O[rho', c]."""
    Kc, nu, h1, _ = S.shape
    M = Kc * nu
    N = n1 * n2 // math.gcd(n1, n2)
    a_, b_ = N // n1, N // n2
    Si = S.reshape(M * h1, n2).astype(np.int32)
    for m2, m1list in by_m2.items():
        if m2 == 0:
            G = Si.sum(axis=1).reshape(M, h1, 1)
            w2 = n2
        else:
            D2 = np.roll(Si, 1, axis=1) - Si                  # D2[j2] = S[j2-1] - S[j2]  (periodic), int32
            # G[:, rho] = sum_{j2 : m2 j2 = rho mod n2} D2[:, j2]: pure integer gather + sum (every attained
            # rho has exactly g = gcd(m2, n2) preimages)
            tgt = (m2 * np.arange(n2)) % n2
            g = math.gcd(m2, n2)
            order = np.argsort(tgt, kind='stable')
            vals = D2[:, order].reshape(M * h1, n2 // g, g).sum(axis=2)
            G = np.zeros((M * h1, n2), dtype=np.int32)
            G[:, tgt[order][::g]] = vals
            G = G.reshape(M, h1, n2)
            del D2, vals
            w2 = 2 * n2
        R2 = G.shape[2]
        Gt = np.ascontiguousarray(G.transpose(1, 2, 0))       # (h1, R2, M)
        del G
        need_shift = any(m1 != 0 for m1 in m1list)
        if need_shift:
            D1 = np.zeros((h1 + 1, R2, M), dtype=np.int32)
            D1[:h1] -= Gt
            D1[1:] += Gt                                       # D1[t] = G[t-1] - G[t]
        for m1 in m1list:
            out = np.zeros((N, M), dtype=np.int64)
            if m1 == 0:
                Gs = Gt.sum(axis=0)                            # (R2, M)
                if R2 == 1:
                    out[0] = Gs[0]
                else:
                    out.reshape(n2, b_, M)[:, 0, :] = Gs       # r = b_ rho
                wt = h1 * w2
            else:
                O = out.reshape(n2, b_, M) if R2 > 1 else None
                for t in range(h1 + 1):
                    s_ = (m1 * a_ * t) % N
                    if R2 == 1:
                        out[s_] += D1[t, 0]
                    else:
                        c_, q_ = s_ % b_, s_ // b_             # r = b_ ((q_ + rho) mod n2) + c_
                        O[q_:, c_] += D1[t, :n2 - q_]
                        if q_:
                            O[:q_, c_] += D1[t, n2 - q_:]
                wt = 2 * h1 * w2
            yield m1, m2, out, wt
        del Gt
        if need_shift:
            del D1


def fixed_point_dot(out, limbs, wt, Kc, nu):
    """out: (N, Kc*nu).  Exact integers (Re, Im) * 2^FP_BITS of sum_r out[r] zeta_N^{-r}, up to the certified
    rounding error <= wt * 2^-FP_BITS in each of Re, Im."""
    if wt * 2 ** (FP_LIMB + 1) >= 2 ** 62:
        raise RuntimeError('fixed-point overflow guard')
    P = limbs.T @ out                                        # (6, M) int64, exact (|.| <= wt 2^30)
    Po = P.astype(object)
    re = Po[0] * (1 << (2 * FP_LIMB)) + Po[1] * (1 << FP_LIMB) + Po[2]
    im = -(Po[3] * (1 << (2 * FP_LIMB)) + Po[4] * (1 << FP_LIMB) + Po[5])
    return re.reshape(Kc, nu), im.reshape(Kc, nu)


def bucket_transform_reference(S, L, n1, n2, by_m2):
    """S: int8 (Kc, nu, n1/2, n2) stored signs.  Yields (m1, m2, Bint (Kc,nu,N) int64, wt) where
    sum_{stored cells} s * E1_{m1}(j1) E2_{m2}(j2) = pf1 pf2 sum_r Bint[r] zeta_N^{-r}  EXACTLY, and
    sum_r |Bint[...,r]| <= wt (uniform exact bound).  pf = i/(2 pi m) for m != 0, 1/n for m = 0."""
    Kc, nu, h1, _ = S.shape
    N = n1 * n2 // math.gcd(n1, n2)
    a_, b_ = N // n1, N // n2
    Sf = S.reshape(Kc * nu * h1, n2).astype(np.float32)
    for m2, m1list in by_m2.items():
        if m2 == 0:
            G = S.reshape(Kc * nu * h1, n2).astype(np.int32).sum(axis=1).reshape(Kc, nu, h1, 1)
            rho = np.zeros(1, dtype=np.int64)
            w2 = n2
        else:
            D2 = np.roll(Sf, 1, axis=1) - Sf                  # D2[j2] = S[j2-1] - S[j2]  (periodic)
            OH = np.zeros((n2, n2), dtype=np.float32)
            OH[np.arange(n2), (m2 * np.arange(n2)) % n2] = 1
            # integers with |partial sums| <= 2 n2 << 2^24: float32 GEMM is exact
            G = np.rint(D2 @ OH).astype(np.int32).reshape(Kc, nu, h1, n2)
            del D2
            rho = (b_ * np.arange(n2)).astype(np.int64)
            w2 = 2 * n2
        R2 = G.shape[3]
        need_shift = any(m1 != 0 for m1 in m1list)
        if need_shift:
            D1 = np.zeros((Kc, nu, h1 + 1, R2), dtype=np.int32)
            D1[:, :, :h1] -= G
            D1[:, :, 1:] += G                                  # D1[t] = G[t-1] - G[t]
        for m1 in m1list:
            out = np.zeros((Kc, nu, N), dtype=np.int64)
            if m1 == 0:
                out[:, :, rho] = G.sum(axis=2)
                wt = h1 * w2
            else:
                for t in range(h1 + 1):
                    idx = (m1 * a_ * t + rho) % N              # distinct for fixed t
                    out[:, :, idx] += D1[:, :, t, :]
                wt = 2 * h1 * w2
            yield m1, m2, out, wt
        del G
        if need_shift:
            del D1



# ---------------------------------------------------------------- c_l
def compute_cl(C, kchunk=None, log=None):
    """Returns (c[l] -> list over k of arb, parseval list (A then B) of arb, stats)."""
    L, nu, n1, n2, K, ub = C['L'], C['nu'], C['n1'], C['n2'], C['K'], C['ub']
    old = ctx.prec
    ctx.prec = MAT_PREC
    N = n1 * n2 // math.gcd(n1, n2)
    limbs = phase_limbs(N)
    by_m2 = half_set_pairs(L)
    if kchunk is None:
        cells = nu * (n1 // 2) * n2
        kchunk = max(1, min(K, 16_000_000 // cells))
    c = {l: [arb(0)] * K for l in range(1, L + 1, 2)}
    parA = [arb(0)] * K
    parB = [arb(0)] * K
    inv2P = arb(fmpq(1, 2 ** FP_BITS))
    twopi = 2 * arb.pi()
    npairs = 0
    tb = 0.0
    for k0 in range(0, K, kchunk):
        k1 = min(K, k0 + kchunk)
        genA = bucket_transform(C['A'][k0:k1], L, n1, n2, by_m2)
        genB = bucket_transform(C['B'][k0:k1], L, n1, n2, by_m2)
        for (m1, m2, oA, wt), (m1b, m2b, oB, wtb) in zip(genA, genB):
            assert (m1, m2, wt) == (m1b, m2b, wtb)
            npairs += 1
            ls, U, rowabs = band_matrix(abs(m2), abs(m1), L, ub)
            pf1sq = arb(fmpq(1, n1 * n1)) if m1 == 0 else 1 / (twopi * m1) ** 2
            pf2sq = arb(fmpq(1, n2 * n2)) if m2 == 0 else 1 / (twopi * m2) ** 2
            fac = 8 * pf1sq * pf2sq               # 2 (pair +-m) * |2 pf1 pf2|^2
            err = arb(fmpq(wt, 2 ** FP_BITS))
            hat = []
            for o in (oA, oB):
                re, im = fixed_point_dot(o, limbs, wt, k1 - k0, nu)
                Mre = (U * arb_mat(fmpz_mat(re.T.tolist()))) * inv2P
                Mim = (U * arb_mat(fmpz_mat(im.T.tolist()))) * inv2P
                hat.append((Mre, Mim))
            (Ar, Ai), (Br, Bi) = hat
            for j, l in enumerate(ls):
                e = rowabs[j] * err
                ball = arb(0, arb_upper_q(e))
                for kk in range(k1 - k0):
                    ar, ai = Ar[j, kk] + ball, Ai[j, kk] + ball
                    br, bi = Br[j, kk] + ball, Bi[j, kk] + ball
                    k = k0 + kk
                    c[l][k] += fac * (ar * br + ai * bi)
                    parA[k] += fac * (ar * ar + ai * ai)
                    parB[k] += fac * (br * br + bi * bi)
    ctx.prec = old
    return c, parA + parB, dict(npairs=npairs, kchunk=kchunk)


# ---------------------------------------------------------------- main check
def verify(d, arrays=None):
    t0 = time.time()
    res = {'cert': d}
    try:
        C = load_cert(d, arrays)
    except Reject as e:
        res.update(verdict='REJECT', reason=f'malformed: {e}', time=time.time() - t0)
        return res
    except (OSError, ValueError) as e:
        res.update(verdict='REJECT', reason=f'malformed (unreadable): {e}', time=time.time() - t0)
        return res
    L, K = C['L'], C['K']
    ok, kk = krivine_ok(C['KR'])
    res['KR'] = C['KR']
    if not ok:
        res.update(verdict='REJECT', reason=f'krivine_upper {C["KR"]} < pi/(2 ln(1+sqrt2)) = {kk.str(20)}',
                   time=time.time() - t0)
        return res
    q, U = q_poly(C['beta'], L)
    # X and Q_l: closed forms and independent exact evaluation via the sqrt-weight antiderivative
    X = C['beta'].get(1, fmpq(0)) / 2
    Q = {}
    for l in range(1, L + 1, 2):
        Q[l] = C['beta'].get(l, fmpq(0)) / (l + 1)
        if weighted_integral_m1_1(q * U[l] / (l + 1)) != Q[l]:
            raise RuntimeError(f'Q_{l} closed form mismatch')
    if Q[1] != X:
        raise RuntimeError('X mismatch')
    res['X'] = X
    if not X > 0:
        res.update(verdict='REJECT', reason='X <= 0', time=time.time() - t0)
        return res
    tI = time.time()
    I, nroots, ndist = I_enclosure(q)
    res['I'], res['I_roots'], res['t_I'] = I, nroots, time.time() - tI
    tc = time.time()
    cl, pars, st = compute_cl(C)
    res['t_cl'] = time.time() - tc
    res.update(st)
    ctx.prec = MAT_PREC
    pmax = max(pars, key=lambda a: float(a.mid()))
    res['parseval_max'] = pmax
    for p in pars:
        if p.lower() > 1:
            raise RuntimeError('Parseval violated (sum_{odd l<=L} ||a_l||^2 > 1): coefficients wrong')
    w = C['w']
    r = {l: sum((arb(w[k]) * cl[l][k] for k in range(K)), arb(0)) for l in cl}
    v = r[1]
    res['v'], res['c1'] = v, cl[1]
    if not v > 0:
        res.update(verdict='REJECT', reason=f'v not provably > 0 (v = {v.str(15)})', time=time.time() - t0)
        return res
    sumw = sum((abs(x) for x in w), fmpq(0))
    res['sumw'] = sumw
    # rational upper bounds
    I_up = arb_upper_q(I)
    resid_up = fmpq(0)
    resid = arb(0)
    for l in range(3, L + 1, 2):
        resid_up += abs(Q[l]) * arb_upper_q(abs(r[l]))
        resid += abs(arb(Q[l]) * r[l])
    resid_up = C['KR'] * resid_up
    res['resid'] = arb(C['KR']) * resid
    res['resid_up'] = resid_up
    W_up = I_up * sumw + resid_up
    v_lo = arb_lower_q(v)
    ratio_up = W_up / (X * v_lo)
    ctx.prec = I_PREC
    res['W'] = I * arb(sumw) + res['resid']
    res['ratio'] = res['W'] / (arb(X) * v)
    res['ratio_upper_q'] = ratio_up
    res['claim'] = C['claim']
    if ratio_up <= C['claim']:
        res['verdict'], res['reason'] = 'ACCEPT', 'W_up/(X v_lo) <= claim (exact rational comparison)'
    else:
        res['verdict'], res['reason'] = 'REJECT', 'W_up/(X v_lo) > claim'
    res['time'] = time.time() - t0
    return res


def fmt(res):
    out = [f"== {res['cert']}: {res['verdict']}  ({res['reason']})  time {res['time']:.2f}s"]
    ctx.prec = 300
    def s(x, n=20):
        return x.str(n, radius=True) if isinstance(x, arb) else str(x)
    for k in ('KR', 'X', 'sumw'):
        if k in res:
            out.append(f'  {k} = {res[k]}  ~ {arb(res[k]).str(20)}')
    if 'I' in res:
        out.append(f"  I in {s(res['I'])} ; upper = {res['I'].upper().str(20)}  (odd roots in (0,1): {res['I_roots']})")
    for k in ('v', 'resid', 'W', 'ratio', 'parseval_max', 'npairs', 't_I', 't_cl'):
        if k in res:
            out.append(f'  {k} = {s(res[k])}')
    if 'c1' in res:
        out.append('  c_1^k = ' + ', '.join(x.str(15) for x in res['c1']))
    if 'resid_up' in res:
        out.append(f"  resid rational upper = {arb(res['resid_up']).str(20)}")
    if 'ratio_upper_q' in res:
        out.append(f"  ratio rational upper = {arb(res['ratio_upper_q']).str(20)} ; claim = {res['claim']} = {arb(res['claim']).str(20)}")
    return '\n'.join(out)


if __name__ == '__main__':
    failed = False
    for d in sys.argv[1:]:
        try:
            r = verify(d)
        except Exception as e:
            r = {'cert': d, 'verdict': 'REJECT', 'reason': f'verifier error: {type(e).__name__}: {e}', 'time': 0}
        print(fmt(r), flush=True)
        if r.get('verdict') != 'ACCEPT':
            failed = True
    sys.exit(1 if failed or len(sys.argv) < 2 else 0)
