"""Independent verifier (v2) for the band-limited jitter certificate bound on K_G(3).

Arithmetic stack: python-flint only (exact fmpq / fmpz / fmpq_poly, Arb balls arb / arb_mat).
No mpmath, no floating point in any quantity that enters the final decision.
Floating point (numpy) is used only in self-tests and heuristic cross-checks, which are labelled as such.

Usage:  python verify2.py CERTDIR [CERTDIR ...]   (exit code 1 if any certificate is rejected)
"""
import json, re, sys, time
import numpy as np
from flint import arb, arb_mat, arb_poly, fmpq, fmpq_poly, fmpz, fmpz_mat, fmpz_poly, ctx

HI_PREC = 2000      # bits for z-integrals (exact rationals with huge coefficients enter here)
MAT_PREC = 256      # bits for cell sums / harmonic coefficients
I_PREC = 2000       # bits for the |q| integral


class Reject(Exception):
    pass


# ---------------------------------------------------------------- parsing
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


def load_cert(d):
    with open(f'{d}/certificate.json', 'r', encoding='utf-8') as f:
        c = json.load(f, object_pairs_hook=_no_dup)
    for key in ('L', 'nzh', 'nphi', 'zb_hex', 'weights', 'beta', 'krivine_upper', 'claim'):
        if key not in c:
            raise Reject(f'missing key {key}')
    L = as_int(c['L'], 'L')
    nzh = as_int(c['nzh'], 'nzh')
    nphi = as_int(c['nphi'], 'nphi')
    zbh = c['zb_hex']
    if not isinstance(zbh, list) or len(zbh) != nzh + 1:
        raise Reject(f'zb_hex must be a list of nzh+1={nzh+1} entries')
    zb = []
    for s in zbh:
        if not isinstance(s, str):
            raise Reject('zb_hex entry not a string')
        try:
            f = float.fromhex(s)
        except ValueError:
            raise Reject(f'zb_hex entry not a hex float: {s!r}')
        if f != f or f in (float('inf'), float('-inf')):
            raise Reject('zb_hex entry not finite')
        n, dd = f.as_integer_ratio()
        zb.append(fmpq(n, dd))
    if zb[0] != 1 or zb[-1] != 0:
        raise Reject('zb must start at exactly 1 and end at exactly 0')
    for i in range(nzh):
        if not zb[i] > zb[i + 1]:
            raise Reject(f'zb not strictly decreasing at index {i}')
    W = c['weights']
    if not isinstance(W, list) or len(W) == 0:
        raise Reject('weights must be a non-empty list')
    w = [parse_rat(x, f'weight[{i}]') for i, x in enumerate(W)]
    K = len(w)
    B = c['beta']
    if not isinstance(B, dict):
        raise Reject('beta must be a dict')
    beta = {}
    for k, x in B.items():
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
    with np.load(f'{d}/signs.npz', allow_pickle=False) as z:
        if 'A' not in z.files or 'B' not in z.files:
            raise Reject('signs.npz must contain arrays A and B')
        A = z['A']
        Bs = z['B']
    for name, arr in (('A', A), ('B', Bs)):
        if arr.dtype != np.int8:
            raise Reject(f'{name} has dtype {arr.dtype}, expected int8')
        if arr.shape != (K, nzh, nphi):
            raise Reject(f'{name} has shape {arr.shape}, expected {(K, nzh, nphi)}')
        if not np.all((arr == 1) | (arr == -1)):
            raise Reject(f'{name} contains values other than +-1')
    return dict(L=L, nzh=nzh, nphi=nphi, zb=zb, w=w, K=K, beta=beta, KR=KR, claim=claim,
                A=A.astype(np.int64), B=Bs.astype(np.int64))


# ---------------------------------------------------------------- harmonics
def one_minus_z2_pow(k):
    return fmpq_poly([1, 0, -1]) ** k


def norm_sq(l, m):
    """N_lm^2 = (2l+1)(2-delta_m0)(l-m)!/(l+m)!  (exact rational)."""
    num = (2 * l + 1) * (1 if m == 0 else 2)
    f = fmpz(1)
    for t in range(l - m + 1, l + m + 1):
        f *= t
    return fmpq(num) / fmpq(f)


def assoc_poly(l, m, Pl_derivs):
    """For P_l^m(z) = (1-z^2)^(m/2) P_l^(m)(z) (Condon-Shortley sign omitted; it cancels in a_lm b_lm):
    returns (parity_kind, poly) where
      m even: P_l^m = poly(z)
      m odd : P_l^m = sqrt(1-z^2) * poly(z)."""
    d = Pl_derivs[m]
    if m % 2 == 0:
        return 'even', one_minus_z2_pow(m // 2) * d
    return 'odd', one_minus_z2_pow((m - 1) // 2) * d


def sqrt_antideriv(p):
    """Find exact d0 (fmpq) and h (fmpq_poly) with  d/dz[-d0*acos z - sqrt(1-z^2) h(z)] = sqrt(1-z^2) p(z)."""
    r = fmpq_poly([1, 0, -1]) * p
    rc = r.coeffs()
    D = r.degree()
    h = [fmpq(0)] * (D + 2)
    for j in range(D, 0, -1):
        h[j - 1] = (rc[j] + (j + 1) * h[j + 1]) / j
    d0 = rc[0] + h[1]
    hp = fmpq_poly(h[:D])
    # exact verification of the ODE  d0 + z h - (1-z^2) h' == r
    chk = fmpq_poly([d0]) + fmpq_poly([0, 1]) * hp - fmpq_poly([1, 0, -1]) * hp.derivative()
    if chk != r:
        raise RuntimeError('antiderivative construction failed')
    return d0, hp


def z_integrals(L, zb):
    """Returns dict (l,m) -> list of arb: N_lm * int_{zb[i+1]}^{zb[i]} P_l^m(z) dz, i=0..nzh-1, odd l<=L."""
    old = ctx.prec
    ctx.prec = HI_PREC
    acs = [arb(z).acos() for z in zb]
    sqs = [arb(1 - z * z).sqrt() for z in zb]
    out = {}
    maxrad = arb(0)
    for l in range(1, L + 1, 2):
        Pl = fmpq_poly.legendre_p(l)
        ders = [Pl]
        for m in range(1, l + 1):
            ders.append(ders[-1].derivative())
        for m in range(0, l + 1):
            kind, p = assoc_poly(l, m, ders)
            N = arb(norm_sq(l, m)).sqrt()
            if kind == 'even':
                H = p.integral()
                Hv = [H(z) for z in zb]               # exact rationals
                vals = [N * arb(Hv[i] - Hv[i + 1]) for i in range(len(zb) - 1)]
            else:
                d0, h = sqrt_antideriv(p)
                ad0 = arb(d0)
                G = [-(ad0 * acs[i]) - sqs[i] * arb(h(zb[i])) for i in range(len(zb))]
                vals = [N * (G[i] - G[i + 1]) for i in range(len(zb) - 1)]
            for v in vals:
                if v.rad() > maxrad:
                    maxrad = arb(v.rad())
            out[(l, m)] = vals
    ctx.prec = old
    return out, maxrad


def phi_matrix(nphi, L):
    """nphi x (2L+1) arb_mat; column 0: int dphi; column 2m-1: int cos(m phi); column 2m: int sin(m phi)."""
    s = [arb.sin_pi_fmpq(fmpq(2 * t, nphi)) for t in range(nphi)]
    c = [arb.cos_pi_fmpq(fmpq(2 * t, nphi)) for t in range(nphi)]
    two_pi_n = 2 * arb.pi() / nphi
    M = arb_mat(nphi, 2 * L + 1)
    for j in range(nphi):
        M[j, 0] = two_pi_n
        for m in range(1, L + 1):
            t0 = (m * j) % nphi
            t1 = (m * (j + 1)) % nphi
            M[j, 2 * m - 1] = (s[t1] - s[t0]) / m
            M[j, 2 * m] = (c[t0] - c[t1]) / m
    return M


def harmonic_coeffs(signs, Z, L, nzh, nphi, Phi):
    """signs: int array (K,nzh,nphi). Returns dict (l, col) -> list over k of arb a_{l,col}^k."""
    K = signs.shape[0]
    Am = arb_mat(fmpz_mat(signs.reshape(K * nzh, nphi).tolist()))
    S = Am * Phi                                   # (K*nzh) x (2L+1)
    inv2pi = 1 / (2 * arb.pi())
    coeffs = {}
    for col in range(2 * L + 1):
        m = (col + 1) // 2
        ls = [l for l in range(1, L + 1, 2) if l >= m]
        if not ls:
            continue
        Zm = arb_mat(len(ls), nzh)
        for a, l in enumerate(ls):
            zl = Z[(l, m)]
            for i in range(nzh):
                Zm[a, i] = zl[i]
        Sc = arb_mat(nzh, K)
        for k in range(K):
            base = k * nzh
            for i in range(nzh):
                Sc[i, k] = S[base + i, col]
        P = Zm * Sc
        for a, l in enumerate(ls):
            coeffs[(l, col)] = [P[a, k] * inv2pi for k in range(K)]
    return coeffs


def c_l_all(ca, cb, L, K):
    c = {}
    for l in range(1, L + 1, 2):
        tot = [arb(0)] * K
        for col in range(0, 2 * l + 1):
            xa = ca[(l, col)]
            xb = cb[(l, col)]
            tot = [tot[k] + xa[k] * xb[k] for k in range(K)]
        c[l] = tot
    return c


# ---------------------------------------------------------------- jitter polynomial
def q_poly(beta):
    q = fmpq_poly([0])
    for l, b in beta.items():
        q += b * fmpq_poly.legendre_p(l)
    return q


def arb_eval(poly_q, x):
    return arb_poly([arb(c) for c in poly_q.coeffs()])(x)


def sgn_exact(q, t):
    v = q(t)
    return 0 if v == 0 else (1 if v > 0 else -1)


def I_enclosure(q):
    """Rigorous enclosure of int_0^1 |q|. Real roots in (0,1) isolated by FLINT's certified complex root
    isolation, refined by exact rational bisection, integral = sum |F(r_{i+1}) - F(r_i)| with F' = q."""
    old = ctx.prec
    ctx.prec = 200
    # strip factors of t (q odd => at least one)
    c = q.coeffs()
    k0 = 0
    while c[k0] == 0:
        k0 += 1
    g = fmpq_poly(c[k0:])
    one = fmpq_poly([-1, 1])
    while g.degree() > 0 and g(fmpq(1)) == 0:   # endpoint root t = 1: remove exactly (no interior sign change)
        g, rem = divmod(g, one)
        if rem != 0:
            raise RuntimeError('exact division by (t - 1) failed')
    gz = g.numer()                                   # g = gz / denom, same roots
    if fmpq_poly(gz) / g.denom() != g:
        raise RuntimeError('numerator extraction failed')
    roots = gz.complex_roots()
    real_in = []
    nreal_total = 0
    for r, mult in roots:
        if not r.imag.is_zero():
            # nonreal ball: must not be able to hide a real root in [0,1]; FLINT returns real roots with
            # exactly zero imaginary part, so a nonreal ball is a certified nonreal root.
            continue
        nreal_total += 1
        x = r.real
        if x.upper() < 0 or x.lower() > 1:
            continue
        if x.contains(0):
            raise RuntimeError('root ball contains 0 although g(0) != 0; increase precision')
        if x.contains(1):
            raise RuntimeError('root ball contains 1 although g(1) != 0; increase precision')
        real_in.append((arb_to_lower_q(x), arb_to_upper_q(x), mult))
    real_in.sort()
    # refine odd-multiplicity roots by exact bisection on g (same sign changes as q on (0,1])
    brackets = []
    for lo, hi, mult in real_in:
        sl, sh = sgn_exact(g, lo), sgn_exact(g, hi)
        if mult % 2 == 0:
            if sl != sh or sl == 0:
                raise RuntimeError('even-multiplicity root shows sign change')
            continue
        if sl == 0 or sh == 0 or sl == sh:
            raise RuntimeError('odd root bracket has no strict sign change')
        while hi - lo > fmpq(1, 2 ** 320):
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
    ctx.prec = I_PREC
    F = q.integral()
    Fp = arb_poly([arb(cc) for cc in F.coeffs()])
    pts = [arb(0)] + [arb((lo + hi) / 2, (hi - lo) / 2) for lo, hi in brackets] + [arb(1)]
    Fv = [Fp(p) for p in pts]
    I = arb(0)
    for a in range(len(Fv) - 1):
        I += abs(Fv[a + 1] - Fv[a])
    ctx.prec = old
    return I, len(brackets), real_in


def sturm_count_check(q):
    """Independent count (sympy, exact Sturm-type) of distinct real roots of q in (0,1)."""
    import sympy as sp
    t = sp.symbols('t')
    expr = sum(sp.Rational(int(c.p), int(c.q)) * t ** i for i, c in enumerate(q.coeffs()))
    P = sp.Poly(expr, t)
    sqf = sp.Poly(sp.quo(P, sp.gcd(P, P.diff(t))), t)
    n01 = sqf.count_roots(0, 1)     # closed interval
    at0 = 1 if sqf.eval(0) == 0 else 0
    at1 = 1 if sqf.eval(1) == 0 else 0
    return n01 - at0 - at1


# ---------------------------------------------------------------- helpers
def arb_to_upper_q(x):
    m, e = x.upper().mid().man_exp()
    m, e = int(m), int(e)
    return fmpq(m * 2 ** e) if e >= 0 else fmpq(m, 2 ** (-e))


def arb_to_lower_q(x):
    m, e = x.lower().mid().man_exp()
    m, e = int(m), int(e)
    return fmpq(m * 2 ** e) if e >= 0 else fmpq(m, 2 ** (-e))


def krivine_ok(KR):
    ctx.prec = 300
    kk = arb.pi() / (2 * (1 + arb(2).sqrt()).log())
    ok = (arb(KR) - kk) > 0
    return bool(ok), kk


# ---------------------------------------------------------------- main
_Z_CACHE = {}


def verify(d, log=print):
    t0 = time.time()
    res = {'cert': d}
    try:
        C = load_cert(d)
    except Reject as e:
        res.update(verdict='REJECT', reason=f'malformed: {e}', time=time.time() - t0)
        return res
    L, nzh, nphi, K = C['L'], C['nzh'], C['nphi'], C['K']
    ok, kk = krivine_ok(C['KR'])
    res['KR'] = str(C['KR'])
    if not ok:
        res.update(verdict='REJECT', reason=f'krivine_upper {C["KR"]} is not > pi/(2 ln(1+sqrt2)) = {kk.str(25)}',
                   time=time.time() - t0)
        return res
    q = q_poly(C['beta'])
    # X exactly
    X = (fmpq_poly([0, 1]) * q).integral()(fmpq(1))
    X_alt = C['beta'].get(1, fmpq(0)) / 3
    if X != X_alt:
        raise RuntimeError('X mismatch (internal)')
    res['X'] = X
    if not X > 0:
        res.update(verdict='REJECT', reason='X <= 0', time=time.time() - t0)
        return res
    tI = time.time()
    I, nroots, _ = I_enclosure(q)
    res['I_roots'] = nroots
    res['I_sturm_roots'] = sturm_count_check(q)
    if res['I_sturm_roots'] != nroots:
        res['warning'] = 'Sturm root count differs from FLINT count (even-multiplicity roots?)'
    res['I'] = I
    res['t_I'] = time.time() - tI
    key = (tuple(C['zb']), L)
    tz = time.time()
    if key not in _Z_CACHE:
        _Z_CACHE[key] = z_integrals(L, C['zb'])
    Z, zrad = _Z_CACHE[key]
    res['t_Z'] = time.time() - tz
    res['Z_maxrad'] = zrad
    ctx.prec = MAT_PREC
    tm = time.time()
    Phi = phi_matrix(nphi, L)
    ca = harmonic_coeffs(C['A'], Z, L, nzh, nphi, Phi)
    cb = harmonic_coeffs(C['B'], Z, L, nzh, nphi, Phi)
    cl = c_l_all(ca, cb, L, K)
    # Parseval sanity: sum_{odd l<=L} ||a_l||^2 <= 1 for each strategy (necessary condition)
    pars_max = arb(0)
    for coeffs in (ca, cb):
        for k in range(K):
            s = arb(0)
            for l in range(1, L + 1, 2):
                for col in range(2 * l + 1):
                    s += coeffs[(l, col)][k] ** 2
            if s.lower() > 1:
                raise RuntimeError('Parseval violated: harmonic coefficients wrong')
            pars_max = max(pars_max, s, key=lambda a: float(a.mid()))
    res['parseval_max'] = pars_max
    res['t_harm'] = time.time() - tm
    w = C['w']
    r = {l: sum((arb(w[k]) * cl[l][k] for k in range(K)), arb(0)) for l in cl}
    v = r[1]
    res['v'] = v
    res['c1'] = cl[1]
    if not v > 0:
        res.update(verdict='REJECT', reason=f'v not provably > 0 (v = {v.str(15)})', time=time.time() - t0)
        return res
    sumw = sum((abs(x) for x in w), fmpq(0))
    res['sumw'] = sumw
    resid = arb(0)
    for l in range(3, L + 1, 2):
        Ql = C['beta'].get(l, fmpq(0)) / (2 * l + 1)
        resid += abs(arb(Ql) * r[l])
    resid = arb(C['KR']) * resid
    res['resid'] = resid
    ctx.prec = I_PREC
    Wb = I * arb(sumw) + resid
    res['W'] = Wb
    # rigorous rational endpoints
    W_up = arb_to_upper_q(Wb)
    v_lo = arb_to_lower_q(v)
    ratio_up = W_up / (X * v_lo)
    res['ratio_upper_q'] = ratio_up
    res['ratio'] = Wb / (arb(X) * v)
    res['claim'] = C['claim']
    if ratio_up <= C['claim']:
        res['verdict'] = 'ACCEPT'
        res['reason'] = 'W_upper/(X v_lower) <= claim (exact rational check)'
    else:
        res['verdict'] = 'REJECT'
        res['reason'] = 'W_upper/(X v_lower) > claim'
    res['time'] = time.time() - t0
    return res


def fmt(res):
    out = [f"== {res['cert']}: {res['verdict']}  ({res['reason']})  time {res['time']:.1f}s"]
    def s(x, n=20):
        if isinstance(x, arb):
            return x.str(n, radius=True)
        return str(x)
    for k in ('KR', 'X', 'I', 'I_roots', 'I_sturm_roots', 'sumw', 'v', 'resid', 'W', 'ratio', 'Z_maxrad',
              'parseval_max', 't_I', 't_Z', 't_harm', 'warning'):
        if k in res:
            v = res[k]
            if k == 'X' or k == 'sumw':
                out.append(f'  {k} = {v}  ~ {arb(v).str(20)}')
            elif k == 'I':
                out.append(f'  I in {s(v)} ; upper = {v.upper().str(20)}')
            else:
                out.append(f'  {k} = {s(v)}')
    if 'ratio_upper_q' in res:
        ru = res['ratio_upper_q']
        ctx.prec = 200
        out.append(f'  ratio upper (rational W_up/(X v_lo)) = {arb(ru).upper().str(20)}')
        out.append(f'  claim = {res["claim"]} = {arb(res["claim"]).str(20)}')
    return '\n'.join(out)


if __name__ == '__main__':
    args = sys.argv[1:]
    failed = False
    for d in args:
        try:
            r = verify(d)
        except Exception as e:
            r = {'cert': d, 'verdict': 'REJECT', 'reason': f'verifier error: {type(e).__name__}: {e}', 'time': 0}
        print(fmt(r), flush=True)
        if r.get('verdict') != 'ACCEPT':
            failed = True
    sys.exit(1 if failed or not args else 0)
