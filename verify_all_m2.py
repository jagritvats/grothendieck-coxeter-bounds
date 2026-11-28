"""Master Standalone Zero-Float Verification Suite for Grothendieck-Coxeter Bounds (v1.1.0).

Verifies from first principles with ZERO floating-point arithmetic in the algebraic proof path
(enforced syntactically via Python AST inspection):
  [Gate 0] Syntactic Python AST Zero-Float Audit on QSqrt5, int_floor_root, qsqrt5_rat_ceil,
           certify_unit_norm_rotation_exact, verify_kg3_pure_exact, and verify_kg4_pure_exact.
  [Gate 1] 100-Digit Outward-Rounded `mpmath.iv` Enclosure of Sonine-Gegenbauer-Bessel Bounds
           K_G^{SG}(d) (d = 3, 4) & Exact Jacobi-Anger Identity K_G^{SG}(4) == pi/2.
  [Gate 2] Pure-Exact Q(sqrt(5))^3 Certification of 3D Grothendieck Upper Bounds (H_3, freq = 10):
             - Plain star-shrinking bound: K_G(3) <= 2903444863 / 2000000000 = 1.4517224315
             - Unit-norm transfer + S^2 common-rotation averaging bound: K_G(3) <= 1.449093979
               and v_c^proj(Werner) >= 1 / K_G(3) (openquantumproblems.com N11).
  [Gate 3] Pure-Exact Q(sqrt(5))^4 Certification of 4D Grothendieck Upper Bounds (H_4, freq = 4):
             - Plain star-shrinking bound: K_G(4) <= 1539152001 / 1000000000 = 1.5391520010
             - Unit-norm transfer + S^3 common-rotation averaging bound: K_G(4) <= 1.533454520
               with elementary rational bridge < 1.54 < 25/16 < pi/2.
  [Gate 4] Archive v1 Table-2 Certificates (`archive_v1/`, H_3 freq = 9 & H_4 freq = 3):
             Full exact plain star-shrinking and common-rotation averaging certification.
"""
from __future__ import annotations
import argparse
import ast
import base64
import inspect
import json
import os
import time
import zlib
from fractions import Fraction
from typing import Dict, List, Tuple
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


class QSqrt5:
    """Exact element a + b * sqrt(5) in Q(sqrt(5)), represented strictly by Fractions (a, b) in Q^2."""
    __slots__ = ("a", "b")

    def __init__(self, a: Fraction | int = 0, b: Fraction | int = 0):
        self.a = a if isinstance(a, Fraction) else Fraction(a)
        self.b = b if isinstance(b, Fraction) else Fraction(b)

    def __add__(self, other: QSqrt5 | Fraction | int) -> QSqrt5:
        if isinstance(other, QSqrt5):
            return QSqrt5(self.a + other.a, self.b + other.b)
        return QSqrt5(self.a + other, self.b)

    def __radd__(self, other: Fraction | int) -> QSqrt5:
        return QSqrt5(self.a + other, self.b)

    def __sub__(self, other: QSqrt5 | Fraction | int) -> QSqrt5:
        if isinstance(other, QSqrt5):
            return QSqrt5(self.a - other.a, self.b - other.b)
        return QSqrt5(self.a - other, self.b)

    def __rsub__(self, other: Fraction | int) -> QSqrt5:
        return QSqrt5(other - self.a, -self.b)

    def __neg__(self) -> QSqrt5:
        return QSqrt5(-self.a, -self.b)

    def __mul__(self, other: QSqrt5 | Fraction | int) -> QSqrt5:
        if isinstance(other, QSqrt5):
            return QSqrt5(self.a * other.a + 5 * self.b * other.b, self.a * other.b + self.b * other.a)
        return QSqrt5(self.a * other, self.b * other)

    def __rmul__(self, other: Fraction | int) -> QSqrt5:
        return QSqrt5(self.a * other, self.b * other)

    def __truediv__(self, other: QSqrt5 | Fraction | int) -> QSqrt5:
        if isinstance(other, QSqrt5):
            norm = other.a * other.a - 5 * other.b * other.b
            if norm == 0:
                raise ZeroDivisionError("Zero norm in Q(sqrt(5))")
            return QSqrt5(
                (self.a * other.a - 5 * self.b * other.b) / norm,
                (self.b * other.a - self.a * other.b) / norm,
            )
        if other == 0:
            raise ZeroDivisionError("Division by zero")
        return QSqrt5(self.a / other, self.b / other)

    def __eq__(self, other: object) -> bool:
        if isinstance(other, QSqrt5):
            return self.a == other.a and self.b == other.b
        if isinstance(other, (int, Fraction)):
            return self.b == 0 and self.a == other
        return False

    def __hash__(self) -> int:
        return hash((self.a, self.b))

    def is_nonneg(self) -> bool:
        """100% pure-integer exact decision procedure for a + b * sqrt(5) >= 0."""
        if self.a >= 0 and self.b >= 0:
            return True
        if self.a < 0 and self.b <= 0:
            return False
        A = self.a.numerator * self.b.denominator
        B = self.b.numerator * self.a.denominator
        if A >= 0 and B < 0:
            return A * A >= 5 * B * B
        return 5 * B * B >= A * A

    def is_pos(self) -> bool:
        return (self.a != 0 or self.b != 0) and self.is_nonneg()

    def __le__(self, other: QSqrt5 | Fraction | int) -> bool:
        diff = (other - self) if isinstance(other, QSqrt5) else (QSqrt5(other, 0) - self)
        return diff.is_nonneg()

    def __lt__(self, other: QSqrt5 | Fraction | int) -> bool:
        return (self <= other) and not (self == other)

    def __abs__(self) -> QSqrt5:
        return self if self.is_nonneg() else -self


PHI = QSqrt5(Fraction(1, 2), Fraction(1, 2))
INV_PHI = QSqrt5(Fraction(-1, 2), Fraction(1, 2))
ZERO = QSqrt5(0, 0)
ONE = QSqrt5(1, 0)


def _unz(s: str) -> bytes:
    return zlib.decompress(base64.b64decode(s.encode("ascii")))


def int_floor_root(n: int) -> int:
    """Pure-integer floor square root: returns s >= 0 with s*s <= n < (s+1)*(s+1)."""
    assert isinstance(n, int) and n >= 0
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            assert x * x <= n < (x + 1) * (x + 1)
            return x
        x = y


def qsqrt5_rat_ceil(x: QSqrt5, den: int = 1000000000) -> Fraction:
    """Pure-integer exact minimal rational ceiling k/den >= x in Q(sqrt(5))."""
    assert isinstance(den, int) and den > 0
    a_scaled = x.a * den
    b_scaled = x.b * den
    a_fl = a_scaled.numerator // a_scaled.denominator
    if b_scaled == 0:
        k0 = a_fl
    else:
        bn = abs(b_scaled.numerator)
        bd = b_scaled.denominator
        s_fl = int_floor_root(5 * bn * bn) // bd
        k0 = a_fl + (s_fl if b_scaled > 0 else -(s_fl + 1))
    while QSqrt5(Fraction(k0, den), 0) < x:
        k0 += 1
    while x <= QSqrt5(Fraction(k0 - 1, den), 0):
        k0 -= 1
    res = Fraction(k0, den)
    assert x <= res and QSqrt5(Fraction(k0 - 1, den), 0) < x
    return res


def certify_unit_norm_rotation_exact(
    dim: int,
    norms_sq: List[QSqrt5],
    eta_sq: QSqrt5,
    K_fin: QSqrt5,
    a_rot: Fraction | None = None,
) -> Dict[str, object]:
    """Pure-exact Q(sqrt(5)) / Fraction certification of:
      (A) Unit-norm transfer from exact Q(sqrt(5))^d vectors q_1..q_m to P_unit = conv{+- q_i / ||q_i||_2}:
            w_unit    = L_min_sq / K_fin
            h_unit_sq = eta_sq / L_max_sq
      (B) Common-rotation averaging on S^{d-1} (d in {3, 4}):
            h0 in Q, 0 < h0 < 1, h0^2 <= h_unit_sq
            b = (1 + h0)/2, delta = (1 - h0)/2
            d=3: alpha_lb = (1 + h0)/2,       r = h0 + h0^3 (1 - h0) / 4
            d=4: alpha_lb = (2 + 3*h0)/5,     r = h0 + h0^4 (1 - h0) / 5
            S in Q, S > 0, S^2 >= 1 - 2*a*h0 + a^2
            lam = b * alpha_lb + a * r - a * b - S * delta > 0
            K_G_rot = K_fin / (L_min_sq * lam).
    """
    assert dim in (3, 4), f"Unsupported dimension for rotation certification: {dim}"
    assert len(norms_sq) > 0
    assert eta_sq.is_pos() and K_fin.is_pos()

    L_min_sq = norms_sq[0]
    L_max_sq = norms_sq[0]
    for ns in norms_sq[1:]:
        if ns < L_min_sq:
            L_min_sq = ns
        if L_max_sq < ns:
            L_max_sq = ns
    assert L_min_sq.is_pos() and L_max_sq.is_pos() and L_min_sq <= L_max_sq

    w_unit = L_min_sq / K_fin
    h_unit_sq = eta_sq / L_max_sq
    assert w_unit.is_pos()
    assert h_unit_sq.is_pos() and h_unit_sq < ONE

    SCALE = 1000000000000
    lo, hi = 0, SCALE
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if QSqrt5(Fraction(mid * mid, SCALE * SCALE), 0) <= h_unit_sq:
            lo = mid
        else:
            hi = mid - 1
    h0 = Fraction(lo, SCALE)
    assert Fraction(0, 1) < h0 < Fraction(1, 1)
    assert QSqrt5(h0 * h0, 0) <= h_unit_sq

    b = (Fraction(1, 1) + h0) / 2
    delta = (Fraction(1, 1) - h0) / 2
    if dim == 3:
        alpha_lb = (Fraction(1, 1) + h0) / 2
        r = h0 + (h0 ** 3) * (Fraction(1, 1) - h0) / 4
    else:
        alpha_lb = (Fraction(2, 1) + 3 * h0) / 5
        r = h0 + (h0 ** 4) * (Fraction(1, 1) - h0) / 5

    def eval_a(a_cand: Fraction) -> Tuple[Fraction, Fraction]:
        rad = Fraction(1, 1) - 2 * a_cand * h0 + a_cand * a_cand
        assert rad > 0
        ceil_val = (rad.numerator * SCALE * SCALE + rad.denominator - 1) // rad.denominator
        r0 = int_floor_root(ceil_val)
        num_S = r0 if r0 * r0 == ceil_val else r0 + 1
        S_cand = Fraction(num_S, SCALE)
        assert S_cand > 0 and S_cand * S_cand >= rad
        lam_cand = b * alpha_lb + a_cand * r - a_cand * b - S_cand * delta
        return S_cand, lam_cand

    if a_rot is not None:
        a = a_rot
        S, lam = eval_a(a)
    else:
        best_a = Fraction(900, 1000)
        best_S, best_lam = eval_a(best_a)
        for ai in range(800, 999):
            a_cand = Fraction(ai, 1000)
            S_cand, lam_cand = eval_a(a_cand)
            if lam_cand > best_lam:
                best_a, best_S, best_lam = a_cand, S_cand, lam_cand
        a, S, lam = best_a, best_S, best_lam

    assert Fraction(0, 1) < a < Fraction(1, 1)
    assert S > 0 and S * S >= Fraction(1, 1) - 2 * a * h0 + a * a
    assert lam > 0

    kg_rot_exact = K_fin / (L_min_sq * lam)
    rot_ub = qsqrt5_rat_ceil(kg_rot_exact, 1000000000)
    assert kg_rot_exact <= rot_ub

    return {
        "L_min_sq": L_min_sq,
        "L_max_sq": L_max_sq,
        "w_unit": w_unit,
        "h_unit_sq": h_unit_sq,
        "h0": h0,
        "a": a,
        "b": b,
        "delta": delta,
        "alpha_lb": alpha_lb,
        "r": r,
        "S": S,
        "lam": lam,
        "kg_rot_exact": kg_rot_exact,
        "rot_ub": rot_ub,
    }


def verify_kg3_pure_exact(cert_path: str, a_rot: Fraction | None = None) -> Dict[str, object]:
    """ZERO-FLOAT exact algebraic verification of an H_3 certificate for K_G(3)
    (plain star-shrinking plus exact unit-norm transfer and S^2 common-rotation averaging).
    Supports both v1 (`archive_v1/`, freq = 9) and v2 (freq = 10) certificate schemas.
    """
    with open(cert_path, "r", encoding="utf-8") as f:
        cert = json.load(f)

    m = int(cert["m_axes"])
    K = int(cert["K_atoms"])
    n_tris = int(cert["n_simplices"])
    W_DEN = int(cert["w_den"])
    assert W_DEN > 0, "Weight denominator W_DEN must be strictly positive!"
    target_ub = Fraction(cert["certified_rational_upper_bound"])

    def dot3(u, v) -> QSqrt5:
        return u[0]*v[0] + u[1]*v[1] + u[2]*v[2]

    def cross3(u, v):
        return (u[1]*v[2] - u[2]*v[1], u[2]*v[0] - u[0]*v[2], u[0]*v[1] - u[1]*v[0])

    raw_axes = json.loads(_unz(cert["exact_axes_qsqrt5_zlib_b64"]).decode("ascii"))
    assert len(raw_axes) == m
    exact_axes: List[Tuple[QSqrt5, QSqrt5, QSqrt5]] = [
        (QSqrt5(Fraction(q[0][0]), Fraction(q[0][1])),
         QSqrt5(Fraction(q[1][0]), Fraction(q[1][1])),
         QSqrt5(Fraction(q[2][0]), Fraction(q[2][1])))
        for q in raw_axes
    ]
    norms_sq = [dot3(q, q) for q in exact_axes]
    assert all(ns.is_pos() for ns in norms_sq), "Zero-norm 3D axis found!"

    # [Step 1] Generate all 120 exact orthogonal matrices of H_3 = I_h over Q(sqrt(5))
    def mmul3(A, B):
        return [[sum((A[i][k] * B[k][j] for k in range(3)), ZERO) for j in range(3)] for i in range(3)]

    def mkey3(M):
        return tuple((M[i][j].a, M[i][j].b) for i in range(3) for j in range(3))

    I3 = [[ONE if i == j else ZERO for j in range(3)] for i in range(3)]
    Rx = [[-ONE, ZERO, ZERO], [ZERO, ONE, ZERO], [ZERO, ZERO, ONE]]
    Ry = [[ONE, ZERO, ZERO], [ZERO, -ONE, ZERO], [ZERO, ZERO, ONE]]
    Rz = [[ONE, ZERO, ZERO], [ZERO, ONE, ZERO], [ZERO, ZERO, -ONE]]
    Cyc = [[ZERO, ONE, ZERO], [ZERO, ZERO, ONE], [ONE, ZERO, ZERO]]
    ng = [QSqrt5(Fraction(-1, 2), 0), -INV_PHI / 2, PHI / 2]
    assert ng[0]*ng[0] + ng[1]*ng[1] + ng[2]*ng[2] == ONE
    R_gold = [[(ONE if i == j else ZERO) - 2 * ng[i] * ng[j] for j in range(3)] for i in range(3)]

    seen_g = {mkey3(I3): I3}
    queue = [I3]
    while queue:
        cur = queue.pop()
        for h in (Rx, Ry, Rz, Cyc, R_gold):
            prod = mmul3(cur, h)
            k = mkey3(prod)
            if k not in seen_g:
                seen_g[k] = prod
                queue.append(prod)
    group = list(seen_g.values())
    assert len(group) == 120
    for g in group:
        gT = [[g[j][i] for j in range(3)] for i in range(3)]
        assert mkey3(mmul3(g, gT)) == mkey3(I3)

    # [Step 2] Certify exact squared inradius eta^2 in Q(sqrt(5)) via closed topological 2-cycle & ray winding = 1
    full_exact = exact_axes + [(-q[0], -q[1], -q[2]) for q in exact_axes]
    tris = np.frombuffer(_unz(cert["oriented_tris_int16_zlib_b64"]), dtype=np.int16).reshape(n_tris, 3)

    directed_edges = set()
    r_test = (QSqrt5(1, 0), QSqrt5(2, 0), QSqrt5(3, 0))
    ray_hits = 0
    max_h_norm2: QSqrt5 | None = None

    for row in tris:
        ia, ib, ic = int(row[0]), int(row[1]), int(row[2])
        assert 0 <= ia < 2 * m and 0 <= ib < 2 * m and 0 <= ic < 2 * m
        for u_e, v_e in ((ia, ib), (ib, ic), (ic, ia)):
            assert (u_e, v_e) not in directed_edges, "Duplicate directed edge!"
            directed_edges.add((u_e, v_e))

        va, vb, vc = full_exact[ia], full_exact[ib], full_exact[ic]
        cr_bc = cross3(vb, vc)
        det = dot3(va, cr_bc)
        assert det.is_pos(), "Non-positive triangle orientation determinant!"

        d0 = dot3(r_test, cr_bc)
        d1 = dot3(va, cross3(r_test, vc))
        d2 = dot3(va, cross3(vb, r_test))
        assert d0 != ZERO and d1 != ZERO and d2 != ZERO
        if d0.is_pos() and d1.is_pos() and d2.is_pos():
            ray_hits += 1

        cr_ca = cross3(vc, va)
        cr_ab = cross3(va, vb)
        hx = (cr_bc[0] + cr_ca[0] + cr_ab[0]) / det
        hy = (cr_bc[1] + cr_ca[1] + cr_ab[1]) / det
        hz = (cr_bc[2] + cr_ca[2] + cr_ab[2]) / det
        assert dot3((hx, hy, hz), va) == ONE
        assert dot3((hx, hy, hz), vb) == ONE
        assert dot3((hx, hy, hz), vc) == ONE
        hn2 = hx*hx + hy*hy + hz*hz
        if max_h_norm2 is None or max_h_norm2 < hn2:
            max_h_norm2 = hn2

    for u_e, v_e in list(directed_edges):
        assert (v_e, u_e) in directed_edges, "Open boundary edge in 2-manifold!"
    assert ray_hits == 1, f"Winding number != 1: {ray_hits}"
    assert max_h_norm2 is not None and max_h_norm2.is_pos()
    eta_sq = ONE / max_h_norm2

    # [Step 3] Exact (H_3 x Z_AB) signed orbit partition over Q(sqrt(5))^3
    pos_lut = {((q[0].a, q[0].b), (q[1].a, q[1].b), (q[2].a, q[2].b)): (i, 1) for i, q in enumerate(exact_axes)}
    neg_lut = {((-q[0].a, -q[0].b), (-q[1].a, -q[1].b), (-q[2].a, -q[2].b)): (i, -1) for i, q in enumerate(exact_axes)}
    lut = {**pos_lut, **neg_lut}
    assert len(lut) == 2 * m, "Duplicate or antipodal axis collision in 3D lookup table!"

    perm = np.zeros((120, m), dtype=np.int32)
    sgn = np.zeros((120, m), dtype=np.int8)
    for g_idx, g in enumerate(group):
        for i, q in enumerate(exact_axes):
            rq = tuple(sum((g[r][c] * q[c] for c in range(3)), ZERO) for r in range(3))
            rk = ((rq[0].a, rq[0].b), (rq[1].a, rq[1].b), (rq[2].a, rq[2].b))
            assert rk in lut, "H_3 symmetry invariance failed!"
            perm[g_idx, i], sgn[g_idx, i] = lut[rk]

    orbit_id = np.full((m, m), -2, dtype=np.int32)
    orbit_eps = np.zeros((m, m), dtype=np.int8)
    orbit_sizes: List[int] = []
    orbit_gram: List[QSqrt5] = []
    oid = 0
    for i in range(m):
        for j in range(m):
            if orbit_id[i, j] != -2:
                continue
            pi, pj = perm[:, i], perm[:, j]
            ss = sgn[:, i] * sgn[:, j]
            pair_sign: Dict[Tuple[int, int], int] = {}
            annihilated = False
            for k in range(120):
                s_val = int(ss[k])
                for a_i, b_j in ((int(pi[k]), int(pj[k])), (int(pj[k]), int(pi[k]))):
                    if (a_i, b_j) in pair_sign:
                        if pair_sign[(a_i, b_j)] != s_val:
                            annihilated = True
                    else:
                        pair_sign[(a_i, b_j)] = s_val
            if annihilated:
                for a_i, b_j in pair_sign:
                    orbit_id[a_i, b_j] = -1
                    orbit_eps[a_i, b_j] = 0
                assert dot3(exact_axes[i], exact_axes[j]) == ZERO
            else:
                for (a_i, b_j), s_val in pair_sign.items():
                    orbit_id[a_i, b_j] = oid
                    orbit_eps[a_i, b_j] = s_val
                assert pair_sign[(i, j)] == 1
                orbit_sizes.append(len(pair_sign))
                orbit_gram.append(dot3(exact_axes[i], exact_axes[j]))
                oid += 1

    D = oid
    assert D == int(cert["D_orbits"])

    # [Step 4] Pure-integer local-polytope decomposition & L_{1,inf} residual certification
    sigs_bits = np.unpackbits(np.frombuffer(_unz(cert["sigs_packbits_zlib_b64"]), dtype=np.uint8))[: K * m]
    taus_bits = np.unpackbits(np.frombuffer(_unz(cert["taus_packbits_zlib_b64"]), dtype=np.uint8))[: K * m]
    sigs = np.where(sigs_bits.reshape(K, m) > 0, 1, -1).astype(np.int8)
    taus = np.where(taus_bits.reshape(K, m) > 0, 1, -1).astype(np.int8)
    w_nums: List[int] = json.loads(_unz(cert["w_nums_zlib_b64"]).decode("ascii"))
    assert len(w_nums) == K and all(isinstance(wn, int) and wn >= 0 for wn in w_nums)

    oid_flat = orbit_id.ravel()
    eps_flat = orbit_eps.ravel().astype(np.int8)
    valid = oid_flat >= 0
    oid_v = oid_flat[valid]
    eps_v = eps_flat[valid]

    acc_int = [0] * D
    for k in range(K):
        wn = w_nums[k]
        if wn == 0:
            continue
        prod = eps_v * np.outer(sigs[k], taus[k]).ravel()[valid]
        pos_c = np.bincount(oid_v[prod > 0], minlength=D)
        neg_c = np.bincount(oid_v[prod < 0], minlength=D)
        for o in range(D):
            acc_int[o] += wn * (int(pos_c[o]) - int(neg_c[o]))

    sum_w_rat = Fraction(sum(w_nums), W_DEN)
    model_x = [Fraction(acc_int[o], W_DEN * orbit_sizes[o]) for o in range(D)]
    diff_abs = [abs(orbit_gram[o] - model_x[o]) for o in range(D)]

    eps_1inf = ZERO
    for j in range(m):
        cmax = ZERO
        for o in set(int(x) for x in orbit_id[:, j] if x >= 0):
            if cmax < diff_abs[o]:
                cmax = diff_abs[o]
        eps_1inf = eps_1inf + cmax

    K_fin = eps_1inf + sum_w_rat
    kg3_plain_exact = K_fin / eta_sq

    if "eta_sq_qsqrt5" in cert:
        assert eta_sq.a == Fraction(cert["eta_sq_qsqrt5"][0]) and eta_sq.b == Fraction(cert["eta_sq_qsqrt5"][1])
    if "K0_exact_qsqrt5" in cert:
        assert K_fin.a == Fraction(cert["K0_exact_qsqrt5"][0]) and K_fin.b == Fraction(cert["K0_exact_qsqrt5"][1])
    if "kg3_exact_qsqrt5" in cert:
        assert kg3_plain_exact.a == Fraction(cert["kg3_exact_qsqrt5"][0]) and kg3_plain_exact.b == Fraction(cert["kg3_exact_qsqrt5"][1])

    assert kg3_plain_exact <= target_ub, "Exact Q(sqrt(5)) K_G(3) plain bound check failed!"
    assert target_ub < Fraction(14546, 10000), "Did not improve on Designolle et al. 2023 (1.4546 < 1.4546336567...)!"

    # [Step 5] Exact Unit-Norm Transfer + S^2 Common-Rotation Averaging Certification
    rot = certify_unit_norm_rotation_exact(3, norms_sq, eta_sq, K_fin, a_rot=a_rot)
    kg3_rot_exact = rot["kg_rot_exact"]
    assert isinstance(kg3_rot_exact, QSqrt5) and kg3_rot_exact < kg3_plain_exact

    return {
        "dim": 3,
        "freq": cert.get("freq"),
        "m_axes": m,
        "D_orbits": D,
        "K_atoms": K,
        "n_simplices": n_tris,
        "sum_w": sum_w_rat,
        "eps_1inf": eps_1inf,
        "K_fin": K_fin,
        "eta_sq": eta_sq,
        "plain_exact": kg3_plain_exact,
        "plain_ub": target_ub,
        **rot,
    }


def verify_kg4_pure_exact(cert_path: str, a_rot: Fraction | None = None) -> Dict[str, object]:
    """ZERO-FLOAT exact algebraic verification of an H_4 (600-cell) certificate for K_G(4)
    (plain star-shrinking plus exact unit-norm transfer and S^3 common-rotation averaging).
    Supports both v1 (`archive_v1/`, freq = 3) and v2 (freq = 4) certificate schemas.
    """
    with open(cert_path, "r", encoding="utf-8") as f:
        cert = json.load(f)

    m = int(cert["m_axes"])
    K = int(cert["K_atoms"])
    n_tets = int(cert["n_simplices"])
    W_DEN = int(cert["w_den"])
    assert W_DEN > 0, "Weight denominator W_DEN must be strictly positive!"
    target_ub = Fraction(cert["certified_rational_upper_bound"])

    def dot4(u, v) -> QSqrt5:
        return u[0]*v[0] + u[1]*v[1] + u[2]*v[2] + u[3]*v[3]

    def det3_q(a0, a1, a2, b0, b1, b2, c0, c1, c2) -> QSqrt5:
        return a0*(b1*c2 - b2*c1) - a1*(b0*c2 - b2*c0) + a2*(b0*c1 - b1*c0)

    def det4(v0, v1, v2, v3) -> QSqrt5:
        m0 = det3_q(v1[1], v1[2], v1[3], v2[1], v2[2], v2[3], v3[1], v3[2], v3[3])
        m1 = det3_q(v1[0], v1[2], v1[3], v2[0], v2[2], v2[3], v3[0], v3[2], v3[3])
        m2 = det3_q(v1[0], v1[1], v1[3], v2[0], v2[1], v2[3], v3[0], v3[1], v3[3])
        m3 = det3_q(v1[0], v1[1], v1[2], v2[0], v2[1], v2[2], v3[0], v3[1], v3[2])
        return v0[0]*m0 - v0[1]*m1 + v0[2]*m2 - v0[3]*m3

    raw_axes = json.loads(_unz(cert["exact_axes_qsqrt5_zlib_b64"]).decode("ascii"))
    assert len(raw_axes) == m
    exact_axes = [
        (QSqrt5(Fraction(q[0][0]), Fraction(q[0][1])),
         QSqrt5(Fraction(q[1][0]), Fraction(q[1][1])),
         QSqrt5(Fraction(q[2][0]), Fraction(q[2][1])),
         QSqrt5(Fraction(q[3][0]), Fraction(q[3][1])))
        for q in raw_axes
    ]
    norms_sq = [dot4(q, q) for q in exact_axes]
    assert all(ns.is_pos() for ns in norms_sq), "Zero-norm 4D axis found!"

    # [Step 1] Exact H_4 (order 14,400) reflection generators over Q(sqrt(5))^4
    HALF = QSqrt5(Fraction(1, 2), 0)
    H_PHI = PHI / 2
    H_IPHI = INV_PHI / 2
    gen_roots = [
        (ONE, ZERO, ZERO, ZERO),
        (ZERO, ONE, ZERO, ZERO),
        (-HALF, -HALF, -HALF, -HALF),
        (-H_PHI, -HALF, -H_IPHI, ZERO),
        (-H_PHI, -HALF, H_IPHI, ZERO),
    ]
    exact_gens = []
    for u in gen_roots:
        assert dot4(u, u) == ONE, "H_4 root not exact unit norm!"
        exact_gens.append([[(ONE if r == c else ZERO) - 2 * u[r] * u[c] for c in range(4)] for r in range(4)])

    pos_lut = {((q[0].a, q[0].b), (q[1].a, q[1].b), (q[2].a, q[2].b), (q[3].a, q[3].b)): (i, 1) for i, q in enumerate(exact_axes)}
    neg_lut = {((-q[0].a, -q[0].b), (-q[1].a, -q[1].b), (-q[2].a, -q[2].b), (-q[3].a, -q[3].b)): (i, -1) for i, q in enumerate(exact_axes)}
    lut = {**pos_lut, **neg_lut}
    assert len(lut) == 2 * m, "Duplicate or antipodal axis collision in 4D lookup table!"

    gen_perms = []
    for R in exact_gens:
        p_arr = np.zeros(m, dtype=np.int32)
        s_arr = np.zeros(m, dtype=np.int8)
        for i, q in enumerate(exact_axes):
            rq = tuple(sum((R[r][c] * q[c] for c in range(4)), ZERO) for r in range(4))
            rk = ((rq[0].a, rq[0].b), (rq[1].a, rq[1].b), (rq[2].a, rq[2].b), (rq[3].a, rq[3].b))
            assert rk in lut, "Exact H_4 reflection invariance failed!"
            p_arr[i], s_arr[i] = lut[rk]
        gen_perms.append((p_arr, s_arr))

    span_idx = [i * (m // 16) for i in range(16)]
    def pkey(pa, sa):
        return tuple(int(pa[i]) * int(sa[i]) * 2 + (1 if sa[i] > 0 else 0) for i in span_idx)

    id_p = np.arange(m, dtype=np.int32)
    id_s = np.ones(m, dtype=np.int8)
    seen_g = {pkey(id_p, id_s): (id_p, id_s, 1)}
    queue = [(id_p, id_s, 1)]
    while queue:
        cp, cs, cdet = queue.pop()
        for gp, gs in gen_perms:
            np_arr = cp[gp]
            ns_arr = cs[gp] * gs
            ndet = -cdet
            k = pkey(np_arr, ns_arr)
            if k not in seen_g:
                seen_g[k] = (np_arr, ns_arr, ndet)
                queue.append((np_arr, ns_arr, ndet))
    assert len(seen_g) == 14400, f"Expected |H_4| = 14400, got {len(seen_g)}"

    all_perms = np.array([v[0] for v in seen_g.values()], dtype=np.int32)
    all_sgns = np.array([v[1] for v in seen_g.values()], dtype=np.int8)
    all_dets = np.array([v[2] for v in seen_g.values()], dtype=np.int8)

    # [Step 2] Certify exact 4D S^3 star-triangulation (closed 3-cycle + det4 > 0 + pure-integer ray witness = 1)
    full_exact = exact_axes + [(-q[0], -q[1], -q[2], -q[3]) for q in exact_axes]
    full_perm = np.zeros((14400, 2 * m), dtype=np.int32)
    for g in range(14400):
        p_pos, s_pos = all_perms[g], all_sgns[g]
        full_perm[g, :m] = np.where(s_pos > 0, p_pos, p_pos + m)
        full_perm[g, m:] = np.where(s_pos > 0, p_pos + m, p_pos)

    tets_arr = np.frombuffer(_unz(cert["oriented_tets_int16_zlib_b64"]), dtype=np.int16).reshape(n_tets, 4)
    ray_wit = np.frombuffer(_unz(cert["ray_witness_uint8_zlib_b64"]), dtype=np.uint8)
    assert len(ray_wit) == n_tets

    oriented_tets = [(int(r[0]), int(r[1]), int(r[2]), int(r[3])) for r in tets_arr]

    def canon_face3(u: int, v: int, w: int) -> Tuple[Tuple[int, int, int], int]:
        arr = [u, v, w]
        flips = 1
        if arr[0] > arr[1]: arr[0], arr[1] = arr[1], arr[0]; flips = -flips
        if arr[1] > arr[2]: arr[1], arr[2] = arr[2], arr[1]; flips = -flips
        if arr[0] > arr[1]: arr[0], arr[1] = arr[1], arr[0]; flips = -flips
        return (arr[0], arr[1], arr[2]), flips

    face_balance: Dict[Tuple[int, int, int], int] = {}
    for ia, ib, ic, id_ in oriented_tets:
        assert 0 <= ia < 2 * m and 0 <= ib < 2 * m and 0 <= ic < 2 * m and 0 <= id_ < 2 * m
        for u_f, v_f, w_f, sf in ((ib, ic, id_, 1), (ia, ic, id_, -1), (ia, ib, id_, 1), (ia, ib, ic, -1)):
            cf, s0 = canon_face3(u_f, v_f, w_f)
            face_balance[cf] = face_balance.get(cf, 0) + sf * s0
    assert all(v == 0 for v in face_balance.values()), "Open boundary 2-face in 4D triangulation!"

    def perm4_sign(src, dst) -> int:
        pos = {v: idx for idx, v in enumerate(dst)}
        p = [pos[v] for v in src]
        inv = sum(1 for a_i in range(4) for b_j in range(a_i + 1, 4) if p[a_i] > p[b_j])
        return -1 if (inv & 1) else 1

    # Note: The axis/vertex set V is strictly H_4-invariant across all 14,400 elements, whereas
    # SciPy's ConvexHull triangulates coplanar 4D faces asymmetrically, so the boundary
    # triangulation is NOT assumed H_4-equivariant. We certify partial T = 0 and ray winding = 1
    # over all n_tets simplices, verify det4 > 0 and ||h_vec||^2 directly on every unvisited
    # simplex, propagate ONLY to exact H_4 images that are present in tet_lookup with matching
    # orientation (perm4_sign * det(g) == +1), and assert full coverage via np.all(visited_tet).
    tet_lookup = {tuple(sorted(t)): idx for idx, t in enumerate(oriented_tets)}
    assert len(tet_lookup) == n_tets, "Duplicate 4D simplex in triangulation!"
    visited_tet = np.zeros(n_tets, dtype=bool)
    ONE4 = (ONE, ONE, ONE, ONE)
    max_h_norm2: QSqrt5 | None = None

    for tidx, (ia, ib, ic, id_) in enumerate(oriented_tets):
        if visited_tet[tidx]:
            continue
        v0, v1, v2, v3 = full_exact[ia], full_exact[ib], full_exact[ic], full_exact[id_]
        D_tet = det4(v0, v1, v2, v3)
        assert D_tet.is_pos(), "Non-positive 4D simplex determinant!"
        c0 = (v0[0], v1[0], v2[0], v3[0])
        c1 = (v0[1], v1[1], v2[1], v3[1])
        c2 = (v0[2], v1[2], v2[2], v3[2])
        c3 = (v0[3], v1[3], v2[3], v3[3])
        h_vec = (
            det4(ONE4, c1, c2, c3) / D_tet,
            det4(c0, ONE4, c2, c3) / D_tet,
            det4(c0, c1, ONE4, c3) / D_tet,
            det4(c0, c1, c2, ONE4) / D_tet,
        )
        for vc in (v0, v1, v2, v3):
            assert dot4(h_vec, vc) == ONE
        hn2 = dot4(h_vec, h_vec)
        if max_h_norm2 is None or max_h_norm2 < hn2:
            max_h_norm2 = hn2
        visited_tet[tidx] = True

        ga, gb, gc, gd = full_perm[:, ia], full_perm[:, ib], full_perm[:, ic], full_perm[:, id_]
        for g_idx in range(14400):
            src_t = (int(ga[g_idx]), int(gb[g_idx]), int(gc[g_idx]), int(gd[g_idx]))
            u_idx = tet_lookup.get(tuple(sorted(src_t)), -1)
            if u_idx >= 0 and not visited_tet[u_idx]:
                assert perm4_sign(src_t, oriented_tets[u_idx]) * int(all_dets[g_idx]) == 1
                visited_tet[u_idx] = True
    assert bool(np.all(visited_tet)), "Not all 4D simplices were certified!"

    # Pure-integer exact Q(sqrt(5)) ray winding = 1 check using stored witness index j_min in {0,1,2,3} or 4 (hit)
    r_test = (QSqrt5(1, 0), QSqrt5(2, 0), QSqrt5(3, 0), QSqrt5(5, 0))
    ray_hits = 0
    for tidx, (ia, ib, ic, id_) in enumerate(oriented_tets):
        va, vb, vc, vd = full_exact[ia], full_exact[ib], full_exact[ic], full_exact[id_]
        w_code = int(ray_wit[tidx])
        if w_code == 4:
            d0 = det4(r_test, vb, vc, vd)
            d1 = det4(va, r_test, vc, vd)
            d2 = det4(va, vb, r_test, vd)
            d3 = det4(va, vb, vc, r_test)
            assert d0.is_pos() and d1.is_pos() and d2.is_pos() and d3.is_pos(), "Hit simplex failed det4 > 0!"
            ray_hits += 1
        else:
            assert 0 <= w_code <= 3
            if w_code == 0: dj = det4(r_test, vb, vc, vd)
            elif w_code == 1: dj = det4(va, r_test, vc, vd)
            elif w_code == 2: dj = det4(va, vb, r_test, vd)
            else: dj = det4(va, vb, vc, r_test)
            assert (-dj).is_pos(), "Non-hit simplex failed exact separating hyperplane det4 < 0!"
    assert ray_hits == 1, f"Expected S^3 winding number 1, got {ray_hits}"

    assert max_h_norm2 is not None and max_h_norm2.is_pos()
    eta_sq = ONE / max_h_norm2

    # [Step 3] Exact (H_4 x Z_AB) signed orbit decomposition & local-polytope verification
    orbit_id = np.full((m, m), -2, dtype=np.int32)
    orbit_eps = np.zeros((m, m), dtype=np.int8)
    orbit_sizes: List[int] = []
    orbit_gram: List[QSqrt5] = []
    oid = 0
    for i in range(m):
        for j in range(m):
            if orbit_id[i, j] != -2:
                continue
            pi, pj = all_perms[:, i], all_perms[:, j]
            ss = all_sgns[:, i] * all_sgns[:, j]
            all_ab = np.concatenate([pi * m + pj, pj * m + pi])
            all_ss = np.concatenate([ss, ss])
            order = np.argsort(all_ab)
            s_ab, s_ss = all_ab[order], all_ss[order]
            u_ab, first_idx = np.unique(s_ab, return_index=True)
            max_s = np.maximum.reduceat(s_ss, first_idx)
            min_s = np.minimum.reduceat(s_ss, first_idx)
            if np.any(max_s != min_s):
                orbit_id[u_ab // m, u_ab % m] = -1
                orbit_eps[u_ab // m, u_ab % m] = 0
                assert dot4(exact_axes[i], exact_axes[j]) == ZERO
            else:
                ref_pos = int(np.searchsorted(u_ab, i * m + j))
                adj_s = (max_s * int(max_s[ref_pos])).astype(np.int8)
                orbit_id[u_ab // m, u_ab % m] = oid
                orbit_eps[u_ab // m, u_ab % m] = adj_s
                orbit_sizes.append(len(u_ab))
                orbit_gram.append(dot4(exact_axes[i], exact_axes[j]))
                oid += 1

    D = oid
    assert D == int(cert["D_orbits"])

    sigs_bits = np.unpackbits(np.frombuffer(_unz(cert["sigs_packbits_zlib_b64"]), dtype=np.uint8))[: K * m]
    taus_bits = np.unpackbits(np.frombuffer(_unz(cert["taus_packbits_zlib_b64"]), dtype=np.uint8))[: K * m]
    sigs = np.where(sigs_bits.reshape(K, m) > 0, 1, -1).astype(np.int8)
    taus = np.where(taus_bits.reshape(K, m) > 0, 1, -1).astype(np.int8)
    w_nums: List[int] = json.loads(_unz(cert["w_nums_zlib_b64"]).decode("ascii"))
    assert len(w_nums) == K and all(isinstance(wn, int) and wn >= 0 for wn in w_nums)

    oid_flat = orbit_id.ravel()
    eps_flat = orbit_eps.ravel().astype(np.int8)
    valid = oid_flat >= 0
    oid_v, eps_v = oid_flat[valid], eps_flat[valid]

    acc_int = [0] * D
    for k, wn in enumerate(w_nums):
        if wn == 0:
            continue
        prod = eps_v * np.outer(sigs[k], taus[k]).ravel()[valid]
        pos_c = np.bincount(oid_v[prod > 0], minlength=D)
        neg_c = np.bincount(oid_v[prod < 0], minlength=D)
        for o in range(D):
            acc_int[o] += wn * (int(pos_c[o]) - int(neg_c[o]))

    sum_w_rat = Fraction(sum(w_nums), W_DEN)
    model_x = [Fraction(acc_int[o], W_DEN * orbit_sizes[o]) for o in range(D)]
    diff_abs = [abs(orbit_gram[o] - model_x[o]) for o in range(D)]

    eps_1inf = ZERO
    for j in range(m):
        cmax = ZERO
        for o in set(int(x) for x in orbit_id[:, j] if x >= 0):
            if cmax < diff_abs[o]:
                cmax = diff_abs[o]
        eps_1inf = eps_1inf + cmax

    K_fin = eps_1inf + sum_w_rat
    kg4_plain_exact = K_fin / eta_sq

    if "eta_sq_qsqrt5" in cert:
        assert eta_sq.a == Fraction(cert["eta_sq_qsqrt5"][0]) and eta_sq.b == Fraction(cert["eta_sq_qsqrt5"][1])
    if "K0_exact_qsqrt5" in cert:
        assert K_fin.a == Fraction(cert["K0_exact_qsqrt5"][0]) and K_fin.b == Fraction(cert["K0_exact_qsqrt5"][1])
    if "kg4_exact_qsqrt5" in cert:
        assert kg4_plain_exact.a == Fraction(cert["kg4_exact_qsqrt5"][0]) and kg4_plain_exact.b == Fraction(cert["kg4_exact_qsqrt5"][1])

    assert kg4_plain_exact <= target_ub, "Exact Q(sqrt(5))^4 K_G(4) plain bound check failed!"
    # Elementary rational proof that target_ub < 25/16 < pi/2:
    # Since sin(x) < x - x^3/6 + x^5/120 for all x > 0, evaluating at x = 25/48 gives < 1/2 = sin(pi/6), so 25/48 < pi/6 => 25/16 < pi/2.
    x_rat = Fraction(25, 48)
    assert x_rat - (x_rat ** 3) / 6 + (x_rat ** 5) / 120 < Fraction(1, 2)
    assert target_ub < Fraction(25, 16)

    # [Step 4] Exact Unit-Norm Transfer + S^3 Common-Rotation Averaging Certification
    rot = certify_unit_norm_rotation_exact(4, norms_sq, eta_sq, K_fin, a_rot=a_rot)
    kg4_rot_exact = rot["kg_rot_exact"]
    assert isinstance(kg4_rot_exact, QSqrt5) and kg4_rot_exact < kg4_plain_exact

    return {
        "dim": 4,
        "freq": cert.get("freq", 4 if cert.get("label") == "H4_freq4_unwarped" else None),
        "m_axes": m,
        "D_orbits": D,
        "K_atoms": K,
        "n_simplices": n_tets,
        "sum_w": sum_w_rat,
        "eps_1inf": eps_1inf,
        "K_fin": K_fin,
        "eta_sq": eta_sq,
        "plain_exact": kg4_plain_exact,
        "plain_ub": target_ub,
        **rot,
    }


def enforce_ast_zero_float_gate() -> None:
    """Syntactically audit all algebraic proof verifiers and helpers to ensure
    ZERO float literals, ZERO calls to float(), sqrt, ConvexHull, linalg, or np.float64."""
    banned_names = {"float", "float16", "float32", "float64", "sqrt", "ConvexHull", "linalg", "solve", "to_float"}
    audited_objs = (
        QSqrt5,
        int_floor_root,
        qsqrt5_rat_ceil,
        certify_unit_norm_rotation_exact,
        verify_kg3_pure_exact,
        verify_kg4_pure_exact,
    )
    for obj in audited_objs:
        tree = ast.parse(inspect.getsource(obj))
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, float):
                raise AssertionError(f"Float literal {node.value} found in {obj.__name__}!")
            if isinstance(node, ast.Name) and node.id in banned_names:
                raise AssertionError(f"Banned float identifier '{node.id}' found in {obj.__name__}!")
            if isinstance(node, ast.Attribute) and node.attr in banned_names:
                raise AssertionError(f"Banned float attribute '{node.attr}' found in {obj.__name__}!")


def main() -> None:
    parser = argparse.ArgumentParser(description="Standalone zero-float verification suite for Grothendieck-Coxeter bounds.")
    parser.add_argument(
        "--skip-archive",
        action="store_true",
        help="Skip Gate 4 verification of archive_v1/ intermediate Table-2 certificates.",
    )
    parser.add_argument(
        "--verify-archive",
        action="store_true",
        help="Explicitly enable Gate 4 verification of archive_v1/ certificates (enabled by default when present).",
    )
    args = parser.parse_args()

    t0 = time.time()
    print("=========================================================================")
    print(" GROTHENDIECK-COXETER BOUNDS: STANDALONE ZERO-FLOAT VERIFICATION SUITE")
    print("=========================================================================")

    # [0] Syntactic Zero-Float AST Audit
    enforce_ast_zero_float_gate()
    print("[PASS] Gate 0: Syntactic AST Audit — 0 float literals/calls in algebraic proof verifiers!")

    # [1] 100-Digit Outward-Rounded mpmath.iv Sonine-Gegenbauer-Bessel & Jacobi-Anger Identity
    from certify_bessel_gegenbauer_iv import certify_krivine_s_d, bessel_j_iv
    import mpmath as mp
    from mpmath import iv
    _, kg3_sg = certify_krivine_s_d(3)
    _, kg4_sg = certify_krivine_s_d(4)
    assert iv.pi / iv.mpf(2) in kg4_sg, "d=4 Sonine-Gegenbauer bound did not enclose pi/2!"
    s_ja = iv.mpf(0)
    for k in range(1, 36):
        s_ja += iv.mpf(8 * k * k) * bessel_j_iv(4 * k, iv.mpf(1))
    assert abs(s_ja - iv.mpf(1)).b < mp.mpf("1e-75")
    print(f"[PASS] Gate 1: 100-Digit mpmath.iv Sonine-Gegenbauer-Bessel & d=4 Jacobi-Anger Identity (K_G^SG(3)={mp.nstr(kg3_sg.a, 12)}, K_G^SG(4)=pi/2)!")

    def fmt_frac(fr: Fraction, digits: int = 12) -> str:
        return mp.nstr(mp.mpf(fr.numerator) / fr.denominator, digits)

    # [2] Pure-Exact Q(sqrt(5))^3 Verification of K_G(3) Upper Bounds (H_3, freq = 10)
    t3 = time.time()
    res3 = verify_kg3_pure_exact(os.path.join(HERE, "kg3_h3_exact_certificate.json"))
    ub3_plain: Fraction = res3["plain_ub"]  # type: ignore[assignment]
    ub3_rot: Fraction = res3["rot_ub"]  # type: ignore[assignment]
    assert ub3_plain < Fraction(454154333, 312500000), "f=10 plain bound did not strictly improve f=9!"
    assert ub3_rot <= Fraction(1449100, 1000000), "f=10 rotation bound exceeded 1.449100!"
    v3_plain_lb = Fraction(1, 1) / ub3_plain
    v3_rot_lb = Fraction(1, 1) / ub3_rot
    print(f"[PASS] Gate 2: Pure-Exact Q(sqrt(5))^3 H_3 (freq = 10) Certificate verified in {time.time()-t3:.2f}s:")
    print(f"       Plain shrinking:   K_G(3) <= {ub3_plain} ({fmt_frac(ub3_plain)}),  v_c^proj >= {v3_plain_lb} ({fmt_frac(v3_plain_lb)})")
    print(f"       S^2 rotation avg:  K_G(3) <= {ub3_rot} ({fmt_frac(ub3_rot)}),  v_c^proj >= {v3_rot_lb} ({fmt_frac(v3_rot_lb)})  [a={res3['a']}, h0={fmt_frac(res3['h0'])}]")

    # [3] Pure-Exact Q(sqrt(5))^4 Verification of K_G(4) Upper Bounds (H_4, freq = 4)
    t4 = time.time()
    res4 = verify_kg4_pure_exact(os.path.join(HERE, "kg4_h4_exact_certificate.json"))
    ub4_plain: Fraction = res4["plain_ub"]  # type: ignore[assignment]
    ub4_rot: Fraction = res4["rot_ub"]  # type: ignore[assignment]
    assert ub4_plain < Fraction(154, 100), "f=4 plain bound did not lie below 1.54!"
    assert ub4_plain < Fraction(3886107027, 2500000000), "f=4 plain bound did not strictly improve f=3!"
    assert ub4_rot <= Fraction(1533456, 1000000) < Fraction(154, 100) < Fraction(25, 16)
    v4_plain_lb = Fraction(1, 1) / ub4_plain
    v4_rot_lb = Fraction(1, 1) / ub4_rot
    print(f"[PASS] Gate 3: Pure-Exact Q(sqrt(5))^4 H_4 (freq = 4) Certificate verified in {time.time()-t4:.2f}s:")
    print(f"       Plain shrinking:   K_G(4) <= {ub4_plain} ({fmt_frac(ub4_plain)} < 1.54 < 25/16 < pi/2),  v_c^proj >= {v4_plain_lb} ({fmt_frac(v4_plain_lb)})")
    print(f"       S^3 rotation avg:  K_G(4) <= {ub4_rot} ({fmt_frac(ub4_rot)} < 1.54 < 25/16 < pi/2),  v_c^proj >= {v4_rot_lb} ({fmt_frac(v4_rot_lb)})  [a={res4['a']}, h0={fmt_frac(res4['h0'])}]")

    # [4] Archive v1 Table-2 Certificates (H_3 freq = 9 & H_4 freq = 3)
    arch3 = os.path.join(HERE, "archive_v1", "kg3_h3_exact_certificate.json")
    arch4 = os.path.join(HERE, "archive_v1", "kg4_h4_exact_certificate.json")
    if not args.skip_archive and (args.verify_archive or (os.path.isfile(arch3) and os.path.isfile(arch4))):
        ta3 = time.time()
        ra3 = verify_kg3_pure_exact(arch3)
        ub3a_p: Fraction = ra3["plain_ub"]  # type: ignore[assignment]
        ub3a_r: Fraction = ra3["rot_ub"]  # type: ignore[assignment]
        assert ub3_plain < ub3a_p and ub3_rot < ub3a_r
        print(f"[PASS] Gate 4a: Archive v1 H_3 (freq = 9) Certificate verified in {time.time()-ta3:.2f}s:")
        print(f"       Plain shrinking:   K_G(3) <= {ub3a_p} ({fmt_frac(ub3a_p)}),  v_c^proj >= {Fraction(1,1)/ub3a_p} ({fmt_frac(Fraction(1,1)/ub3a_p)})")
        print(f"       S^2 rotation avg:  K_G(3) <= {ub3a_r} ({fmt_frac(ub3a_r)}),  v_c^proj >= {Fraction(1,1)/ub3a_r} ({fmt_frac(Fraction(1,1)/ub3a_r)})  [a={ra3['a']}, h0={fmt_frac(ra3['h0'])}]")

        ta4 = time.time()
        ra4 = verify_kg4_pure_exact(arch4)
        ub4a_p: Fraction = ra4["plain_ub"]  # type: ignore[assignment]
        ub4a_r: Fraction = ra4["rot_ub"]  # type: ignore[assignment]
        assert ub4_plain < ub4a_p and ub4_rot < ub4a_r
        print(f"[PASS] Gate 4b: Archive v1 H_4 (freq = 3) Certificate verified in {time.time()-ta4:.2f}s:")
        print(f"       Plain shrinking:   K_G(4) <= {ub4a_p} ({fmt_frac(ub4a_p)}),  v_c^proj >= {Fraction(1,1)/ub4a_p} ({fmt_frac(Fraction(1,1)/ub4a_p)})")
        print(f"       S^3 rotation avg:  K_G(4) <= {ub4a_r} ({fmt_frac(ub4a_r)}),  v_c^proj >= {Fraction(1,1)/ub4a_r} ({fmt_frac(Fraction(1,1)/ub4a_r)})  [a={ra4['a']}, h0={fmt_frac(ra4['h0'])}]")

    print("=========================================================================")
    print(f" ALL ZERO-FLOAT VERIFICATION GATES PASSED CLEANLY IN {time.time()-t0:.2f}s (EXIT 0)")
    print("=========================================================================")


if __name__ == "__main__":
    main()
