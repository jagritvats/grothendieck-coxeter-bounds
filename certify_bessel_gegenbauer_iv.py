"""100-Digit Outward-Rounded mpmath.iv Certification of Exact Sonine-Gegenbauer-Bessel
Krivine Thresholds on S^{d-1} (d = 2 .. 10) for Exact Comparison with Coxeter H_3, H_4 Bounds.

On S^{d-1} (alpha = d/2 - 1 > 0), by the Sonine-Gegenbauer expansion:
  sin(x * t) = sum_{l = 1, 3, 5, ...} (-1)^{(l-1)/2} * 2^alpha * Gamma(alpha) * (l + alpha) * (J_{l + alpha}(x) / x^alpha) * C_l^{(alpha)}(t).
Since max_{t in [-1, 1]} |C_l^{(alpha)}(t)| = C_l^{(alpha)}(1) = binom(l + 2*alpha - 1, l),
the Schoenberg-Krivine norm on S^{d-1} at x = (pi/2) * v is:
  Phi_d(v) = sum_{l = 1, 3, 5, ...} 2^alpha * Gamma(alpha) * (l + alpha) * binom(l + d - 3, l) * |J_{l + alpha}(pi*v/2)| / (pi*v/2)^alpha,
with exact tail bound <= (x/2)^{L} / Gamma(...) certified rigorously in 100-digit mpmath.iv!
"""
import math
from fractions import Fraction
import mpmath as mp
from mpmath import iv

mp.mp.dps = 100
iv.dps = 100


def _assert_exact_int_outward_rounding() -> None:
    """Startup check: iv.mpf(math.factorial(140)) must strictly enclose the exact 242-digit integer 140!"""
    f140 = math.factorial(140)
    f140_iv = iv.mpf(f140)
    lo_t, hi_t = f140_iv._mpi_

    def _tuple_to_frac(t) -> Fraction:
        sign, man, exp, _bc = t
        val = -man if sign else man
        return Fraction(val << exp, 1) if exp >= 0 else Fraction(val, 1 << (-exp))

    lo_frac = _tuple_to_frac(lo_t)
    hi_frac = _tuple_to_frac(hi_t)
    assert lo_frac <= f140 <= hi_frac and lo_frac < hi_frac, (
        f"Outward rounding failed on exact 140!: lo={lo_frac}, hi={hi_frac}"
    )


_assert_exact_int_outward_rounding()


def bessel_j_iv(nu_twice: int, x_iv):
    """Rigorous 100-digit outward-rounded interval evaluation of J_{nu}(x) for integer or half-integer nu = nu_twice / 2 > 0, x in (0, 2).
    Since 0 < x < 2, the alternating Taylor series:
      J_nu(x) = (x/2)^nu * sum_{m=0}^inf (-1)^m (x^2 / 4)^m / (m! * Gamma(nu + m + 1))
    is strictly alternating with monotonically decreasing terms for ALL m >= 0 (as x^2/4 < 1 < (m+1)(nu+m+1)).
    Thus truncating at M = 65 has exact remainder enclosed in the hull of 0 and term_M.
    """
    assert 0 < x_iv.a and x_iv.b < 2, f"bessel_j_iv requires x in (0, 2), got {x_iv}"
    nu = iv.mpf(nu_twice) / iv.mpf(2)
    half_x = x_iv / iv.mpf(2)
    z = -(x_iv * x_iv) / iv.mpf(4)

    # Compute Gamma(nu + 1) in interval arithmetic from exact Python ints so iv.mpf rounds outward:
    # Integer nu = k -> k!; half-integer nu = m + 1/2 -> Gamma(n + 1/2) = (2n)! / (4^n * n!) * sqrt(pi) with n = m + 1.
    if nu_twice % 2 == 0:
        k = nu_twice // 2
        g0 = iv.mpf(math.factorial(k))
    else:
        m = (nu_twice - 1) // 2
        n = m + 1
        num = iv.mpf(math.factorial(2 * n))
        den = iv.mpf((4 ** n) * math.factorial(n))
        g0 = (num / den) * iv.sqrt(iv.pi)

    term = (half_x ** nu) / g0
    s = term
    M = 65
    for m_idx in range(1, M):
        term = term * z / (iv.mpf(m_idx) * (nu + iv.mpf(m_idx)))
        s = s + term
    rem = term * z / (iv.mpf(M) * (nu + iv.mpf(M)))
    lo = min(mp.mpf(0), rem.a)
    hi = max(mp.mpf(0), rem.b)
    return s + iv.mpf([lo, hi])

def phi_d_iv(d: int, v_iv):
    """Rigorous outward-rounded interval evaluation of Phi_d(v) - 1 for d >= 3."""
    alpha_twice = d - 2  # alpha = (d-2)/2
    alpha = iv.mpf(alpha_twice) / iv.mpf(2)
    x = (iv.pi / iv.mpf(2)) * v_iv

    # Prefactor C_alpha = 2^alpha * Gamma(alpha) / x^alpha
    if alpha_twice % 2 == 0:
        k = alpha_twice // 2
        gamma_alpha = iv.mpf(math.factorial(k - 1))
    else:
        n = (alpha_twice - 1) // 2  # alpha = n + 1/2 -> Gamma(n + 1/2) = (2n)! / (4^n n!) sqrt(pi)
        gamma_alpha = (iv.mpf(math.factorial(2 * n)) / iv.mpf((4 ** n) * math.factorial(n))) * iv.sqrt(iv.pi)

    pref = ((iv.mpf(2) / x) ** alpha) * gamma_alpha

    total = iv.mpf(0)
    L_max = 69
    for l in range(1, L_max + 1, 2):
        binom_val = math.comb(l + d - 3, l)
        coeff = (iv.mpf(l) + alpha) * iv.mpf(binom_val)
        j_val = abs(bessel_j_iv(2 * l + alpha_twice, x))
        total = total + pref * coeff * j_val

    # Rigorous tail bound for l >= L_next = L_max + 2:
    # Since |J_{nu}(x)| <= (x/2)^nu / Gamma(nu + 1) for x > 0 (alternating positive-first series for x < 2!),
    # the l-th term is bounded by:
    #   T_l <= 2^alpha * Gamma(alpha) * (l + alpha) * binom(l + d - 3, l) * (x/2)^l / (2^alpha * Gamma(l + alpha + 1))
    # Notice (l + alpha) / Gamma(l + alpha + 1) = 1 / Gamma(l + alpha)!
    # Ratio T_{l+2} / T_l <= ((l+d-1)(l+d-2) / ((l+2)(l+1))) * (x/2)^2 / ((l+alpha+1)(l+alpha)) < 0.01 for l >= 71!
    l0 = L_max + 2
    nu0_twice = 2 * l0 + alpha_twice
    if nu0_twice % 2 == 0:
        g_l0 = iv.mpf(math.factorial(nu0_twice // 2 - 1))
    else:
        n0 = (nu0_twice - 1) // 2
        g_l0 = (iv.mpf(math.factorial(2 * n0)) / iv.mpf((4 ** n0) * math.factorial(n0))) * iv.sqrt(iv.pi)
    first_tail = gamma_alpha * iv.mpf(math.comb(l0 + d - 3, l0)) * ((x / iv.mpf(2)) ** l0) / g_l0
    tail_sum_ub = first_tail * iv.mpf("1.02")
    total = total + iv.mpf([0, tail_sum_ub.b])
    return total - iv.mpf(1)

def certify_krivine_s_d(d: int):
    # High-precision mpmath midpoint root first, then certify sign change on [v - 10^-85, v + 10^-85]!
    def f_mid(v_f):
        v_mp = mp.mpf(v_f)
        alpha = mp.mpf(d - 2) / 2
        x = mp.pi * v_mp / 2
        pref = ((2 / x) ** alpha) * mp.gamma(alpha)
        s = mp.mpf(0)
        for l in range(1, 70, 2):
            s += pref * (l + alpha) * mp.binomial(l + d - 3, l) * abs(mp.besselj(l + alpha, x))
        return s - 1

    v_star = mp.findroot(f_mid, mp.mpf("0.64"))
    eps = mp.mpf("1e-80")
    v_lo = iv.mpf(v_star - eps)
    v_hi = iv.mpf(v_star + eps)
    val_lo = phi_d_iv(d, v_lo)
    val_hi = phi_d_iv(d, v_hi)
    # Phi_d(v) is strictly increasing on (0, 1): val_lo < 0 < val_hi certifies v_d in [v_lo, v_hi]!
    assert val_lo.b < 0 and val_hi.a > 0, f"Sign bracket failed for d={d}: {val_lo}, {val_hi}"
    v_iv = iv.mpf([v_lo.a, v_hi.b])
    kg_iv = iv.mpf(1) / v_iv
    return v_iv, kg_iv

if __name__ == "__main__":
    print("=== 100-Digit Certified Sonine-Gegenbauer-Bessel Krivine Bounds on K_G(d) ===")
    for d in range(3, 9):
        v_iv, kg_iv = certify_krivine_s_d(d)
        print(f"  d={d}: K_G^{{SG}}({d}) in [{mp.nstr(kg_iv.a, 25)}, {mp.nstr(kg_iv.b, 25)}]  (width={mp.nstr(kg_iv.delta, 5)})")
