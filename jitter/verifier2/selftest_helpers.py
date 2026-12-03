import math
import numpy as np


def nlegendre_float(L, x):
    """independent float recurrence: sqrt((2l+1)(l-m)!/(l+m)!) P_l^m(x) (no Condon-Shortley sign), [l][m]."""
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
