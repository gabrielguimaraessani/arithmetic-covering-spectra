"""Rational bounds for all upper cells at 338. No floating-point comparisons."""
from math import isqrt
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Enable assertions by running without -O or -OO.")

m = 338
D = m * (m + 2)
P, rho = divmod(m * m + 8 * m + 18, 64)
assert (P, rho) == (1827, 38)


def Y(i):
    return Q((m + 2 * i * (m - i)) ** 2, 16 * D)


Ymax = Y(169)
U = P ** 2 * Ymax
T = (P - 1) ** 2 * Ymax
N = 10 ** 35
a = isqrt(D * N * N)
assert a * a < D * N * N < (a + 1) ** 2
lam_lo, lam_hi = (1 + Q(a, m * N), 1 + Q(a + 1, m * N))


def X(i, lam):
    """The stage ratio (1 + (i+1)lam)/(1 + i lam) increases with lam."""
    return Y(i) * ((1 + (i + 1) * lam) / (1 + i * lam)) ** 3


def bracket(i):
    x, y = (X(i, lam_lo), X(i, lam_hi))
    high = P ** 2 * Y(i)
    assert y < P + 1
    if y <= P or high <= T:
        return None
    assert x > P and high * P / y > T
    return (P * (1 - high / U), P * (1 - high * P / (U * x)), P * (1 - high * P / (U * y)))


C = {i: b for i in range(m) if (b := bracket(i)) is not None}
assert list(C) == [166, 167, 168, 169, 170]
# Left edge, lower bound on right edge, upper bound on right edge
# in the z coordinate. All core contributors overlap the peak interval.
for i in (167, 168, 170):
    assert C[i][0] < C[169][1]
assert C[169][0] == 0
assert max((C[i][2] for i in (168, 169, 170))) < C[167][1]
assert C[167][2] < C[166][0] and C[166][2] < P * (1 - T / U)
assert 166 % 2 == m % 2 == 0
print('Certified contributing stages at m=338:', list(C))
print('Band 1: 167,168,169,170. Band 2: 166 only, with step 2.')
