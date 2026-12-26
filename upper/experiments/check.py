"""Numerical cross-checks for the continuous phase model."""
import itertools
from collections import Counter
from math import gcd, log, sqrt

import numpy as np
from mpmath import mp
from scipy.integrate import quad

from phase_law import Edge, early, exact_asymptotic, rules, states, step


def check_offset():
    n = 0
    for a, b, nu in itertools.product(range(8), range(8), (1, 3, 5, 7)):
        if a % 2 == b % 2 == 0:
            continue
        k = a * b * nu % 8
        s, t = (2, 1) if k % 2 == 0 else {1: (4, 2), 5: (4, 2), 3: (8, 4), 7: (8, 0)}[k]
        assert (nu * a + b - t) % s == 0
        n += 1
    return n


def check_early(m, tau, w):
    S = list(states(m))
    lam = 1 + sqrt(1 + 2 / m)
    V0 = tau * m / (16 * (m + 2))
    V1 = tau * (m - 2 / lam) ** 2 / (16 * m * (m + 2) * (1 + lam))
    prob = sum(
        min(1, (V1 - 1) / step(st, 1, 1, w)) * min(1, (V0 - 2) / step(st, 1, 0, w))
        for st in S
    ) / len(S)
    assert abs(float(early(m, tau, w)) - prob) < 1e-13


def direct_phase_check():
    """Sample torus phases and eligible primitive rows as a numerical diagnostic."""
    rng = np.random.default_rng(620564)
    n = 0
    for m in [84, 85, 160, 161, 337, 338, 347, 1000]:
        S = list(states(m))
        L = 1 + sqrt(1 + 2 / m)
        P = (m * m + 8 * m + 18) // 64
        for i in [0, 1, 2, 3, 7, 23, m // 2 - 1, m // 2, m - 2, m - 1]:
            H = 1 + i * L
            s = H + L * rng.random(224)
            x, y = 8 * rng.random((2, len(s)))
            u, v, r, z, nu = np.array([S[k] for k in rng.integers(len(S), size=len(s))]).T
            C = 16 * m * (m + 2) * H / (m - 2 * i / L) ** 2
            # Generic probes plus samples near the two top indices.
            if m >= 160 and i in [m // 2 - 1, m // 2]:
                for j in [P - 1, P]:
                    lo = max(H ** 3, j * C)
                    hi = (H + L) ** 3
                    if hi > lo:
                        sl = slice(0, 48) if j == P else slice(48, 96)
                        s[sl] = (lo + (hi - lo) * rng.random(48)) ** (1 / 3)
            tau = s ** 3
            previous = None
            for w in rules:

                def J(p, q):
                    k = nu * (p * u + q * r) * (p * v + q * z) % 4
                    sigma = np.choose(k, [2, int(w[1]), 2, int(w[2])])
                    h = p + L * q
                    a = tau * (p * m - 2 * q / L) ** 2 / (16 * m * (m + 2) * h)
                    return np.maximum(0, np.floor(a - (p * x + q * y) % sigma))

                leader = H * J(1, i)
                value = leader.copy()
                lin = leader.copy()
                # Exhaust p=1..6 in the height window, without the published internal filters.
                for p in range(1, 7):
                    for q in range(1 - p, i + 1):
                        h = p + q * L
                        if h <= 0 or h >= H + L or gcd(p, q) > 1:
                            continue
                        val = np.where(h < s, h * J(p, q), np.inf)
                        value = np.minimum(value, val)
                        if p == 1:
                            lin = np.minimum(lin, val)
                if w != '248':
                    assert np.array_equal(value, lin)
                if previous is not None:
                    assert np.all(value <= previous)
                previous = value
                if m >= 160:
                    K = m // 2
                    T0 = (P - 2) ** 2 * (m + 2 * K * (m - K)) ** 2 / (16 * m * (m + 2))
                    loc = (leader / s) ** 3 > T0
                    assert np.array_equal(value[loc], leader[loc])
                n += len(s)
    return n


def independent_quadrature(m, w):
    """Sum over all stages and states, integrate in u via SciPy, no band merge."""
    L = 1 + sqrt(1 + 2 / m)
    P, rho = divmod(m * m + 8 * m + 18, 64)
    K = m // 2
    Ymax = (m + 2 * K * (m - K)) ** 2 / (16 * m * (m + 2))
    T = (P - (2 if rho <= 19 else 1)) ** 2 * Ymax
    S = list(states(m))
    ans = 0
    for i in range(m):
        h = 1 + i * L
        ci = 16 * m * (m + 2) * h / (m - 2 * i / L) ** 2
        end = (h + L) ** 3 / ci
        if end <= P - 2:
            continue
        steps = Counter((step(st, 1, i, w) for st in S))
        for j in [P - 1, P]:
            b = min(end - j, (j * h) ** 3 / (ci * T) - j)
            if b <= 0:
                continue
            for sig, num in steps.items():

                def phase_integrand(u):
                    return (min(sig, u) - max(0, u - 1)) / (sig * (j + u))

                ans += num * quad(phase_integrand, 0, b, points=[1] if b > 1 else [], epsabs=1e-18)[0]
    return ans / (len(S) * 3 * log(1 + m * L))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions by running without -O or -OO.")
    print('Offset classes checked:', check_offset())
    M = list(range(160, 402)) + [1000]
    n = 0
    for m in range(84, 402):
        for w in rules:
            for t in (104, 107, 110):
                check_early(m, t, w)
                n += 1
    print('Conditional probability comparisons:', n)
    n = 0
    mx = 0
    for m in M:
        E = Edge(m)
        for w in rules:
            a = E.mass(w)
            b = independent_quadrature(m, w)
            assert abs(a - sum((E.mass(w, i) for i in range(len(E.bands))))) < mp.mpf('1e-40')
            mx = max(mx, abs(float(a) - b))
            assert abs(float(a) - b) < 2e-15
            n += 1
        assert max(abs(E.mass('214') - E.mass('241')), abs(E.mass('224') - E.mass('242'))) < mp.mpf('1e-55')
    print('Upper-tail quadratures:', n, 'max. absolute discrepancy:', mx)
    a = Edge(338)
    assert len(a.bands[1][2]) == 1 and a.bands[1][2][0][2] == 166
    assert len(set((a.mass(w, 1) for w in rules))) == 1
    for w in rules:
        v = [exact_asymptotic(r, w) for r in range(32)]
        assert min(v) > 0 and v[11] != v[27]
        periods = [d for d in range(1, 33) if all((v[r] == v[(r + d) % 32] for r in range(32)))]
        assert periods == [32]
        print(w, 'exact residue periods:', periods)
    print('Direct coupled phase evaluations:', direct_phase_check())
