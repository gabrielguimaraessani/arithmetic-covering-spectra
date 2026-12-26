"""The continuous two-torus law, its upper bands and its local scaling limit.
All probabilities refer to logarithmic phase measure. No integer samples.
Run this module in an empty directory to generate the CSV tables.
"""
import csv
from fractions import Fraction as F

from mpmath import mp

mp.dps = 65
rules = ('214', '224', '244', '248')
# Counts indexed by rho in [W], Table 1, used to check the interval merge.
counts = {2: 3, 3: 4, 6: 3, 11: 3, 18: 3, 19: 2, 27: 2, 35: 1, 38: 2, 43: 1, 51: 1, 59: 2}


def weights(m, i, w):
    """Pairs (step, probability) for the leading row (1,i)."""
    odd = F(1, 2) if m % 2 else F(i % 2)
    return [(2, 1 - odd), (int(w[1]), odd / 2), (int(w[2]), odd / 2)]


def states(m):
    """Joint convergent residues, paired with each odd class modulo four."""
    u, v, r, z = (m % 4, 1, (2 * m + 1) % 4, 2)
    start = (u, v, r, z)
    while True:
        for nu in (1, 3):
            yield (u, v, r, z, nu)
        u, v = ((u + m * r) % 4, (v + m * z) % 4)
        r, z = ((r + 2 * u) % 4, (z + 2 * v) % 4)
        if (u, v, r, z) == start:
            return


def step(state, p, q, w):
    u, v, r, z, nu = state
    k = nu * (p * u + q * r) * (p * v + q * z) % 4
    return int(w[0 if k % 2 == 0 else (k + 1) // 2])


def early(m, tau, w):
    """Stage 1 only, 104<=tau<=110, state and phase averaged strict excess."""
    assert m >= 84 and 104 <= tau <= 110
    L = 1 + mp.sqrt(1 + mp.mpf(2) / m)
    a = tau * (m - 2 / L) ** 2 / (16 * m * (m + 2) * (1 + L)) - 1
    b = mp.mpf(tau) * m / (16 * (m + 2)) - 2
    assert 1 < a < 1.3 and 4 < b < 5
    even = (min(1, a / int(w[1])) + min(1, a / int(w[2]))) / 2
    odd = a / 2 * (min(1, b / int(w[1])) + min(1, b / int(w[2]))) / 2
    return (even + odd) / 2 if m % 2 else even


def ell(u, s):
    return max(0, min(s, u) - max(0, u - 1))


def mean_phase(m, i, w, u):
    return sum((t.numerator * ell(u, s) / (s * t.denominator) for s, t in weights(m, i, w)))


def primitive(m, i, w, j, b):
    """Integral of mean_phase(u)/(j+u) from zero to b<2."""
    assert 0 <= b < 2
    ans = mp.mpf(0)
    for s, t in weights(m, i, w):
        if t == 0:
            continue
        c = mp.mpf(t.numerator) / (t.denominator * s)
        d = min(mp.mpf(b), mp.mpf(1))
        ans += c * (d - j * mp.log1p(d / j))
        if b > 1:
            A, B = (-1, 2) if s == 1 else (0, 1)
            ans += c * (A * (b - 1) + (B - A * j) * mp.log1p((b - 1) / (j + 1)))
    return ans


def exact_asymptotic(r, w):
    """Exact rational limit of 3 P log(1+m lambda) Pr(A>T)."""
    rho = (r * r + 8 * r + 18) % 64
    D = 2 if rho <= 19 else 1
    e = r % 2
    ans = F(0)
    # Outside [-12,12], delta + beta_v is negative for both indices.
    for v in range(-12, 13):
        if v % 2 != e:
            continue
        for d in range(D):
            b = min(d + F(rho + 6 * v - 2 * v * v, 64), 2 * D - 2 * d - F(v * v - e * e, 32))
            if b <= 0:
                continue
            assert b < 2
            for s, t in weights(r, (r - v) // 2, w):
                val = min(1, b) ** 2 * F(1, 2)
                if b > 1:
                    val += b - 1 if s >= 2 else (b - 1) * (3 - b) / 2
                ans += t * val / s
    return ans


class Edge:
    """Upper-band cells listed in increasing distance from the maximum.

    Each row stores z_min, z_max, stage, leading index and b_ij.
    A band retains every contributing cell, including fully contained ones.
    """

    def __init__(self, m):
        assert m >= 160
        self.m = m
        self.P, self.rho = divmod(m * m + 8 * m + 18, 64)
        P = self.P
        self.D = 2 if self.rho <= 19 else 1
        delta = m * (m + 2)
        L = 1 + mp.sqrt(delta) / m
        self.norm = 3 * mp.log(1 + m * L)

        def Y(i):
            return mp.mpf(m + 2 * i * (m - i)) ** 2 / (16 * delta)

        Yk = Y(m // 2)
        self.U = P ** 2 * Yk
        self.T = (P - self.D) ** 2 * Yk
        self.zmax = P * (1 - self.T / self.U)
        self.rows = []
        for i in range(m):
            H = 1 + i * L
            X = Y(i) * ((H + L) / H) ** 3
            assert X < P + 1
            for j in range(P + 1 - self.D, P + 1):
                hi = j ** 2 * Y(i)
                if X <= j or hi <= self.T:
                    continue
                z0 = P * (1 - hi / self.U)
                hi_u = min(X - j, j * (hi / self.T - 1))
                assert hi_u > 0 and hi_u < 2
                z1 = P * (1 - hi * j / (j + hi_u) / self.U)
                self.rows.append((z0, z1, i, j, hi_u))
        self.bands = []
        for a, b, i, j, h in sorted(self.rows):
            if not self.bands or a > self.bands[-1][1]:
                self.bands.append([a, b, []])
            band = self.bands[-1]
            band[1] = max(band[1], b)
            band[2].append((a, b, i, j, h))
        assert len(self.bands) == counts[self.rho], (m, len(self.bands))

    def mass(self, w, band=None):
        rows = self.rows if band is None else self.bands[band][2]
        return sum((primitive(self.m, i, w, j, h) for a, b, i, j, h in rows)) / self.norm

    def density(self, w, z):
        if not 0 < z < self.zmax:
            return 0
        numerator = sum(
            mean_phase(self.m, i, w, j * (z - a) / (self.P - z))
            for a, b, i, j, _ in self.rows if a < z < b
        )
        return numerator / ((self.P - z) * self.norm)

    def as_A(self, z):
        return self.U * (1 - z / self.P)


def num(t):
    return mp.nstr(t, 28)


def tables():
    with open('upper_bands.csv', 'w', newline='') as f, open('upper_mass.csv', 'w', newline='') as g:
        line = csv.writer(f)
        summary = csv.writer(g)
        line.writerow(['m', 'rho', 'P', 'band_from_top', 'z_min', 'z_max', 'A_min', 'A_max'] + list(rules))
        summary.writerow(['m', 'rho', 'P', 'U', 'T', 'num_bands'] + list(rules))
        for m in list(range(160, 402)) + [1000]:
            model = Edge(m)
            v = [model.mass(w) for w in rules]
            assert all((a > b for a, b in zip(v, v[1:])))
            summary.writerow([m, model.rho, model.P, num(model.U), num(model.T), len(model.bands)] + list(map(num, v)))
            for b, (a, z, _) in enumerate(model.bands):
                line.writerow([
                    m, model.rho, model.P, b + 1, num(a), num(z),
                    num(model.as_A(z)), num(model.as_A(a)),
                ] + [num(model.mass(w, b)) for w in rules])
    with open('limit_coefficients.csv', 'w', newline='') as f:
        line = csv.writer(f)
        line.writerow(['residue', 'rho', 'bands'] + [w + '_exact' for w in rules] + [w + '_decimal' for w in rules])
        for r in range(32):
            rho = (r * r + 8 * r + 18) % 64
            v = [exact_asymptotic(r, w) for w in rules]
            line.writerow([r, rho, counts[rho]] + [str(n) for n in v] + [float(n) for n in v])
    with open('conditional.csv', 'w', newline='') as f:
        line = csv.writer(f)
        line.writerow(['m', 'tau'] + list(rules))
        for m in [337, 338, 347]:
            for i in range(121):
                tau = 104 + mp.mpf(i) / 20
                line.writerow([m, num(tau)] + [num(early(m, tau, w)) for w in rules])


if __name__ == '__main__':
    tables()
