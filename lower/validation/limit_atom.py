"""Leading coefficients of the plateau atom, by exact rational integration.

For the logarithmic two-phase law A and B=1+m*lambda, compute the limit
    C_{e,w} = lim_{m -> infinity, m mod 2 = e} log(B) Pr(A=1/64).
Only the final evaluation of rational linear combinations of logarithms
is numerical. Requires mpmath. Usage: python limit_atom.py [--check]

Reduction
---------
The inequality h*J > xi**3*g**2/4 - 9*xi holds for every eligible row
(g is the leading d). At the plateau, xi*g <= 2*sqrt(9+1/4).
Because g=(B+1-H_i)/((B+1)*lambda), this confines xi to two strips of
uniformly bounded width at 1 and B. The strip near B contributes O(1/m)
to the unnormalised integral with measure dxi/xi. On a bounded initial
strip, the heights tend to h_q=1+2*q and d_q tends to 1/2. The extra
(3,-1) row in rule 248 coalesces with the leader in stage zero. The
finite changes of stage, of floors and of comparisons to xi/4 shift by
O(1/m) away from sets of total measure O(1/m). Hence
    log(B) Pr(A=1/64) = C_{e,w} + O(1/m).
In the limit, xi>=13 excludes the plateau by the initial inequality
at g=1/2. Only q=0,...,5 need be tested. For a fixed xi each row needs
J_q > xi/(4*h_q) to exceed the plateau. This is equivalent (off null
boundaries) to [x+q*y]_{s_q} < a_q where
  a_q = clip(t/(16*h_q) - 1 - floor(xi/(4*h_q)), 0, s_q), t=xi**3.
The product is odd on one parity class of q. The odd classes modulo 4
alternate on that subsequence, with random initial orientation. The
odd products occur at odd q for even m, and on either parity with equal
probabilities for odd m. These assertions follow by reducing the two
column recurrence modulo 2 and 4.
"""
from fractions import Fraction as Q
from collections import defaultdict
from functools import lru_cache
from math import prod
import argparse
from mpmath import mp

RULES = ('214', '224', '241', '242', '244', '248')


def indices(i):
    """Active heights and required positive indices on i<xi<i+1."""
    return tuple((h, 1 + i // (4*h)) for h in range(1, i+1, 2))


def survival(i, steps, t, faces=None):
    """Conditional probability of strict excess, with exact t=xi^3.

    The distinct row maps, taken two at a time, send Haar measure to
    joint uniform measure. A three-row test can occur only for steps
    (8,2,4) at q=(0,1,2), verified on every open cell by an assertion.
    Then X=[x]_8 and V=2*[x+y]_2 are independent, uniform on an 8 by 4
    rectangle, and the third remainder is [V-X]_4.
    """
    a = tuple(max(Q(), min(Q(s), t / (16*h) - k))
              for s, (h, k) in zip(steps, indices(i)))
    if not all(a):
        return Q()
    active = [q for q in range(len(a)) if a[q] < steps[q]]
    if len(active) <= 2:
        return prod((a[q] / steps[q] for q in active), start=Q(1))

    assert active == [0, 1, 2] and steps == (8, 2, 4)
    x, y, z = a

    def area(b):
        # Area in [0,x] times [0,2y] with X-V <= b.
        args = (b + 2*y, b + 2*y - x, b, b - x)
        if faces is not None:
            faces.extend(args)
        p, q, r, s = (max(Q(), u)**2 for u in args)
        return (p - q - r + s)/2

    # 4j-z < X-V <= 4j, with -4 <= X-V <= 8. Extra terms vanish.
    return sum(area(Q(4*j))-area(4*j-z) for j in range(-1, 4))/32


def knots(i, steps):
    """Rational time subdivision. Each clipped width is affine first.

    Then each positive-part argument in area() is affine too. Extract
    its exact zero from two interior values, even if it lies outside
    the interval between those two probes.
    """
    left, right = Q(i**3), Q((i+1)**3)
    cuts = {left, right}
    for s, (h, k) in zip(steps, indices(i)):
        for j in (0, s):
            c = Q(16*h*(k+j))
            if left < c < right:
                cuts.add(c)
    first = sorted(cuts)
    for a, b in zip(first, first[1:]):
        f, g = [], []
        d = (b-a)/3
        survival(i, steps, a+d, f)
        survival(i, steps, b-d, g)
        assert len(f) == len(g)
        for u, v in zip(f, g):
            if u != v:
                t = a+d-u*d/(v-u)
                if a < t < b:
                    cuts.add(t)
    return sorted(cuts)


def cells(pattern):
    """Yield (i,steps,l,r,alpha,beta,gamma) for the plateau integrand.

    Conditional plateau probability = alpha + beta*t + gamma*t**2.
    The knots ensure degree at most two, so interpolation is exact.
    """
    for i in range(1, 13):
        steps = pattern[:len(indices(i))]
        cuts = knots(i, steps)
        for l, r in zip(cuts, cuts[1:]):
            a, b, c = (1-survival(i, steps, u) for u in (l, (l+r)/2, r))
            gamma = 2*(a-2*b+c)/(r-l)**2
            beta = (c-a)/(r-l) - (l+r)*gamma
            alpha = a - l*(beta+l*gamma)
            for t in ((l*2+r)/3, (2*r+l)/3):
                p = alpha + t*(beta+t*gamma)
                assert p == 1-survival(i, steps, t) and 0 <= p <= 1
            yield i, steps, l, r, alpha, beta, gamma


@lru_cache(None)
def integral(pattern):
    """Return exact constant and (log argument, coefficient) pairs."""
    const = Q()
    logs = defaultdict(Q)
    for _, _, l, r, a, b, c in cells(pattern):
        # dxi/xi = dt/(3t)
        const += (b*(r-l)+c*(r*r-l*l)/2)/3
        logs[r/l] += a/3
    return const, tuple(sorted((z, v) for z, v in logs.items() if v))


def patterns(parity, rule):
    """Equal-weight list, including repeated patterns if odd steps agree."""
    assert parity in (0, 1) and rule in RULES
    for odd_class in ([1] if parity == 0 else [1, 0]):
        for pair in (rule[1:], rule[1:][::-1]):
            yield tuple(2 if q % 2 != odd_class else int(pair[(q//2) % 2])
                        for q in range(6))


def exact_coefficient(parity, rule):
    """C = const + sum(v * log(z) for z,v in terms), exact rationals."""
    lists = list(patterns(parity, rule))
    n = len(lists)
    const = Q()
    logs = defaultdict(Q)
    for p in lists:
        c, terms = integral(p)
        const += c/n
        for z, v in terms:
            logs[z] += v/n
    return const, tuple(sorted((z, v) for z, v in logs.items() if v))


def val(x):
    return mp.mpf(x.numerator)/x.denominator


def coefficient(parity, rule):
    c, terms = exact_coefficient(parity, rule)
    return val(c) + mp.fsum(val(v)*mp.log(val(z)) for z, v in terms)


def check():
    """Compare raw survival at Gauss nodes with the logarithmic primitive.

    This tests integration, not the geometric reduction. Nodes are rational
    approximations at 65 decimal digits. Exact interpolation is separately
    checked in cells(). Assert the symmetry of each exchanged rule pair.
    """
    with mp.workdps(80):
        for e in (0, 1):
            for w, v in (('214','241'), ('224','242')):
                assert exact_coefficient(e, w) == exact_coefficient(e, v)
            seq = [coefficient(e, w) for w in ('214','224','244','248')]
            assert all(a < b for a, b in zip(seq, seq[1:]))
        nodes, weights = mp.gauss_quadrature(64, 'legendre')
        ps = {p for e in (0, 1) for w in RULES for p in patterns(e, w)}
        err = mp.mpf(0)
        n = 0
        for p in sorted(ps):
            area = mp.mpf(0)
            for i, steps, l, r, *_ in cells(p):
                n += 1
                for t, wt in zip(nodes, weights):
                    u = Q(mp.nstr((val(l+r)+val(r-l)*t)/2, 65))
                    area += wt*val(r-l)*val((1-survival(i, steps, u))/u)/6
            c, terms = integral(p)
            truth = val(c) + mp.fsum(val(v)*mp.log(val(z)) for z,v in terms)
            err = max(err, abs(area-truth))
        assert err < mp.mpf('1e-36'), err
        print('Integration check:', len(ps), 'patterns,', n, 'cells,',
              'maximum error', mp.nstr(err, 5))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Plateau limit coefficients')
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    with mp.workdps(65):
        print('rule,even_m,odd_m')
        for w in RULES:
            print(w, *(mp.nstr(coefficient(e, w), 25) for e in (0, 1)), sep=',')
    if args.check:
        check()
