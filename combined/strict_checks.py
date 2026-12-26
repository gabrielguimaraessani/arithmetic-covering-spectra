"""Exact finite checks for the lower and upper asymptotic coefficients.

Run from any directory. An optional argument gives the path to the upper
coefficient table. The default is ../upper/data/limit_coefficients.csv
relative to this file. Only the Python standard library is required.

All comparisons use integers or fractions. The lower integral is bounded,
not numerically estimated. The upper coefficients are independently
reconstructed from phase cycles, then compared with the CSV.
"""

import argparse
import csv
from collections import Counter
from fractions import Fraction as F
from pathlib import Path


RULES = ("214", "224", "244", "248")
DEFAULT_TABLE = (Path(__file__).resolve().parents[1] / "upper" / "data"
                 / "limit_coefficients.csv")
# Each entry indexes a digit in the rule label. For q = 0, 1, 2, 3
# the steps are 2, b_3, 2, b_1 in the shared witness pattern.
PATTERN = (0, 2, 0, 1)


def check(condition, message):
    if not condition:
        raise ValueError(message)


def cycle_patterns(m):
    """Distribute the two odd multipliers on the full column cycle mod 4."""
    state = (m % 4, 1, (2*m + 1) % 4, 2)
    first = state
    seen = set()
    counts = Counter()
    while state not in seen:
        seen.add(state)
        a, b, c, d = state
        for nu in (1, 3):
            pattern = []
            for q in range(4):
                k = nu * (a + q*c) * (b + q*d) % 4
                pattern.append((0, 1, 0, 2)[k])
            counts[tuple(pattern)] += 1
        a, b = (a + m*c) % 4, (b + m*d) % 4
        state = (a, b, (c + 2*a) % 4, (d + 2*b) % 4)
    check(state == first, "The column cycle did not close at its start")
    return {p: F(n, 2*len(seen)) for p, n in counts.items()}


def check_cycles():
    """All m are covered because the recurrence uses m only modulo four."""
    cycles = {}
    for residue in range(4):
        dist = cycle_patterns(160 + residue)
        starts = range(4) if residue % 2 else (0, 2)
        expected = {PATTERN[k:] + PATTERN[:k]: F(1, len(starts)) for k in starts}
        check(dist == expected, f"Unexpected patterns at m mod 4 = {residue}")
        cycles[residue] = dist
        print(f"m mod 4 = {residue}   patterns = {len(dist)}   "
              f"shared pattern probability = {dist[PATTERN]}")
    return cycles


def check_witnesses():
    """Verify strict changes in the event A <= b_infinity in the limit."""
    x, y = F(5, 8), F(3, 4)
    u = F(49**2, 16)
    # xi times 100, minimizing q, lower bound, gaining q, lower bound.
    cases = ((4932, 20, F(1, 4), 23, F(1, 3)),
             (4941, 23, F(1, 2), 15, F(2, 3)),
             (4956, 23, F(9, 10), 17, F(1)))
    print(f"Lower witnesses at x = {x}, y = {y}")
    for w, z, (n, q0, bound0, q1, bound1) in zip(RULES, RULES[1:], cases):
        xi = F(n, 100)
        check(49 < xi < 51 and xi**2 < 2545, "Wrong stage or integration range")
        old, new = [], []
        for q in range(25):
            h = 2*q + 1
            v = xi**3 / (16*h)
            t = u*xi / h
            check(t.denominator != 1, "A level lies on a floor boundary")
            beta = v - int(t) - 1
            s, r = int(w[PATTERN[q % 4]]), int(z[PATTERN[q % 4]])
            check(r % s == 0, "The common-phase steps are not nested")
            d, e = (x + q*y) % s, (x + q*y) % r
            check(d > 0 and e > 0, "A phase lies on a remainder boundary")
            old.append(beta - d)
            new.append(e - beta)
        check(old[q0] == min(old) > bound0, f"Insufficient old margin for {w}")
        check(new[q1] > bound1, f"Insufficient new margin for {z}")
        print(f"{w} -> {z}   xi = {xi}   min(beta-D_old) = {old[q0]} "
              f"at q = {q0}   D_new-beta = {new[q1]} at q = {q1}")
    # All inequalities persist on open neighborhoods in (xi, x, y).
    # Each discrete pattern occurs under both parities, as checked above.


def integrated_strip(b, s):
    """Area of a unit-by-s rectangle below the sum-coordinate b, divided by s."""
    return (b**2 - max(0, b-1)**2 - max(0, b-s)**2
            + max(0, b-s-1)**2) / (2*s)


def upper_coefficient(residue, rho, rule, patterns):
    """Integrate every limiting cell over the exact state distribution."""
    m = 160 + residue
    depth = 1 + int(rho <= 19)
    parity = m % 2
    total = F(0)
    for v in range(-11, 12):
        if (m-v) % 2:
            continue
        stage = (m-v) // 2
        for delta in range(depth):
            b = min(delta + F(rho + 6*v - 2*v*v, 64),
                    2*(depth-delta) - F(v*v - parity**2, 32))
            if b <= 0:
                continue
            check(b <= 2, "Upper cell longer than two units")
            for pattern, weight in patterns.items():
                s = int(rule[pattern[stage % 4]])
                total += weight * integrated_strip(b, s)
    return total


def period(sequence):
    n = len(sequence)
    return next(k for k in range(1, n+1)
                if all(sequence[i] == sequence[(i+k) % n] for i in range(n)))


def check_table(path, cycles):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = sorted(csv.DictReader(stream), key=lambda row: int(row["residue"]))
    check([int(row["residue"]) for row in rows] == list(range(32)),
          "Expected exactly the 32 residue classes")
    groups = []
    values = {w: {} for w in RULES}
    for r, row in enumerate(rows):
        rho = (r*r + 8*r + 18) % 64
        check(int(row["rho"]) == rho and rho % 2 == r % 2, f"Bad rho at {r}")
        key = (rho, r % 2)
        groups.append(key)
        column = []
        for w in RULES:
            c = upper_coefficient(r, rho, w, cycles[r % 4])
            check(c == F(row[w + "_exact"]), f"CSV mismatch for {r}, {w}")
            check(c > 0 and values[w].setdefault(key, c) == c,
                  f"Nonpositive or inconsistent coefficient at {key}, {w}")
            column.append(c)
        check(all(a > b for a, b in zip(column, column[1:])),
              f"Expected strictly decreasing upper coefficients at {r}")
    check(len(set(groups)) == 12 and period(groups) == 32, "Bad class partition")
    # log(49) <= K <= log(sqrt(2545)). Bound any quotient of K values
    # by 51/50 using only positive integer powers.
    threshold = F(51, 50)
    check(2545**50 < 49**102, "Lower-coefficient envelope too wide")
    print("K bound: log(sqrt(2545)) / log(49) < 51/50")
    for w, by_group in values.items():
        ordered = sorted((c, rho) for (rho, _), c in by_group.items())
        gap, left, right = min((b/a, ra, rb) for (a, ra), (b, rb)
                               in zip(ordered, ordered[1:]))
        check(gap > threshold, f"Ratio separation failed for {w}")
        check(period([by_group[k] for k in groups]) == 32,
              f"Wrong upper period for {w}")
        # Within each group the parity and C are fixed. Across groups C
        # differs by more than K can change, so the ratios have exactly
        # the same equality classes and least period as the group sequence.
        print(f"{w}   minimum adjacent C quotient = {gap} > 51/50 "
              f"(rho {left} to {right})   ratio values = 12   least period = 32")
    print("PASS   3 strict lower comparisons for both parities   "
          "128 exact upper coefficients   4 ratio spectra")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", nargs="?", type=Path, default=DEFAULT_TABLE,
                        help="path to limit_coefficients.csv")
    args = parser.parse_args()
    cycles = check_cycles()
    check_witnesses()
    check_table(args.table, cycles)


if __name__ == "__main__":
    main()
