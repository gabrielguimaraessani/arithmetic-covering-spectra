"""Rational bounds proving separation across all four rules and twelve groups.

Run after strict_checks.py, which reconstructs the exact upper coefficients.
The optional argument is the path to the same CSV. No numerical integration
or floating-point computation is needed.
"""

import argparse
import csv
from fractions import Fraction as F
from pathlib import Path

from strict_checks import DEFAULT_TABLE, RULES, check, cycle_patterns


# Strict lower and upper bounds on 10^4 times (K(b_infinity) - log 49).
ENVELOPES = {"214": (76, 102), "224": (76, 102),
             "244": (81, 117), "248": (133, 185)}
U = F(2401, 16)
HEIGHTS = tuple(range(1, 50, 2))


def strips(k, xi, steps):
    """Single-strip probabilities on the closure of mesh cell k.

    The floor is evaluated from inside the cell, also at the right endpoint.
    """
    cubic = xi**3 / 16
    for h, s in zip(HEIGHTS, steps):
        beta = cubic / h - k // h - 1
        yield min(1, max(0, 1 - beta/s))


def bracket(rule, parity):
    """Bound the correlated union by its largest member and the union bound."""
    lo = hi = F(0)
    patterns = cycle_patterns(160 + parity)
    # The integrand is one up to 49 and zero above sqrt(2545) < 51.
    # On 49 < xi < 51 the active rows have heights 1, 3, ..., 49.
    # On k < U*xi < k+1 each floor(U*xi/h) equals k // h.
    for k in range(int(49*U), int(51*U) + 1):
        a, b = max(F(49), k/U), min(F(51), (k+1)/U)
        check(a < b, "Empty mesh cell")
        for pattern, weight in patterns.items():
            steps = tuple(int(rule[pattern[q % 4]]) for q in range(25))
            # Each strip shrinks as xi increases. The logarithmic measure
            # on this cell lies between (b-a)/b and (b-a)/a.
            lo += weight * (b-a)/b * max(strips(k, b, steps))
            hi += weight * (b-a)/a * min(1, sum(strips(k, a, steps)))
    return 10000*lo, 10000*hi


def distinct_coefficients(table):
    groups = {}
    with table.open(encoding="utf-8", newline="") as source:
        rows = list(csv.DictReader(source))
    check(sorted(int(row["residue"]) for row in rows) == list(range(32)),
          "Expected 32 distinct residues")
    for row in rows:
        r = int(row["residue"])
        rho = int(row["rho"])
        check(rho == (r*r + 8*r + 18) % 64, "Incorrect rho")
        for w in RULES:
            c = F(row[w + "_exact"])
            check(c > 0 and groups.setdefault((rho, w), c) == c,
                  "Inconsistent group")
    check(len(groups) == 48, "Expected 48 groups")
    return sorted((c, rho, w) for (rho, w), c in groups.items())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", nargs="?", type=Path,
                        default=DEFAULT_TABLE, help="path to limit_coefficients.csv")
    args = parser.parse_args()
    for w in RULES:
        left, right = ENVELOPES[w]
        for e in (0, 1):
            lo, hi = bracket(w, e)
            check(left < lo <= hi < right, f"Envelope failed for {w}, {e}")
        print(f"{w}   both parities   {left} < 10000*(K - log 49) < {right}")

    # For adjacent coefficients c < d, the desired difference d*K_w-c*K_z
    # is bounded below using log 49 > 3. The common factor 3/64 is positive.
    ordered = distinct_coefficients(args.table)
    margins = []
    for (c, rho, w), (d, sigma, z) in zip(ordered, ordered[1:]):
        check(c < d, "Equal upper coefficients")
        margin = d*(30000 + ENVELOPES[w][0]) - c*(30000 + ENVELOPES[z][1])
        check(margin > 0, f"Separation failed for {(rho, w)} and {(sigma, z)}")
        margins.append((margin, (rho, w), (sigma, z)))
    margin, first, second = min(margins)
    print(f"Minimum rational margin = {margin} at {first} and {second}")
    print("PASS   47 strict adjacent comparisons   48 distinct limiting ratios")


if __name__ == "__main__":
    main()
