"""Publish disjoint enclosures of the 48 ratio limits with rational arithmetic."""
import argparse
import csv
from fractions import Fraction as Q
import io
from pathlib import Path

from ratio_separation import ENVELOPES, bracket, distinct_coefficients
from strict_checks import DEFAULT_TABLE, check

HERE = Path(__file__).resolve().parent
FILE = HERE / "limits-48.csv"
DIGITS = 10
SCALE = 10**DIGITS


def decimal(n):
    return f"{n // SCALE}.{n % SCALE:0{DIGITS}d}"


def render():
    # log(49) = 4 arctanh(3/4). Bound the omitted denominators by the first.
    x = Q(3, 4)
    a = 4*sum(x**k/k for k in range(1, 161, 2))
    b = a + 4*x**161/(161*(1-x*x))
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow("rank rule rho residues_mod_32 parity C_exact R_lower R_upper".split())
    residues = {rho: [] for rho in range(64)}
    for r in range(32):
        residues[(r*r+8*r+18) % 64].append(r)
    bounds = {}
    for w, (left, right) in ENVELOPES.items():
        for e in (0, 1):
            lo, hi = bracket(w, e)
            check(left < lo <= hi < right, "Unexpected lower integral bound")
            bounds[w,e] = (a + lo/10000, b + hi/10000)
    last = 0
    for i, (c, rho, w) in enumerate(reversed(distinct_coefficients(DEFAULT_TABLE)), 1):
        e = rho % 2
        lo, hi = (SCALE*3*k/(64*c) for k in bounds[w,e])
        l, h = lo // 1, -((-hi) // 1)
        check(last < l < h, "Rounded intervals overlap")
        writer.writerow([i, w, rho, " ".join(map(str, residues[rho])), e, c,
                         decimal(l), decimal(h)])
        last = h
    return out.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = render()
    if args.check:
        check(result == FILE.read_text(encoding="utf-8"), "Mismatch in limit intervals")
    else:
        FILE.write_text(result, encoding="utf-8")
    print("PASS   48 disjoint rational enclosures rounded outwards to 10 places")
