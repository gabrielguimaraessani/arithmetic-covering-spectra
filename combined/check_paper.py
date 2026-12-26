"""Cross-check the unified manuscript tables against the certificates and data."""
import contextlib
import csv
from decimal import Decimal
from fractions import Fraction
import io
from pathlib import Path
import re

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

import sys
base = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(base / "upper/experiments"))
with contextlib.redirect_stdout(io.StringIO()):
    from exact_338 import C

root = base / "upper"
paper = (base / "arithmetic-covering-spectra.tex").read_text(encoding="utf-8")
tables = re.findall(r"\\begin\{tabular\}(.+?)\\end\{tabular\}", paper, re.S)
assert len(tables) == 12
all_tables = tables
tables = [all_tables[i] for i in (5, 6, 7, 11)]


def rows(index):
    body = tables[index].split(r"\midrule", 1)[1].split(r"\bottomrule")[0]
    return [[x.strip() for x in line.strip().rstrip("\\").split("&")]
            for line in body.splitlines() if "&" in line]


def data(filename):
    with (root / "data" / filename).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def fixed(x):
    return format(Decimal(x.numerator) / Decimal(x.denominator), ".6f")


seen = set()
for i, z0, z1, parity, band in rows(0):
    i = int(i)
    lo, a, b = C[i]
    assert z0 == fixed(lo) and z1 == fixed(a) == fixed(b)
    assert int(parity) == i % 2 and int(band) == (2 if i == 166 else 1)
    seen.add(i)
assert seen == set(C) and len(rows(0)) == 5

rules = ["214", "224", "244", "248"]
selected = [r for src in ("upper_bands.csv", "upper_mass.csv")
            for r in data(src) if r["m"] == "338"]
assert len(selected) == len(rows(1)) == 3
for row, ref in zip(rows(1), selected):
    assert row[1:] == [format(Decimal(ref[w]) * 10**6, ".6f") for w in rules]

ref = {int(r["residue"]): r for r in data("limit_coefficients.csv")}
seen = []
for rho, classes, count, *numbers in rows(2):
    for r in map(int, classes.split(",")):
        seen.append(r)
        assert ref[r]["rho"] == rho and ref[r]["bands"] == count
        assert [Fraction(ref[r][w + "_exact"]) * 2**18 for w in rules] == list(map(int, numbers))
assert sorted(seen) == list(range(32))

checks = (root / "data/checks.txt").read_text(encoding="utf-8")
prefixes = ["Offset classes checked", "Conditional probability comparisons",
            "Upper-tail quadratures", "Direct coupled phase evaluations"]
expected = [int(re.search(re.escape(p) + r": (\d+)", checks)[1]) for p in prefixes]
expected.append(len(ref) * len(rules))
assert expected == [int(row[1].replace(",", "")) for row in rows(3)]

# The four upper tables above are also used to validate the exact coefficient
# comparisons. Other tables follow the order of the unified article.
tables = all_tables
def source(path):
    with (base / path).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def check_vector(line, expected):
    actual = [re.sub(r"\\textcolor\{berry\}\{([^}]+)\}", r"\1", s)
              for s in line[1:]]
    assert actual == expected, (line[0], actual, expected)


atoms = source("lower/data/plateau_limits.csv")
assert len(atoms) == len(rows(0)) == 4
for line, record in zip(rows(0), atoms):
    assert line[0].startswith(record["rule"])
    check_vector(line, [format(Decimal(record[k]), ".9f") for k in ("even", "odd")])

regions = [row for row in source("combined/regions.csv") if row["m"] == "338"]
assert len(regions) == len(rows(1)) == 4
for line, rec in zip(rows(1), regions):
    assert line[0].startswith(rec["rule"])
    check_vector(line, [format(Decimal(rec[k])*100, ".8f") for k in ("P_L","P_C","P_U")]
                 + [format(Decimal(rec["PL_over_PU"]), ".2f")])

summary = {(r["m"],r["rule"]): r for r in source("lower/data/summary.csv")}
windows = source("lower/data/windows338.csv")
def percent(v):
    return format(Decimal(v)*100, ".6f") if Decimal(v) else "0"


lower = rows(2)
assert len(lower) == 9
check_vector(lower[0], [percent(summary["338", w]["atom"]) for w in rules])
check_vector(lower[-1], [percent(summary["338", w]["cdf_cut"]) for w in rules])
for i, line in enumerate(lower[1:-1]):
    check_vector(line, [percent([r for r in windows if r["rule"] == w][i]["continuous_mass"])
                        for w in rules])
for line in rows(3):
    m, scope = line[0].split(", ")
    check_vector(line, [summary[m, w][scope + "_count"] for w in rules])
assert len(rows(3)) == 4

from decimal import localcontext
with localcontext() as ctx:
    ctx.prec = 60
    def decode(endpoint):
        a, b, d, c = map(Decimal, re.fullmatch(r"\((\d+)\+(\d+)√(\d+)\)/(\d+)", endpoint).groups())
        return (a+b*d.sqrt())/c
    times = {}
    for s in (base/"lower/validation/gaps.txt").read_text().splitlines():
        if s.startswith("gap "):
            g, i, p, q, j, l, h = re.fullmatch(
                r"gap (\d+) stage (\d+) row (\d+) (\d+) index (\d+) time (\S+) (\S+)", s).groups()
            times.setdefault((g,i,p,q,j),[]).append((decode(l),decode(h)))
    assert len(times) == len(rows(4)) == 3
    for line, ((g,i,p,q,j),intervals) in zip(rows(4), sorted(times.items())):
        a, b = min(intervals)[0], max(intervals)[1]
        assert line == ["$G_"+g+"$",i,f"$({p},{q})$",j,f"$({a:.4f},{b:.4f})$"], (line,a,b)

from ratio_separation import ENVELOPES
for i, line in enumerate(rows(9)):
    check_vector(line, [str(ENVELOPES[w][i]) for w in rules])
assert len(rows(9)) == 2
assert len(rows(8)) == 3
witness_log = (base/"combined/exact-report.txt").read_text(encoding="utf8")
for row in rows(8):
    old, new = re.findall(r"\d{3}", row[0])
    witness = next(s for s in witness_log.splitlines() if s.startswith(f"{old} -> {new}"))
    xi, min_old, new_gain = map(Fraction, re.findall(r"= (\d+/\d+)", witness))
    assert xi == Fraction(row[1]) and min_old > Fraction(row[2].strip("$>"))
    assert int(row[3]) == int(witness.split("at q = ")[-1])
    assert new_gain > Fraction(row[4].strip("$>"))
assert int(rows(10)[0][1].replace(",", "").split()[0]) == sum(int(r["pieces"]) for r in summary.values())
audit = (base/"lower/validation/audit.txt").read_text()
ends = (base/"lower/validation/ends.txt").read_text()
assert "First band comparisons 52 " in ends and "520 tests" in ends
for label, threshold in (("Max relative endpoint deviation", "1e-14"),
                         ("Max absolute discrepancy in reference", "1e-15"),
                         ("Max absolute discrepancy in upper", "1e-15")):
    value = next(s for s in audit.splitlines() if s.startswith(label)).split()[-1]
    assert Decimal(value) < Decimal(threshold)
for line in ends.splitlines()[-2:]:
    assert Decimal(line.split()[-1]) < Decimal("1e-15")
assert "1.0094778192,1.0106906111" in paper
ratio = next(r for r in source("combined/limits-48.csv") if r["rho"]=="38" and r["rule"]=="248")
assert ratio["R_lower"] + "," + ratio["R_upper"] in paper
print("PASS   cross-checks for all 12 tables, including upper and lower masses and limit data")
