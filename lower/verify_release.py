"""Verify the supplied probability tables without rebuilding the phase geometry.

Requires NumPy and the standard library. Uses independent 16-node Gauss-Legendre
integration in local time, not the logarithmic primitives in calculate.py. This
is a floating-point consistency test, not an interval proof of mass values.
"""
import csv
from decimal import Decimal, localcontext
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
CASES = {(m, w) for m in (337, 338) for w in ("214", "224", "244", "248")}
NODES, WEIGHTS = np.polynomial.legendre.leggauss(16)
A0 = 1 / 64


def rows(name):
    with (DATA / (name + ".csv")).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def require(test, message):
    if not test:
        raise ValueError(message)


def near(actual, expected, name):
    np.testing.assert_allclose(actual, np.asarray(expected, dtype=float),
                               atol=2e-12, rtol=3e-13, equal_nan=False, err_msg=name)


def intervals(record):
    with localcontext() as ctx:
        ctx.prec = 65
        d = Decimal(record["D"]).sqrt()
        return [(float((a + b*d)/c), float((p + q*d)/s))
                for (a, b, c), (p, q, s) in record["bands"]]


def verify(summary, record):
    m, w = int(summary["m"]), summary["rule"]
    tag = f"{m}-{w}"
    lam = 1 + np.sqrt(1 + 2/m)
    norm = 3*np.log1p(m*lam)
    cut = ((49*m - 1152)**2/(16*m*(m+2)))**3
    near(cut, summary["cut"], tag + " cutoff")
    table = np.loadtxt(DATA / (tag + ".tsv.gz"), skiprows=1, unpack=True)
    require(np.isfinite(table).all(), tag + " nonfinite TSV value")
    i, q, j, W, t0, t1, a, b, c = table
    require(len(i) == int(summary["pieces"]), tag + " piece count")
    require(np.all(table[:3] == np.floor(table[:3])) and
            np.all((i >= 0) & (i < m) & (q <= i) & (q >= -1) & (j >= 1)),
            tag + " invalid row index")
    require(np.all((q >= 0) | ((i == 0) & (j == 1) & (w == "248"))),
            tag + " invalid exceptional row")
    near(W, j*np.where(q == -1, 3-lam, 1+q*lam), tag + " weights")
    require(np.all((t0 < t1) & (t0 >= (1+i*lam)**3*(1-1e-13)) &
                   (t1 <= (1+(i+1)*lam)**3*(1+1e-13))), tag + " time bounds")
    vertex = np.clip(np.divide(-b, 2*c, out=np.zeros_like(b), where=c != 0), 0, 1)
    for value in (a, a+b+c, a+vertex*(b+vertex*c)):
        require(np.all((value >= -1e-12) & (value <= 1+1e-12)), tag + " phase area")
    left, right, r = W**3/t1, W**3/t0, (t1-t0)/t0

    def integrate(idx, u=0.0):
        # Integral over local times u <= z <= 1, with d(tau)/tau = r dz/(1+r z).
        aa, bb, cc, rr = a[idx], b[idx], c[idx], r[idx]
        result = np.zeros_like(aa)
        for node, weight in zip(NODES, WEIGHTS):
            z = u+(1-u)*(node+1)/2
            result += weight*(aa+z*(bb+z*cc))/(1+rr*z)
        return result*rr*(1-u)/(2*norm)

    mass = integrate(slice(None))
    atom = 1 - mass.sum()
    near(atom, summary["atom"], tag + " atom")
    near(mass[q == -1].sum(), summary["extra_row_mass"], tag + " extra row")
    order = np.argsort(left)
    starts, ends = left[order], np.maximum.accumulate(right[order])
    split = np.flatnonzero(starts[1:] > ends[:-1]*(1+2e-14)) + 1
    computed = np.column_stack((starts[np.r_[0, split]], ends[np.r_[split-1, -1]]))
    require(record["D"] == 4*m*(m+2), tag + " quadratic field")
    bounds = intervals(record)
    near(computed, bounds, tag + " exact support")
    require(len(bounds) == int(summary["full_count"]), tag + " full count")

    def at(x, individual=False):
        crossing = (left < x) & (x < right)
        z = (right[crossing]/x-1)/r[crossing]
        partial = integrate(crossing, z)
        if individual:
            value = np.where(right <= x, mass, 0)
            value[crossing] = partial
            return value
        return atom + mass[right <= x].sum() + partial.sum()

    lower = at(cut, True)
    fc = atom + lower.sum()
    near([fc, lower.sum(), atom/fc, 1-at(float(summary["T"]))],
         [summary[k] for k in ("cdf_cut", "lower_continuous", "conditional_atom", "above_T")],
         tag + " marginal probabilities")

    def matching(name):
        return [x for x in rows(name) if int(x["m"]) == m and x["rule"] == w]

    stage = matching("stages")
    ids = np.array([int(x["stage"]) for x in stage])
    require(sorted(ids) == list(range(27))+list(range(m-26, m)), tag + " stage set")
    continuous = np.bincount(i.astype(int), mass, minlength=m)
    window = np.bincount(i.astype(int), lower, minlength=m)
    total = 3*np.diff(np.log1p(np.arange(m+1)*lam))/norm
    plateau = total-continuous
    for key, arr in (("plateau", plateau), ("lower_continuous", window),
                     ("all_continuous", continuous), ("stage_total", total)):
        near(arr[ids], [x[key] for x in stage], tag + " " + key)
    near(plateau[25:m-24]+window[25:m-24], 0, tag + " middle stages")
    near((plateau+window)[m//2+1:].sum(), summary["late_total"], tag + " late mass")
    for scope, ceiling in (("lower", cut), ("full", np.inf)):
        listed = [x for x in matching("bands") if x["scope"] == scope]
        expected = [(l, min(h, ceiling)) for l, h in bounds if l < ceiling]
        require(len(listed) == len(expected) == int(summary[scope+"_count"]),
                tag + " " + scope + " count")
        for k, (band, (l, h)) in enumerate(zip(listed, expected), 1):
            prob = at(h)-at(l)
            near([k, l, h, prob], [band[f] for f in
                 ("ascending_band", "left", "right", "continuous_mass")], tag + " band")
            if scope == "lower":
                near(prob/fc, band["conditional_on_lower"], tag + " conditional band")

    quantiles = matching("quantiles")
    near([float(x["p"]) for x in quantiles], [.25, .5, .75, .9, .95, .99], tag + " levels")
    for row in quantiles:
        for key, scale in (("full_quantile", 1), ("conditional_lower_quantile", fc)):
            target, x = float(row["p"])*scale, float(row[key])
            near(x if target <= atom else at(x), A0 if target <= atom else target,
                 tag + " " + key)
    if m == 338:
        windows = [x for x in rows("windows338") if x["rule"] == w]
        require(len(windows) == 7, tag + " partition length")
        previous = A0
        for row in windows:
            l, h = float(row["left"]), float(row["right"])
            near(l, previous, tag + " partition continuity")
            near(at(h)-at(l), row["continuous_mass"], tag + " interval mass")
            previous = h
        near(previous, cut, tag + " last interval")
        grid = np.loadtxt(DATA / f"grid-{w}.csv", delimiter=",", skiprows=1)
        x, cdf, density, conditional = grid.T
        require(np.all(np.diff(x)>0) and np.all(np.diff(cdf)>=-1e-13)
                and np.all(density>=-1e-13), tag + " CDF grid")
        near([x[0], x[-1], cdf[0], cdf[-1]], [A0, cut, atom, fc], tag + " grid limits")
        near(conditional, cdf/fc, tag + " conditional CDF")
        for k in range(15, len(x), 32):
            near(at(x[k]), cdf[k], tag + " sampled CDF")
            active = (left < x[k]) & (right >= x[k])
            z = (right[active]/x[k]-1)/r[active]
            y = a[active]+z*(b[active]+z*c[active])
            near(y.sum()/(x[k]*norm), density[k], tag + " sampled density")
    print(f"{tag}   {len(i):6d} pieces   atom {atom:.12f}   F(cut) {fc:.12f}")
    return len(i)


if __name__ == "__main__":
    summary = rows("summary")
    records = json.loads((ROOT / "support" / "support.json").read_text(encoding="utf-8"))
    for group in (summary, records):
        require(len(group) == len(CASES) and {(int(r["m"]), r["rule"]) for r in group}
                == CASES, "Expected exactly eight distinct cases")
    exact = {(x["m"], x["rule"]): x for x in records}
    count = sum(verify(x, exact[int(x["m"]), x["rule"]]) for x in summary)
    require(count == 852314, "Unexpected total piece count")
    print(f"PASS   {len(summary)} laws   {count:,} additive pieces")
