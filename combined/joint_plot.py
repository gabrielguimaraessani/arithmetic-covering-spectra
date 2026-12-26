"""Reconcile the two calculations and render the central and tail limits.

Run python combined/joint_plot.py to write the data and plots next to this file.
With --check the reconstruction is isolated and compared with the saved tables.
"""
import argparse
import csv
from fractions import Fraction
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import NullLocator
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "lower"))
from calculate import Law

RULES = ("214", "224", "244", "248")
CASES = {(m, w) for m in (337, 338) for w in RULES}
TABLES = ("regions.csv", "central-cdf.csv", "ratio-bounds.csv")
INK, TEAL, BERRY = "#142E45", "#006C69", "#9E2F55"
SLATE, GRID = "#43586C", "#D6E2E7"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def write(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def close(x, y, name, rtol=0, atol=2e-15):
    if not math.isclose(x, y, rel_tol=rtol, abs_tol=atol):
        raise ValueError(f"{name}: {x} vs {y}")


def regions(out):
    lower = read(ROOT / "lower/data/summary.csv")
    upper = read(ROOT / "upper/data/upper_mass.csv")
    upper = [r for r in upper if int(r["m"]) in (337, 338)]
    peaks = {int(r["m"]): r for r in upper}
    require(len(peaks) == len(upper) == 2, "Missing or repeated peak")
    table = {(int(r["m"]), r["rule"]): r for r in lower}
    require(len(table) == len(lower) and set(table) == CASES, "Unexpected cases")
    results = []
    errors = []
    for m, w in sorted(CASES):
        tag = f"{m}-{w}"
        low, high = table[m, w], peaks[m]
        law = Law(m, w)
        p, rho = divmod(m*m + 8*m + 18, 64)
        require((int(high["P"]), int(high["rho"])) == (p, rho), tag + " peak")
        close(law.C, float(low["cut"]), tag + " lower cutoff", rtol=2e-15)
        for record in (low, high):
            close(law.T, float(record["T"]), tag + " upper cutoff", rtol=2e-15)
        require(1/64 < law.C < law.T < float(high["U"]), tag + " threshold order")
        # Both cutoffs have zero point mass. The lower region includes the atom.
        fl, ft = law.cdf(law.C), law.cdf(law.T)
        pl, pc, pu = float(low["cdf_cut"]), float(ft - fl), float(high[w])
        close(fl, pl, tag + " lower probability")
        close(fl - law.atom, float(low["lower_continuous"]), tag + " continuous part")
        close(law.atom, float(low["atom"]), tag + " atom")
        close(1 - ft, pu, tag + " upper probability from the pieces")
        close(float(low["above_T"]), pu, tag + " upper probability from tables")
        close(pl + pc + pu, 1, tag + " normalization")
        require(0 < min(pl, pc, pu) <= max(pl, pc, pu) < 1, tag + " positivity")
        results.append((m, w, rho, float(law.C), float(law.T), pl, pc, pu,
                        pl / pu, pl / (m*m*pu)))
        errors.append(abs(float(low["above_T"]) - pu))
        if (m, w) == (338, "248"):
            selected = law
    write(out / TABLES[0], "m rule rho b_m T P_L P_C P_U PL_over_PU PL_over_m2PU", results)
    print(f"Matched {len(results)} laws. Maximum |P_U(lower table) - P_U(upper table)| "
          f"= {max(errors):.3g} in binary64.")
    return selected


def central_cdf(out, law):
    # X = log(4 A^(1/6))/log B has inverse A = B^(6X)/4096.
    log_b = law.L / 3
    left, right = (np.log(a * 4096) / (6 * log_b) for a in (law.C, law.T))
    fl, ft = law.cdf(law.C), law.cdf(law.T)
    # Include both cutoffs, then sample CDF values directly from the additive pieces.
    x = np.r_[0., np.linspace(float(left), float(right), 501), 1.]
    y = np.zeros_like(x)
    for k in range(2, len(x) - 2):
        a = np.exp(6 * x[k] * log_b) / 4096
        y[k] = (law.cdf(a) - fl) / (ft - fl)
    y[-2:] = 1
    require(0 < left < right < 1 and np.all(np.diff(y) >= -1e-13), "Central CDF")
    write(out / TABLES[1], "X conditional_CDF_338_248 limiting_CDF", zip(x, y, x))
    return x, y


def ratio_bounds(out):
    rows = read(ROOT / "upper/data/limit_coefficients.csv")
    by_rho = {}
    require(sorted(int(row["residue"]) for row in rows) == list(range(32)), "Residues")
    for row in rows:
        r, rho = int(row["residue"]), int(row["rho"])
        require((r*r + 8*r + 18) % 64 == rho and r % 2 == rho % 2, "Residue map")
        coefficients = tuple(Fraction(row[w + "_exact"]) for w in RULES)
        require(min(coefficients) > 0, "Nonpositive coefficient")
        require(by_rho.setdefault(rho, coefficients) == coefficients, "Repeated rho")
    require(len(by_rho) == 12, "Expected twelve distinct rho values")
    order = sorted(by_rho, key=lambda r: by_rho[r][0])
    # The following integer inequalities certify disjoint bounds before rounding.
    # (log 2545)/2 < (41/40) log 49 and consecutive C-values grow by >41/40.
    require(2545**20 < 49**41, "Logarithmic bound")
    intervals = {}
    results = []
    for j, w in enumerate(RULES):
        values = [by_rho[r][j] for r in order]
        require(all(40*b > 41*a for a, b in zip(values, values[1:])), w + " separation")
        intervals[w] = []
        for rho, c in zip(order, values):
            scale = float(3 / (64*c))
            lo, hi = scale * math.log(49), scale * math.log(2545) / 2
            intervals[w].append((lo, hi))
            results.append((w, rho, rho % 2, c.numerator, c.denominator, lo, hi))
    write(out / TABLES[2], "rule rho parity C_numerator C_denominator ratio_lower ratio_upper",
          results)
    print("Verified 12 disjoint limit bounds within each of four rules by integer comparison.")
    return order, intervals


def plot(out, cdf, bounds):
    mpl.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 7.5, "pdf.fonttype": 42,
        "mathtext.fontset": "dejavusans", "text.color": INK,
        "axes.edgecolor": "#AEBFC9", "axes.labelcolor": SLATE, "axes.labelpad": 4,
        "axes.spines.right": False, "axes.spines.top": False, "axes.axisbelow": True,
        "xtick.color": SLATE, "ytick.color": SLATE, "xtick.labelsize": 7,
        "ytick.labelsize": 7, "xtick.major.size": 0, "ytick.major.size": 0,
        "xtick.major.pad": 4, "ytick.major.pad": 4, "axes.linewidth": .65,
        "legend.fontsize": 7, "legend.frameon": False,
    })
    fig = plt.figure(figsize=(6.4, 2.65))
    a = fig.add_axes([.084, .204, .37, .627])
    b = fig.add_axes([.58, .204, .4, .627])
    for panel, title in [(a, "A   Central conditional CDF"),
                         (b, "B   Limits of the tail ratio")]:
        panel.set_title(title, loc="left", color=INK, fontsize=9, weight="bold", pad=11)
        panel.grid(axis="y", color=GRID, lw=.58)
    x, y = cdf
    a.plot(x, y, lw=1.7, color=BERRY, label=r"248 at $m=338$", zorder=3)
    a.plot([0, 1], [0, 1], lw=1.15, ls=(0, (3, 2)), color=INK, label="Uniform limit")
    ticks = [0, .25, .5, .75, 1]
    labels = ["0", "0.25", "0.5", "0.75", "1"]
    a.set_xticks(ticks, labels)
    a.set_yticks(ticks, labels)
    a.set_xlim(0, 1)
    a.set_ylim(-.018, 1.018)
    a.set_xlabel(r"$X=\log(4A^{1/6})/\log B$")
    a.set_ylabel("Probability")
    a.legend(loc="upper left", handlelength=2.2, labelspacing=.6, borderpad=.35)

    order, intervals = bounds
    x = np.arange(len(order))
    b.set_yscale("log")
    b.set_xlim(-.5, len(order) - .5)
    b.set_ylim(.08, 2.55)
    b.set_xticks(x, [str(r) for r in order])
    ticks = [.1, .2, .5, 1, 2]
    b.set_yticks(ticks, [str(i) for i in ticks])
    b.yaxis.set_minor_locator(NullLocator())
    b.set_xlabel(r"$\rho$  (ordered by increasing $C_w$)")
    b.set_ylabel(r"$P_L/(m^2 P_U)$  limit")
    for i in x:
        b.plot([i, i], [intervals["214"][i][1], intervals["248"][i][0]],
               lw=.9, color="#BBCBD3", zorder=1)
    for w, marker, color in [("214", "o", TEAL), ("248", "D", BERRY)]:
        lo, hi = np.array(intervals[w]).T
        # The interval is narrower than the symbol. Place the marker at its midpoint.
        b.errorbar(x, (lo+hi)/2, yerr=(hi-lo)/2, fmt=marker, ms=4, mew=0,
                   color=color, label=w, zorder=3, elinewidth=1.0)
    b.legend(loc="upper right", ncol=2, handlelength=1, handletextpad=.4,
             columnspacing=1.2, borderpad=.1)
    fig.savefig(out / "regime-plot.pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(out / "regime-plot.png", dpi=300)
    plt.close(fig)


def generate(out):
    law = regions(out)
    plot(out, central_cdf(out, law), ratio_bounds(out))


def verify():
    with TemporaryDirectory() as directory:
        regenerated = Path(directory)
        generate(regenerated)
        for name in TABLES:
            old, new = HERE / name, regenerated / name
            with old.open(encoding="utf-8") as f, new.open(encoding="utf-8") as g:
                require(f.readline() == g.readline(), name + " header")
            arrays = [np.loadtxt(p, delimiter=",", skiprows=1) for p in (old, new)]
            require(all(np.isfinite(v).all() for v in arrays), name + " nonfinite values")
            np.testing.assert_allclose(*arrays, rtol=3e-12, atol=2e-14, err_msg=name)
        for path in (HERE, regenerated):
            for name, sig in (("regime-plot.pdf", b"%PDF"), ("regime-plot.png", b"\x89PNG")):
                f = path / name
                require(f.is_file() and f.stat().st_size > 1000 and
                        f.read_bytes().startswith(sig), name + " missing or invalid")
    print("Joint checks passed. All three CSVs reproduced and both plots present.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Regenerate and verify in isolation")
    if parser.parse_args().check:
        verify()
    else:
        generate(HERE)
