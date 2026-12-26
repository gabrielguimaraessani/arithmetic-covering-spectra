"""Rebuild and compare the computational supplement without changing its files."""
from __future__ import annotations

import argparse
import csv
import difflib
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
TABLES = {
    "conditional.csv": 363,
    "limit_coefficients.csv": 32,
    "upper_bands.csv": 573,
    "upper_mass.csv": 243,
}
FIGURES = ("Farey-Weighted-338", "Farey-Weighted-Period", "Farey-Weighted-Phase")


def run(script: str, cwd: Path) -> str:
    """Run one source file with the current interpreter and no bytecode writes."""
    env = os.environ.copy()
    env.update(MPLCONFIGDIR=str(cwd / ".mpl"), PYTHONUTF8="1")
    env.pop("PYTHONOPTIMIZE", None)
    result = subprocess.run(
        [sys.executable, "-B", str(ROOT / "experiments" / script)],
        cwd=cwd,
        env=env,
        stdout=subprocess.PIPE,
        encoding="utf-8",
        check=True,
    )
    return result.stdout


def compare_table(path: Path, size: int) -> None:
    """Compare every exported field, independent of newline convention."""
    with path.open(encoding="utf-8", newline="") as stream:
        computed = list(csv.reader(stream))
    with (ROOT / "data" / path.name).open(encoding="utf-8", newline="") as stream:
        expected = list(csv.reader(stream))
    if len(computed) != size + 1 or len(expected) != size + 1:
        raise ValueError(f"{path.name}: expected {size} records and one header")
    for number, (row, ref) in enumerate(zip(computed, expected), 1):
        if row != ref:
            raise ValueError(f"{path.name} line {number}: {row} differs from {ref}")
    print(f"Verified {path.name} ({size} records)")


def canonical_log(text: str) -> str:
    """Keep the check counts while allowing platform-level rounding in quadrature."""
    pattern = r"(max\. absolute discrepancy: )([0-9.eE+-]+)"
    match = re.search(pattern, text)
    if match is None or not 0 <= float(match[2]) < 2e-15:
        raise ValueError("Missing or excessive quadrature discrepancy")
    return re.sub(pattern, r"\1within tolerance", text)


def check_figures(path: Path) -> None:
    """Compare raster content and validate the PDF signature and end marker."""
    from PIL import Image, ImageChops, ImageStat

    for name in FIGURES:
        ref = ROOT / "figures"
        with Image.open(ref / f"{name}.png") as orig, Image.open(path / f"{name}.png") as new:
            if orig.size != new.size:
                raise ValueError(f"Unexpected image dimensions in {name}")
            diff = ImageChops.difference(orig.convert("RGB"), new.convert("RGB"))
            rms = max(ImageStat.Stat(diff).rms)
            if not math.isfinite(rms) or rms > 5:
                raise ValueError(f"Unexpected pixel change in {name} ({rms:.4g})")
        for base in (ref, path):
            pdf = (base / f"{name}.pdf").read_bytes()
            if not (pdf.startswith(b"%PDF-") and pdf.rstrip().endswith(b"%%EOF")):
                raise ValueError(f"Invalid PDF signature or trailer in {name}")
        print(f"Verified {name} (PNG max channel RMS {rms:.4g}, PDF framing)")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        help="keep regenerated data and plots in a new directory that does not yet exist",
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O or -OO so the numerical assertions are active.")
    if args.output is not None and args.output.exists():
        parser.error(f"Refusing to overwrite {args.output}")
    with tempfile.TemporaryDirectory(prefix="upper-bands-") as tmp:
        root = Path(tmp)
        data, graphs = root / "data", root / "figures"
        data.mkdir()
        graphs.mkdir()
        run("phase_law.py", data)
        for name, size in TABLES.items():
            compare_table(data / name, size)
        log = run("check.py", data) + run("exact_338.py", data)
        print(log, end="")
        ref = (ROOT / "data" / "checks.txt").read_text(encoding="utf-8")
        if canonical_log(log) != canonical_log(ref):
            delta = difflib.unified_diff(ref.splitlines(), log.splitlines())
            raise ValueError("Unexpected verification output\n" + "\n".join(delta))
        (data / "checks.txt").write_text(log, encoding="utf-8")
        run("figures.py", graphs)
        check_figures(graphs)
        if args.output is not None:
            args.output.mkdir(parents=True, exist_ok=False)
            for directory in (data, graphs):
                shutil.copytree(directory, args.output / directory.name,
                                ignore=shutil.ignore_patterns(".mpl"))
            print("Regenerated files saved in", args.output)
    print("All computational checks passed.")


if __name__ == "__main__":
    main()
