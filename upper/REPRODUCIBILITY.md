# Upper supplement

The scripts evaluate the continuous law of the two phases. The probability columns cover rules 214, 224, 244 and 248. The other two laws coincide with the first two under exchange of the two odd classes. Thus the column for 214 also gives 241, and the column for 224 gives 242.

## Run the complete check

Use Python 3.12 in the upper/ directory. The following commands create an isolated environment, install the numerical dependencies and run the checks.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -B experiments/verify.py
```

On Windows, use `py -3.12 -m venv .venv` and `.venv\Scripts\python.exe` in place of the activated interpreter. The reference run used CPython 3.12.16, mpmath 1.3.0, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8 and Pillow 13.0.0. No network access is needed after installation. Leave Python assertions enabled.

The verifier builds the tables and three pairs of graphics in a temporary directory. It compares all exported table fields with the archive, checks the numerical and rational calculations, and removes temporary files on exit. A successful run prints `All computational checks passed.` To keep the freshly computed files, choose a directory that does not exist.

```sh
python -B experiments/verify.py --output ../reproduced-upper-bands
```

The optional destination receives subdirectories named `data` and `figures`. The verifier refuses to overwrite an existing directory. The numerical workflow runs separately from the manuscript build.

## Data dictionary

| File in data/ | Rows | Contents |
| --- | ---: | --- |
| upper_mass.csv | 243 | One row for each integer m from 160 through 401, plus 1000. The U and T columns give the maximum and the upper threshold. The four rule columns give unconditional probabilities above T. |
| upper_bands.csv | 573 | One row per upper band. Band 1 contains the maximum U. The z endpoints are distances from U, so their order reverses the order of the A endpoints. Each probability is unconditional. |
| limit_coefficients.csv | 32 | Residues modulo 32, peak remainders, upper counts and the four limiting coefficients. The exact columns contain rational numbers. The decimal columns are rounded for display. |
| conditional.csv | 363 | Strict-excess probabilities at m = 337, 338 and 347. Each group has 121 values of the scale from 104 through 110 at intervals of 0.05. |
| checks.txt | — | Reference diagnostics, including the rational stage certificate for m = 338. |

The probabilities are fractions. Multiply by 100 for percentages or by one million for parts per million. The input table of band counts by peak remainder comes from Table 1 of *Weighted interval coverings from period-two quadratic irrationals* (DOI [10.5281/zenodo.25643515](https://doi.org/10.5281/zenodo.25643515)). The finite interval merge checks its agreement with the computed band counts.

## Independent checks and tolerances

- `experiments/phase_law.py` uses 65 decimal digits of working precision for finite-scale integration. It writes up to 28 significant digits. Upper masses are computed by summing the contribution of each stage, including intervals entirely inside another interval. Rational arithmetic gives the exact limiting coefficients.
- `experiments/check.py` enumerates 192 offset classes and checks 3,816 conditional probabilities by state averaging. A separate binary64 quadrature with explicit state enumeration checks 972 total probabilities. It uses an absolute acceptance threshold of 2 × 10⁻¹⁵. The reference maximum difference was approximately 1.4004 × 10⁻¹⁶. The script tests each cyclic period from 1 through 32 with exact fractions.
- The same script performs 71,680 coupled evaluations with NumPy seed 620564. These diagnostics probe selected stages and include extra points near the two upper indices. The sample is designed to test the code and is unsuitable for estimating frequencies.
- `experiments/exact_338.py` brackets the square root on a rational grid of width 10⁻³⁵. It checks all 338 stages and certifies the two components conditional on the upper-band reduction. This check runs on the Python standard library alone with `python -B experiments/exact_338.py`.
- `experiments/figures.py` regenerates PDF and PNG versions of each plot. The verifier checks image dimensions and permits a maximum per-channel root-mean-square pixel difference of 5 on a 0–255 scale to accommodate rendering differences. It checks PDF signatures and end markers. Creation dates and PDF compression may differ across runs.
- `experiments/verify.py` compares the 1,211 CSV records and headers as strings after CSV parsing, so platform line endings do not affect the result. It compares the reference diagnostic log with the rerun, allowing the reported quadrature discrepancy to vary below the specified threshold.

Run the verifier for a non-destructive rebuild. Direct invocation of the two generator modules writes their respective files into the working directory. Use an empty directory when invoking those modules individually.

## Manuscript checks

The upper calculation works in this directory on its own. In the complete package, run `make joint` from the project root to check the manuscript against both supplements.
