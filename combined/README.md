# Joint computations

The manuscript uses four law representatives. Substitute 214 for 241 and 224 for 242. Run `make joint` at the archive root to check the records below using the two separate supplements.

| File | Meaning |
| --- | --- |
| [regions.csv](regions.csv) | Unconditional probabilities, thresholds and ratios for both common digits and four laws. The central column comes from a difference of full-law CDF values. |
| [central-cdf.csv](central-cdf.csv) | Conditional central CDF of X = log(4 A^(1/6)) / log B for m = 338 under 248, with the limiting CDF for comparison. |
| [ratio-bounds.csv](ratio-bounds.csv) | Coarse analytical bounds from the common log 49 and log(2545)/2 inequalities, evaluated in floating point for plotting. |
| [limits-48.csv](limits-48.csv) | Refined disjoint enclosures of the limiting ratio P_L / (m² P_U), sorted by increasing ratio. Residue entries in one row give the same limit. Both endpoints are rounded outwards at ten decimal places. |
| [exact-report.txt](exact-report.txt) | Rational witnesses for the three strict lower inequalities and checks for the 128 upper table entries. |
| [separation-report.txt](separation-report.txt) | Enclosures for the lower residual and the smallest margin across 47 adjacent comparisons. |

- `strict_checks.py` enumerates the modular cycles, evaluates the witnesses, and rebuilds the upper coefficients using the integral of the clipped linear phase kernel. It checks the exact periods and separation for each rule.
- `ratio_separation.py` uses the 301 rational cells of Appendix A.3. The single-strip probabilities give lower and upper bounds without assuming independence. It checks the sign of every adjacent comparison across rules.
- `limit_intervals.py` uses the same cells, the finer bounds before rounding to integer residuals, and rational partial sums with a geometric tail bound for log 49. It rounds the lower endpoints down and the upper endpoints up. It verifies disjointness after rounding.
- `joint_plot.py` directly checks the two digit values shared by both supplements, calculates the conditional CDF and produces the two-panel [figure](regime-plot.pdf). Its right panel compares the two extreme rules using the coarse bounds. The plotted markers represent interval midpoints.
- `check_paper.py` cross-checks the twelve LaTeX tables with the reference CSVs, the rational stage comparisons and saved diagnostics. Numerical and exact verification are distinct from mathematical peer review.

To regenerate only the joint tables and figure in a fresh copy, use the following from the project root.

```sh
python -B combined/strict_checks.py > combined/exact-report.txt
python -B combined/ratio_separation.py > combined/separation-report.txt
python -B combined/limit_intervals.py
python -B combined/joint_plot.py
python -B combined/check_paper.py
```
