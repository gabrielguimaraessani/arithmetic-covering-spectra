# Reproducibility guide

## Environment

The reference run used Linux x86-64, Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0, Matplotlib 3.10.8 and Pillow 13.0.0. The lower calculation uses C++17 with extended-precision long double. Install GNU Make, Bash, gzip and a C++17 compiler. Avoid Python optimization flags that disable assertions. The paper also uses TeX Live with pdfLaTeX, Latin Modern, amsmath, amsthm, amssymb, booktabs, graphicx, geometry, microtype, titlesec, caption, fancyhdr, hyperref and xcolor. No external data retrieval is needed after installation.

## Reference checks

From the archive root in a fresh Python environment, run the commands below. The final command checks that rebuilding left every distributed file unchanged.

```sh
python -m pip install -r requirements.txt
make check
make reproduce
make paper
make hashes
```

- `make check` verifies SHA-256 manifests, integrates 852,314 saved pieces by 16-node Gauss–Legendre quadrature, checks the two gap windows, certifies the upper stages at 338 and runs the joint tests.
- `make reproduce` rebuilds the two supplements separately in temporary directories. It also runs the joint tests against the validated reference files. It uses six workers for exact interval support.
- `make joint` verifies the strict lower witnesses and exact coefficients, repeats the separation calculation, checks 48 outward-rounded intervals and regenerates the joint figure and tables in temporary storage. It cross-checks the printed tables against the data and reports.
- `make paper` makes three passes with pdfLaTeX and writes build/arithmetic-covering-spectra.pdf. This target uses the vector figures in the three subdirectories and the bibliography in the source. Shell escape is disabled. An optional EPS converter may report this on some distributions. All inputs are already PDF.
- `make hashes` verifies the top-level manifest, including the individual supplement manifests. Only the manifest itself and temporary build outputs are excluded.

The checksums identify the archived files. Recompiled PDF byte streams, font rendering and floating-point output may vary by platform. Rebuilding on a platform with a different long-double representation may require separate numerical review.

## How the results are checked

| Result | Evidence | Location |
| --- | --- | --- |
| Support, stage ranges and gap windows | Exact field calculations for m = 337 and 338 and a candidate test at 338 | [Lower guide](lower/REPRODUCIBILITY.md) |
| Phase masses and quantiles | Extended-precision computation, direct checks and an independent quadrature | [Lower verification](lower/verify_release.py) |
| Upper stages and residue coefficients | Rational comparisons, exact fractions and a separate high-precision evaluation of probabilities | [Upper guide](upper/REPRODUCIBILITY.md) |
| Three probabilities and conditional central CDF | Common thresholds checked against both implementations | [Joint guide](combined/README.md) |
| Distinct limits | 301 rational cells, exact comparisons and outward rounding of the logarithm | [Separation program](combined/ratio_separation.py) |
| Manuscript numbers | Comparison with stored tables, exact stage data and validation logs | [Table checks](combined/check_paper.py) |

The numerical programs evaluate the probability model defined in Section 2. They do not simulate points from the underlying sequence. The exact rational bounds in Appendix A.3 have a different scope from the finite-m probability tables, for which no global interval enclosure is claimed.

## Separate execution

Run `make -C lower reproduce` or `make -C upper reproduce` to regenerate one supplement. The requirements in each subdirectory are sufficient for that supplement. The local upper reference used for the lower comparison is retained for independent execution. The joint calculation reads the current upper data directly.

## Source records

The two working versions supplied for the merger had the following source archive checksums. They are provenance records, and neither archive is required to run this release.

| Working source | SHA-256 |
| --- | --- |
| Common upper bands, unequal mass, v1.0.0 | `f70ac5102b2c8885eac7c3dbd277a0c174fab15f746720d28ff4c374ab793568` |
| The lower-band law for period-two quadratic irrationals, v1.0.0 | `713e12e7fefca7ce7f58d1b0df3fb88b3410b49a6a0e558b92cf7d6044539d28` |

The two unmodified support modules from the author's [Weighted repository](https://github.com/gabrielguimaraessani/weighted-interval-coverings) retain their [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) terms. See the lower guide for their source. The [Farey source](https://github.com/gabrielguimaraessani/farey-irrational-boundary/blob/main/manuscrito/main.tex) gives the conventions for the phase translation.
