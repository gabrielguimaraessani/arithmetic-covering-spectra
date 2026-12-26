# Lower bands and the full distribution

This directory runs independently on Linux. From here, install the packages in requirements.txt in a Python 3.12 environment. Use `make check` for the saved coefficients and `make reproduce` for the complete calculation. The latter requires a C++17 compiler, Bash and gzip.

The full laws for m = 337 and 338 cover four rule representatives and include contributions from overlapping projections. The atom is stored separately in the summary table. The general numerical procedure is documented in [REPRODUCIBILITY.md](REPRODUCIBILITY.md).

[Summary](data/summary.csv) · [Band totals](data/bands.csv) · [Exact support](support/support.json) · [Query code](calculate.py)
