# Probability Laws for Arithmetic Covering Spectra of Period-Two Quadratic Irrationals

*Support, Phase Geometry and Distinct Asymptotic Regimes*

[Gabriel Magalhães Nunes Guimarães](https://orcid.org/0000-0001-6289-2233) · Version 1.0.0 · 26 December 2026 · Preprint for independent review

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25662718.svg)](https://doi.org/10.5281/zenodo.25662718)

**Preprint on Zenodo (v1.0.0):** [10.5281/zenodo.25662718](https://doi.org/10.5281/zenodo.25662718) ([record](https://zenodo.org/records/25662718)); all versions: [10.5281/zenodo.25662717](https://doi.org/10.5281/zenodo.25662717).

[Read the paper](arithmetic-covering-spectra.pdf) · [LaTeX source](arithmetic-covering-spectra.tex) · [Reproduce the work](REPRODUCIBILITY.md) · [Repository](https://github.com/gabrielguimaraessani/arithmetic-covering-spectra)

The manuscript treats six step rules on one two-dimensional torus. The lower and upper masses have different decay rates. After division by the square of the period digit, their ratio has twelve subsequential limits per rule. Across the four distinct laws all 48 constants are separated by rational bounds. The central law tends to the uniform distribution on a logarithmic scale.

![Conditional central CDF for 248 at m = 338 and bounds for the limiting ratios](combined/regime-plot.png)

## Computational supplements

| Directory | Scope | Starting point |
| --- | --- | --- |
| [lower/](lower/README.md) | Full distributions, exact support, lower bands, the atom, quantiles and gap probabilities | [Eight saved laws](lower/data/summary.csv) |
| [upper/](upper/README.md) | Upper bands, stage comparisons and exact residue coefficients | [32 classes](upper/data/limit_coefficients.csv) |
| [combined/](combined/README.md) | Joint region probabilities, central graph, proofs of separation and manuscript checks | [Region totals](combined/regions.csv) · [48 limit enclosures](combined/limits-48.csv) |

Each of the two computational supplements has its own data, programs, requirements, checksums and reproduction guide. Either can be copied out and run by itself. The joint calculations use both directories.

## Rebuild

Use Python 3.12 on Linux with GNU Make, Bash, a C++17 compiler and gzip. Run these commands at the archive root with assertions enabled.

```sh
python -m pip install -r requirements.txt
make check
make reproduce
make paper
```

The paper target uses pdfLaTeX with bundled vector figures. The other targets run without TeX. The numerical integration and exact arithmetic have different scopes, documented in Appendix B. The proposed threshold of 338 for permanent agreement of the lower counts remains open.

## Citation and provenance

Use [CITATION.cff](CITATION.cff) or [CITATION.bib](CITATION.bib). The two foundational articles are cited in the paper. The [integrity manifest](SHA256SUMS) covers the paper, source, checks and both computational supplements.

**Zenodo:** [record 25662718](https://zenodo.org/records/25662718) · Version DOI: [10.5281/zenodo.25662718](https://doi.org/10.5281/zenodo.25662718) · Concept DOI (all versions): [10.5281/zenodo.25662717](https://doi.org/10.5281/zenodo.25662717)

## License

This material is licensed under [Creative Commons Attribution 4.0 International (CC-BY-4.0)](https://creativecommons.org/licenses/by/4.0/). See [LICENSE](LICENSE).
