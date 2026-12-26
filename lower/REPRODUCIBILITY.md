# Lower supplement

The calculations refer to the continuous two-torus phase measure. Results for 248 concern an extension of the original five-rule family. The lower cutoff is b_m = Y_24^3. It is distinct from the upper threshold T.

## Query the saved distributions

Python 3.12 with NumPy suffices for queries. Run commands in this directory. All probabilities in the CSV and program output are fractions. The PDF labels percentages and ppm explicitly.

    python calculate.py 338 248 0.015625 0.075 1.5 100 --quantile 0.5
    python calculate.py 337 244 9.8312

The cumulative distribution function includes the plateau. The continuous density is defined up to null sets, and the program returns zero at the plateau. At internal knots it uses a one-sided convention. The conditional lower CDF divides the unconditioned CDF by F(b_m) below the cutoff. It equals one above it. The lower median is conditional on A <= b_m and includes the atom. No interpolation over the CSV plot grid is used. The 241 and 242 queries read the paired 214 and 224 laws.

## Data

- data/summary.csv contains both component counts, the atom, continuous lower mass, CDF at the cutoff, conditional plateau share, late-stage mass (including its atom), upper threshold, upper probability, and the (3,-1) contribution. Here late means i > m/2.
- data/bands.csv records full and truncated bands in ascending order. All masses are continuous. Add the atom once, separately, when the event includes 1/64.
- data/windows338.csv uses the original five rules' common endpoints at 338 as a partition. G1 is the gap after the first band. G2 and G3 correspond to the two filled gaps labelled G_1 and G_2 in Section 8.3 of the unified preprint.
- data/stages.csv records the 53 end stages, including zeros. Middle stages cannot contribute to the lower window. Tiny numerical residuals in the atom may round to zero.
- data/quantiles.csv reports unconditional quantiles and quantiles conditional on the lower window.
- data/plateau_limits.csv contains the leading coefficients of log(B) times the plateau mass. The exact rational expressions with logarithms are returned by exact_coefficient in validation/limit_atom.py.
- data/grid-*.csv is a visualization grid at 338. It does not resolve every small gap. Use the actual coefficients for probabilities.
- support/support.json gives the exact full components for all eight cases. Each triple [a,b,c] denotes (a+b sqrt(D))/c with D in the record. Restrict to [1/64,b_m] to obtain the lower support.
- data/*.tsv.gz contains 852,314 additive pieces of the full continuous laws for m=337 and 338. Each has stage i, target (1,q), index j, weight W, time limits t0,t1 and coefficients a,b,c. The value q=-1 identifies (3,-1). For t0 < tau < t1, z=(tau-t0)/(t1-t0), the state-weighted phase area is a+b*z+c*z^2. At A=W^3/tau add that polynomial divided by L*A to the density, L=3 log(1+m*lambda). Sum all overlaps, including repeated indices from different states. The TSV precision follows the floating calculation. The release contains no simulated samples.

## Verification targets

From the lower/ directory, install the pinned packages in a Python 3.12 environment, then use GNU Make on Linux. Keep assertions enabled. The exact support calculation uses six worker processes. The C++ phase calculation and support calculation can run concurrently.

    python -m pip install -r requirements.txt
    make check
    make reproduce

1. The quick check verifies SHA256SUMS, runs verify_release.py and checks the two gap windows with support/gap_cert.py. The verifier applies 16-node Gauss–Legendre quadrature to each of the 852,314 pieces independently of the analytic primitives. It compares the implied masses, stages, band limits, cumulative probabilities and quantiles with the saved tables and checks a sample of the plotting grids. For floating values the comparison uses NumPy tolerances of 2e-12 absolute and 3e-13 relative. The reference output is in validation/verification.txt.
2. The full reproduction starts with code in a temporary directory. It rebuilds the exact support, coefficient files, numerical tables and plots. It requires equality for exact support records, compares numerical CSV entries and decompressed TSV coefficients with absolute tolerance 2e-12 and relative tolerance 1e-11, and checks that each plot is regenerated and nonempty. It also reports how many uncompressed TSV files agree byte for byte. Plot rendering can vary with fonts and library versions. Reference outputs in the package remain untouched.
## Individual commands

The bundled numeric tables were built on Linux x86-64, with extended precision long double, Python 3.12.16, NumPy 2.3.5, mpmath 1.3.0 and Matplotlib 3.10.8. Use a C++17 compiler and gzip. Keep assertions enabled. Run the following in a fresh copy if you wish to preserve the hashes of the distributed files.

    python -m pip install -r requirements.txt
    bash run.sh
    python support/exact_runs.py
    python support/gap_cert.py
    python validation/plateau_crosscheck.py
    python validation/cdf24.py
    python validation/limit_atom.py --check
    python analyze.py
    python check_ends.py
    python draw.py

The support run uses six processes. Its default output is deterministic. CDF and plateau cross-checks are specialized to m=338. The audit compares with reference values recorded from those two independent programs. The logs are under validation/. The code uses logarithmic primitives, with short series for small arguments to avoid subtractive cancellation. The phase mass checks measure numerical agreement. They do not produce certified interval enclosures. Different long-double implementations, near-degenerate projections or very large m may require tighter control of precision. Exact field arithmetic verifies support and the boundaries of the two gap windows.

## Another value of m

After compiling with `c++ -std=c++17 -O3 law.cpp -o law`, the following computes the law through the lower cutoff without traversing the middle. The 53 end stages are evaluated with their entire output ranges so that the atom can be recovered. Only CDF and density queries up to the cutoff are valid in ends mode.

    ./law 400 248 ends > ends.tsv
    python calculate.py 400 248 0.20 1 2 --ends --file ends.tsv --quantile 0.5

For a full calculation replace ends with full in the first command and remove --ends in the second. The C++ program is a numerical implementation for ordinary finite parameters. Theoretical statements for arbitrary m do not assert uniform machine precision. The universal 338 threshold in the original five-rule conjecture is unresolved.

## Inputs and provenance

- Gabriel Magalhães Nunes Guimarães, *Weighted interval coverings from period-two quadratic irrationals*, v1.0.0, DOI 10.5281/zenodo.25643515. Sections 2 and 3 supply the definitions. The unmodified support/celulas.py and support/quadratico.py are from the author's supplied archive under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The support driver uses the existing general step table with 248. The source ZIP SHA-256 is c23eeb07643d680ecdd8116292aa8f44e81f85eb46b1ff5d928c4b5c8a8a635e. The source PDF SHA-256 is 4d582fed48d361acecf3e6386cddafd12f8d488ab4ba3c9620b9873c22e6faa2.
- The earlier *Common Upper Bands, Unequal Mass* working note defines the probability model and discusses its connection with *The Irrational Boundary of a Farey Covering*, DOI 10.5281/zenodo.25436968. validation/upper_reference.py reproduces phase_law.py from that working note. It is included here so that this supplement can run independently of upper/. The combined check also uses the upper supplement directly. The source archive SHA-256 is cc0aa7c9c37a29f80ef9286363303d3ce1515bd724c179e7dd5f20f51f679e7e.

Use sha256sum -c SHA256SUMS before rebuilding. Floating point formatting may change between builds.
