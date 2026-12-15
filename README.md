# Weighted collision allocation

**Version 1.0.1** · [License](LICENSE) · [Expected counts](reference/table4.csv)

Reference implementation for *Error-based macroparticle allocation for weighted Coulomb collisions in electron beams*.

Which collision cells need more macroparticles? This example holds a weighted electron beam fixed and distributes additional particles to control the initial growth rate of emittance or energy spread. In the 1,024-cell hot example, the 1% bound requires 931,968 macroparticles. A common subdivision factor requires 1,048,576. The program computes both budgets from particle states.

The manuscript cites [version 1.0.0](https://github.com/DrShi-design/weighted-collision-allocation/tree/fb75b178ac53097e71fcc828d193acbc72d4d0f1). Version 1.0.1 uses the same numerical methods, six inputs, reference counts and license. The changes affect source documentation and command-line help text storage.

This repository contains the study implementation, tests and synthetic examples. The optional pair test reads two verified routines from a separately supplied WarpX archive at run time. The files in the compatibility directory are small local adapters for that test. The SwissFEL measurements are reported by [Prat et al.](https://doi.org/10.1103/PhysRevAccelBeams.25.104401) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Neither the upstream source distribution nor the experimental data are included here.

## Reproduce the particle counts

Use Python 3.10 or newer and a C++17 compiler with a GCC-compatible command line. Run from the repository root in a terminal. No external physics code, package installation or network access is needed for the default calculation. The compiler command defaults to `c++`. If needed, set `CXX` to an executable name or path without extra flags, for example `export CXX=g++` in a POSIX shell or `$env:CXX="clang++"` in PowerShell. The compiler and its runtime libraries should be on the search path. Use a writable temporary directory.

```text
python check_files.py
python -m unittest discover -s tests -v
python reproduce.py
```

The final command builds `src/cached.cpp`, calculates all six rows of Table 4, then compares them with `reference/table4.csv`. CSV goes to standard output. Diagnostics go to standard error. Successful completion ends with `Six cases verified. All 24 discrete budget checks passed.` The 24 checks cover 0.5%, 0.65%, 1% and 2% tolerances on each input. The output counts at 1% are:

| Input | Observable | Cells | Uniform | Balanced | Weight priority | Response | Saving vs uniform |
|---|---|---:|---:|---:|---:|---:|---:|
| hot | emittance | 1024 | 1048576 | 1014656 | 1012032 | 931968 | 11.12% |
| cold16 | energy spread | 256 | 81920 | 77888 | 77376 | 75456 | 7.89% |
| cold40 | energy spread | 256 | 81920 | 77888 | 77376 | 75520 | 7.81% |
| cold74 | energy spread | 256 | 81920 | 77952 | 77504 | 75584 | 7.73% |
| hot25 | emittance | 256 | 196608 | 191424 | 191360 | 177280 | 9.83% |
| cold30 | energy spread | 256 | 65536 | 58688 | 58240 | 57024 | 12.99% |

Balanced uses the expected bound when extra blocks are assigned uniformly at random. Weight priority uses the sum of squared particle weights in a cell. At the fixed hot-beam budget of 931,968, the bounds are about 1.0884% for balanced, 1.0860% for weight priority and 0.99995% for response. Removing one 64-particle block from the optimal budget raises its best possible bound to about 1.00002%.

## Model and intermediate outputs

Each cell starts with 64 parents. A factor `r` replaces each parent by `r` copies at the same position and momentum with weight divided by `r`. The represented charge and initial phase-space distribution are unchanged. Subsequent random pairings can differ. This numerical operation neither creates physical electrons nor increases beam current.

For each cell, `L` is the limiting initial rate under subdivision and `d` is the signed parent rate minus `L`. Under a fixed, nondegenerate correction core and inactive energy cap, the rate at factor `r` is `L + d/r`. For equal cell weights, set `b[j] = abs(d[j]) / abs(sum(L))`. The target is `sum(b[j]/r[j]) <= tolerance`. The largest available decrease `b[j]/(r[j]*(r[j]+1))` selects the next equal-cost block. `allocation.certificate` checks both the ordering of marginal gains and the best bound at one block less. The minimum is within uniform integer subdivision of each cell at equal block costs. With mixed signs the absolute-defect bound can be conservative. A near-zero mean rate needs a separate absolute error criterion.

```text
python reproduce.py --detail rates
python verify_splitting.py
```

Choose a new output directory. Each CSV contains one row per cell in input order. The relevant columns are `protected_Lg` and `infinite_clone_Lg` for emittance or `protected_energy_Lg` and `infinite_clone_energy_Lg` for energy spread, in inverse seconds. `allocation.rates` converts to inverse picoseconds. Each `.alloc` file lists the integer factors, one per cell. `verify_splitting.py` explicitly expands the first four cells of each new ensemble at three factors and recomputes the finite-particle response. The 24 comparisons test the inverse law separately from the 24 budget checks. The comparison threshold is 1e-9 relative.

For other tolerances, use the cached coefficients without rerunning the collision calculation. After writing `rates` above:

```python
import csv
from allocation import allocate, certificate, coefficients, rates

with open("rates/hot.csv", newline="") as stream:
    limit, defect = rates(list(csv.DictReader(stream)), energy=False)
b = coefficients(limit, defect)
factors = allocate(b, 0.01)
print(64 * sum(factors), certificate(b, factors, 0.01))
```

## Synthetic inputs

The six plain-text files contain 2,304 cell cases. Each starts with the number of cells and the number of parents per cell. The next line contains the speed of light, elementary charge, electron mass, vacuum permittivity, proper number density (SI units) and Coulomb logarithm. The remaining lines list normalized weight, horizontal position in metres and the three components of momentum divided by electron mass times the speed of light, in cell-major order. The core threshold is 20 eV and the corrected energy cap is 50 eV.

Input regeneration and the optional stochastic test use NumPy and SciPy. The local verification used Python 3.12.16, NumPy 2.5.4, SciPy 1.18.1 and Clang 23.1.7 on 64-bit Windows. The supplied fixtures avoid dependence on random-number library versions. In an environment with NumPy and SciPy:

```text
python generate_inputs.py --output regenerated
python reproduce.py --inputs regenerated
```

Use a new directory. PCG64 seeds are 177701 plus cell number (zero-based) for `hot`, 68011437 for the common cold draws and 41276391 and 41276392 for the two additional ensembles. The first three cold optics cases reuse the first 256 sets of hot weights and the same normal draws. Cold case names give the beta function in metres. The laboratory energy spread of 1 keV is an assumed input. The target weight ratio is 100 for the first four examples and 25 for the last two. Integer weights are normalized in units of 1/8192. These are synthetic particle states. No measured particle records are distributed.

## Cost and independent summation

```text
python benchmark.py --report timing.json
python benchmark.py --all --trials 1 --report agreement.json
```

The first command compares `src/direct.cpp` with `src/cached.cpp` on `hot25` and `cold30`. The direct energy calculation visits the core for each pair. The cached version precomputes its moment sums, reducing cubic to quadratic work in the parent count. Each serial executable computes both observables. After one warm-up per method the order alternates for five trials. Timing includes process launch and file I/O, excludes compilation, Python parsing and allocation, and reports medians in seconds. The article reports 4.69 to 0.371 s and 6.41 to 0.460 s for those two loads. Wall times depend on the machine and its load. They do not measure a full accelerator simulation. The second command checks the two implementations across all six inputs with one measured run each. Neither command tests against a wall-clock threshold.

## Optional WarpX pair test

Obtain the source ZIP of [WarpX](https://github.com/BLAST-WarpX/warpx) at revision `a7a4adea0d40c7ce20de8619bc0568bc6b42a9d6` separately. The GitHub archive address for this revision is [source ZIP](https://github.com/BLAST-WarpX/warpx/archive/a7a4adea0d40c7ce20de8619bc0568bc6b42a9d6.zip). The test verifies the SHA-256 digests of `UpdateMomentumPerezElastic.H` and `ParticleUtils.H` before using the pair kernel and rotation routine in a temporary build. The exact paths and digests are in `kernel_check.py`. A different revision or line endings may fail this check. Keep the source ZIP intact.

Replace `path/to/warpx.zip` with the local archive path. The first command runs one batch per beam to check the build. Only the second computes the two simultaneous intervals.

```text
python kernel_check.py path/to/warpx.zip
python kernel_check.py path/to/warpx.zip --full --jobs 4 --report kernel.json
```

The serial harness in `optional/` supplies random draws, forms pairs, applies the correction and calculates diagnostics. Its small compatibility headers supply the required interfaces. The upstream source files are not included. No full WarpX installation is required. This is a pair-level test, with no field solver or transport.

The full calculation uses 32 batches per beam and 128 antipodal matchings per cell per batch. Seeds start at 91615000 and 91616000. Time steps are 1e-7 ps and 1e-8 ps respectively. The design tolerance is 0.65%, leaving 0.35 percentage points within the 1% band for sampling and finite steps. The reference signed differences from the limiting mean and Bonferroni-adjusted simultaneous 95% intervals are:

| Input | Mean | Interval |
|---|---:|---:|
| hot25 | −0.631% | [−0.728%, −0.533%] |
| cold30 | −0.617% | [−0.695%, −0.539%] |

Standard-library shuffling and floating-point arithmetic may differ across platforms. Compare the reported intervals and the 1% band. The independent draws test the allocated beams at the tighter design tolerance. They do not certify the exact 1% integer boundary.

## Scope and use

This package covers the central allocation, explicit splitting, two ways to compute the rates and the optional pair test. It does not reconstruct the full finite-time run archive, the SwissFEL comparison or all manuscript figures. Initial phase-space error, core changes, correction failure and later beam transport require separate tests.

The [Personal Noncommercial Research and Study License](LICENSE) limits use of the original code and synthetic examples to individual noncommercial research and personal study. This is publicly inspectable research software with restrictions on use and redistribution. Third-party dependencies retain their own terms. Please cite the software by project name, version and [repository URL](https://github.com/DrShi-design/weighted-collision-allocation).

