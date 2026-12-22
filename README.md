# The cost of primality assurance in RSA prime generation

Code and measured data for the benchmark of the Fermat, Miller-Rabin,
Solovay-Strassen, Baillie-PSW and AKS primality tests at RSA prime sizes.

`python3 src/model.py` reproduces every table in the paper from the data in
`data/`; `python3 src/figures.py` reproduces every figure.

## Headline results

| | |
| --- | --- |
| Fermat vs Miller-Rabin, per round | the same cost at every size (ratio 0.98–1.01) |
| Share of generation time on the accepted prime | 2.3% – 6.4% |
| Cost of raising k from the FIPS 186-5 minimum to 10 | +6% to +9% |
| Cost of adding one strong Lucas test | +5% to +9% |
| Cost of a poor trial-division limit | up to +270% |
| AKS growth, measured | exponent 7.56 on bit length (R² = 0.9993) |

## Requirements

GMP and a C compiler, plus Python 3 for the analysis:

    sudo apt-get install libgmp-dev
    pip install -r requirements.txt

## Build and verify

    make all
    make check        # correctness harness; must print 0 mismatches throughout

`make check` runs the full validation: Baillie-PSW and 12-base Miller-Rabin
against trial division for every odd n < 200,000; Miller-Rabin base 2 and
Baillie-PSW against 16 known base-2 strong pseudoprimes; the strong Lucas test
against 10 known strong Lucas pseudoprimes; Fermat against 10 Carmichael
numbers over every coprime base; Baillie-PSW against GMP on 300 random 256-bit
values; and AKS against trial division for every integer 2–400.

## Reproduce the measurements

The repository ships the measured data, so the tables and figures can be
regenerated without re-running the benchmarks:

    make tables       # every table in the paper
    make figures      # every figure, into figures/

To measure again on your own hardware (timings will differ; ratios should not):

    ./bin/bench_ops 400        > data/ops3.csv        # per-operation costs, interleaved
    ./bin/bench_trialdiv       > data/tdsweep.csv     # trial-division cost and survival
    ./bin/bench_candidates 60000 > data/candidates.csv
    ./bin/bench_keygen 1.0     > data/keygen.csv      # ~6.5 min
    ./bin/aks 30               > data/aks.csv         # ~5.5 min
    make tables figures

## Files

| Path | What it is |
| --- | --- |
| `src/ptests.h` | the five tests plus trial division; the only place an algorithm is implemented |
| `src/check.c` | correctness harness (paper, Section 3.2) |
| `src/bench_ops.c` | interleaved per-operation benchmark with a drift reference (Section 3.3) |
| `src/diag_drift.c` | the diagnostic that isolated the timing artefact (Section 4) |
| `src/bench_keygen.c` | end-to-end prime generation, used to validate the cost model |
| `src/bench_candidates.c` | candidate counts and trial-division survival fractions |
| `src/bench_trialdiv.c` | trial-division cost and survival across eight limits |
| `src/aks.c` | reference AKS implementation and timing sweep |
| `src/model.py` | the cost model; prints every table in the paper |
| `src/figures.py` | the five figures |
| `data/` | the measured data behind the paper |
| `figures/` | the generated figures |

Supporting material, not used in the paper: `src/census.c` computes exact
Fermat-liar and strong-liar counts for every odd composite below a bound using
Monier's formula, with `src/verify_formulas.py` checking those formulas against
brute force and `src/analyze_census.py`, `src/census_extremes.py` summarising
the result. It reproduces the classical characterisation of the composites
attaining the φ(n)/4 bound; it is included for completeness, not as a result.

## Two measurement pitfalls

Both of these produced wrong numbers during this work, and both are easy to hit.

**Interleave the measurements.** `bench_ops.c` measures every operation once per
batch in rotating order. Running one test to completion and then the next
produced artefacts up to 77% on a shared cloud VM — large enough to make one
test appear to cost nearly twice another when the two do identical work.
`diag_drift.c` reproduces that effect. Do not reorder the measurement loop.

**Keep the `volatile` sink.** Every timed result is accumulated into a
`volatile` variable. Without it the compiler eliminates the calls, and trial
division appears to take 25 ns regardless of the limit.

## Licence

MIT, see `LICENSE`.
