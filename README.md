# Two exact upper-bound improvements

**Computational note, 27 December 2026 UTC.** Both comparisons are with pinned public witnesses, including provisional submissions. The files here have been checked by two integer computations in the same research session. Independent reproduction and public review remain open. These improvements do not determine either infimum.

| Constant | Cells | Public reference | Candidate | Decrease from the exact fractions |
|---|---:|---:|---:|---:|
| [Sidon autoconvolution, 1a](https://teorth.github.io/optimizationproblems/constants/1a.html) | 989,586 | [1.502640211943341604299](https://github.com/teorth/optimizationproblems/pull/1577) | **1.502640211916909485655** | ≈ 2.643211864e-11 |
| [Erdős minimum overlap, 1b](https://teorth.github.io/optimizationproblems/constants/1b.html) | 1,753,088 | [0.380854836237598822453](https://github.com/teorth/optimizationproblems/pull/1583) | **0.380854836237597599356** | ≈ 1.223096995e-15 |

Both columns of bounds round upward to 21 places. Each candidate is an entire vector in increasing cell order, encoded as unsigned 64-bit little-endian heights with no header. Keep [the Sidon credits](sidon/attribution/CREDIT.md), [the overlap license](overlap/LICENSE) and [its notices](overlap/NOTICE) with the data.

## Reproduce both comparisons

From the unzipped directory, run `python3 -IB replay.py`. This requires Python 3.9+, a little-endian machine and a C++17 compiler supporting unsigned 128-bit integers. The standard test has no network or Python package dependencies. On Linux, `OPENMP=0` disables parallel compilation if necessary. To compare every coefficient against a second algorithm, run `python3 -IB replay.py --gmp` with 64-bit GMP and its shared library available. See [the verifier documentation](verify/README.md). The scripts build into a writable directory and use a temporary folder for coefficients.

The first method reconstructs the unpadded integer convolution by six prime-field transforms and mixed-radix reconstruction. The second packs the arrays into base 2¹⁹² and uses exact GMP multiplication. Fewer than 2²⁶ products of two numbers below 2⁶⁴ contribute to a coefficient, so no carry crosses a slot. The verification compares the two output files byte for byte, checks the total, re-sums the largest and nearby coefficients directly and compares both reduced fractions using integers. Small test cases include negative controls. The reports record SHA-256 digests of the inputs and full coefficient sequences.

## Sidon autoconvolution

[Gebendorfer's N-R](https://github.com/RhudeJJJJ/optimizationproblems/tree/f36ad9e7b2bc5781af3ccc7efc17ed6a7de8b752/AC1-NR) is the reference. This work changes 604,278 heights and preserves their sum. The supplied raw data are [the reference](sidon/NR.bin) and [the candidate](sidon/candidate.u64). The derived numerical data retain [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). See [sources and prior modifications](sidon/attribution/).

For N equal cells of width w = 1/(2N) on [−1/4, 1/4], let the nonnegative heights be aᵢ and let S = Σ aᵢ. Each pair of cell indicators contributes a triangle of height w to the convolution. Hence the maximum occurs at a knot, with value w times the maximum M of Σᵢ₊ⱼ₌ₖ aᵢaⱼ. The squared integral is (wS)². The exact quotient [in the report](reports/sidon.json) is

    S = 8913398255101964381833
    M = 60319549792699725452301234336671612100 at zero-based k = 922963 among 1979171 coefficients
    2NM/S² = 119382764002317101022881938564579027863181200/79448668454054743311215228537992585820439889
    SHA-256 = 2e0c32d9e2b2b3721b0d001dc033d14d03038d8633410b132c0370e5015c252b

## Erdős minimum overlap

[BalAlperen's Bal2026g](https://github.com/BalAlperen/erdos36-1b-ub-1753088/tree/d2d73fb2a8cee98b65b96e3a1fd0de3e83b885bb) is the reference. This work changes 1,006,692 heights while preserving their sum. See [Erdős problem 36](https://www.erdosproblems.com/36), [the reference](overlap/parent.u64) and [the candidate](overlap/candidate.u64).

For N equal cells on [−1,1], define f by aᵢ/D with D = 2⁵⁰ and 0 ≤ aᵢ ≤ D. The identity 2Σ aᵢ = ND gives integral one. Both f and its complement on this interval are extended by zero outside it. The overlap linearly interpolates values at grid shifts. At shift k in cells its value is 2T(k)/(ND²), where T(k) = Σᵢ aᵢ(D−aᵢ₋ₖ) over valid indices. The [exact report](reports/overlap.json) gives

    Σ aᵢ = 986900807943461011456
    M = max T(k) = 423187433127414688532863053010778598 at k = 665922 among 3506175 shifts
    2M/(ND²) = 211593716563707344266431526505389299/555575763863226556252763107226550272
    SHA-256 = 3c800bf21d1d418d07dd2e59c126affd4d5009cc8f3c8c142f1b7514fc8e5816

## A whole interval of strict improvements

Let x be the reference, y the candidate, d = y−x and F the maximum of the unscaled coefficients. Every z(t) = x + td, 0 ≤ t ≤ 1, satisfies the same box and mass constraints. At each index the coefficient along the segment equals the linear interpolation of its endpoint values minus t(1−t) times its quadratic coefficient in d. For 1a that coefficient is Σᵢ dᵢdₖ₋ᵢ and for 1b it is −Σᵢ dᵢdᵢ₋ₖ. In either case its absolute value is at most E = Σᵢ dᵢ² by Cauchy–Schwarz with zero padding. Thus

    F(z(t)) ≤ F(x) − t [F(x)−F(y)−(1−t)E].

| Profile | F(x)−F(y) | E |
|---|---:|---:|
| 1a | 1061048069948923041331872054 | 473487898748561961310022 |
| 1b | 1359046094555636493252 | 1561713216504682 |

The bracket is strictly positive for 0 < t ≤ 1 in both cases. The normalizing factor is constant along each segment. This proves strict improvement over the respective reference at every positive interpolation parameter. It does not establish monotonicity or local optimality.

## Search and attribution

See [Sidon search](sidon/METHOD.md) and [overlap search](overlap/METHOD.md) for the algorithms and replay commands. Both public reference profiles were recomputed on the H200 host. A connection failure interrupted transfer of the GPU overlap vector. The saved prefix initialized the local overlap solver. The final optimizations and the double verification used the local CPU. The Sidon candidate uses the full N-R reference, with no dependence on a missing GPU checkpoint. Both new integer arrays are self-contained.

Codex assisted with the search, implementation, arithmetic checks and writing. No external submission or review is implied.
