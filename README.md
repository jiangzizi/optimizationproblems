# H200 refinements for constants 1a and 1b

[Sidon PR #1592](https://github.com/teorth/optimizationproblems/pull/1592) and [minimum overlap PR #1593](https://github.com/teorth/optimizationproblems/pull/1593) give upper bounds on their respective constants. The values below round upward to 21 places. Independent review is pending.

| Constant | Public reference | [First PR version](https://github.com/jiangzizi/optimizationproblems/tree/de603c8e2a4d09ff657d2445ae69b1ddcbc25816) | [H200 starting vector](https://github.com/jiangzizi/optimizationproblems/tree/9275ad967a9e7271f5865b76dc471565139c7612) | Current certificate |
|---|---:|---:|---:|---:|
| [Sidon autoconvolution](https://teorth.github.io/optimizationproblems/constants/1a.html) | [1.502640211943341604299](https://github.com/teorth/optimizationproblems/pull/1577) | 1.502640211916909485655 | 1.502640209900756640133 | **1.502640183194034206324** |
| [Erdős minimum overlap](https://teorth.github.io/optimizationproblems/constants/1b.html) | [0.380854836237598822453](https://github.com/teorth/optimizationproblems/pull/1583) | 0.380854836237597599356 | 0.380854836237511546882 | **0.380854836237468504673** |

The decreases come from subtracting the exact fractions before rounding.

| Constant | From public reference | From first PR version | From H200 starting vector | History |
|---|---:|---:|---:|---|
| 1a | 2.87493074e-8 | 2.87228753e-8 | 2.67067224e-8 | [10 accepted runs](sidon/continuation.json) |
| 1b | 1.30317780e-13 | 1.29094683e-13 | 4.30422085e-14 | [1 accepted run](overlap/continuation.json) |

## Check the numbers

Run `python3 -IB replay.py` in a writable checkout with Python 3.9+ and a C++17 compiler on a little-endian host. Use `python3 -IB replay.py --gmp` for an additional packed integer multiplication. Both checks run offline without GPUs or third-party Python packages. See the [build notes](verify/README.md) and [recorded replay](reports/replay.log).

Each candidate is a complete array of unsigned little-endian 64-bit integers without a header. The six-prime transform and the GMP product agreed byte for byte on both public references, both candidates and the two pairwise sums. The verifier re-sums the maximum, neighboring coefficients and runner-up directly. The first PR fractions are in [the original 1a report](reports/initial-1a.json) and [the original 1b report](reports/initial-1b.json).

## Sidon autoconvolution

The current vector differs from [Gebendorfer's N-R](https://github.com/RhudeJJJJ/optimizationproblems/tree/f36ad9e7b2bc5781af3ccc7efc17ed6a7de8b752/AC1-NR) at 887,012 of 989,586 heights and preserves the sum. [Reference](sidon/NR.bin), [candidate](sidon/candidate.u64), [report](reports/sidon.json), [method](sidon/METHOD.md). The numerical data retain [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). See [the upstream credits](sidon/attribution/CREDIT.md).

Each height covers a cell of width w = 1/(2N) in [−1/4,1/4]. Each pair of indicators contributes a triangle of height w. The peak occurs at a knot, where the maximum discrete linear self-convolution coefficient M gives height wM. The mass is wS.

    S = 8913398255101964381833
    M = 60319548639695239174810741406498321629 at unique zero-based index 1262166
    2NM/S² = 119382761720322905908088524690982096215111188/79448668454054743311215228537992585820439889
    Exact decrease from N-R = 2284094191745490363787155815524929300/79448668454054743311215228537992585820439889
    Exact decrease from first PR = 2281994195114793413873596931648070012/79448668454054743311215228537992585820439889
    SHA-256 = ef2cec711871f2fc4de3beed26818945a32f02c69048ce87c3b229f191b73888

## Erdős minimum overlap

The current vector differs from [BalAlperen's Bal2026g](https://github.com/BalAlperen/erdos36-1b-ub-1753088/tree/d2d73fb2a8cee98b65b96e3a1fd0de3e83b885bb) at 1,006,716 of 1,753,088 heights and preserves the sum. [Reference](overlap/parent.u64), [candidate](overlap/candidate.u64), [report](reports/overlap.json), [method](overlap/METHOD.md). See the [license](overlap/LICENSE) and [upstream notices](overlap/NOTICE).

Each cell has width 2/N in [−1,1]. For D = 2⁵⁰ both the heights aᵢ/D and their complements are extended by zero outside the interval. The conditions 0 ≤ aᵢ ≤ D and 2Σ aᵢ = ND ensure admissibility. The overlap interpolates linearly between grid shifts. Write T(k) = Σᵢ aᵢ(D−aᵢ₋ₖ) over all pairs in range.

    Σ aᵢ = 986900807943461011456
    M = max T(k) = 423187433127271244778764949304403587 at unique signed shift -210510
    2M/(ND²) = 423187433127271244778764949304403587/1111151527726453112505526214453100544
    Exact decrease from Bal2026g = 144802800192659342868263/1111151527726453112505526214453100544
    Exact decrease from first PR = 143443754098103706375011/1111151527726453112505526214453100544
    SHA-256 = e669dd2ab6f9145c714c4a87ffde11901e220331b63a44e206b678a7d2bd6cec

## Interpolation check

For a public reference x and its refinement y, let A and B be the raw coefficient arrays. Compute H from x+y, doubling D in the overlap case. By bilinearity the raw profile at (1−t)x+ty is (1−t)²A + t(1−t)(H−A−B) + t²B. Set F=max A, G=max B and L=max(H−A−B). The interpolated peak is at most

    F − t(1−t)(2F−L) − t²(F−G).

Since G < F, a nonnegative margin 2F−L certifies strict improvement over the public reference for every 0 < t ≤ 1. A negative margin leaves this test inconclusive. Endpoint comparisons hold separately by exact arithmetic.

| Constant | Margin 2F−L | Full interval |
|---|---:|---|
| 1a | -33509067216579198540800900392600 | inconclusive |
| 1b | 44988756759769301157252 | certified |

OpenAI Codex assisted with optimization, numerical checks and writing. The submitting team ran both integer checks.
