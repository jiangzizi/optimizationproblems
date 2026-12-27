# H200 refinements for constants 1a and 1b

**27 December 2026 UTC.** New integer certificates for [PR #1592](https://github.com/teorth/optimizationproblems/pull/1592) and [PR #1593](https://github.com/teorth/optimizationproblems/pull/1593). All bounds in the table are rounded upward to 21 decimal places. The decreases come from exact fractions. The results await independent verification.

| Constant | Public starting point | [First PR version](https://github.com/jiangzizi/optimizationproblems/tree/de603c8e2a4d09ff657d2445ae69b1ddcbc25816) | H200 refinement | Decrease from first PR |
|---|---:|---:|---:|---:|
| [Sidon autoconvolution](https://teorth.github.io/optimizationproblems/constants/1a.html) | [1.502640211943341604299](https://github.com/teorth/optimizationproblems/pull/1577) | 1.502640211916909485655 | **1.502640209900756640133** | ≈ 2.0161528e-09 |
| [Erdős minimum overlap](https://teorth.github.io/optimizationproblems/constants/1b.html) | [0.380854836237598822453](https://github.com/teorth/optimizationproblems/pull/1583) | 0.380854836237597599356 | **0.380854836237511546882** | ≈ 8.6052474e-14 |

## Check the numbers

Run `python3 -IB replay.py` in a writable checkout with Python 3.9+ and a C++17 compiler on a little-endian host. Use `python3 -IB replay.py --gmp` to also check all coefficients by a separate packed integer product. Neither check requires a GPU, Python packages or network access. See the [build notes](verify/README.md) and [recorded replay](reports/replay.log).

Each candidate is a complete array of unsigned little-endian 64-bit integers without a header. The six-prime transform and the GMP product agree byte for byte on both candidates, both public references and their pairwise sums. The check also directly re-sums the maximum, neighboring coefficients and runner-up. For the comparisons with the first PR versions, the two original fractions are preserved in [the first 1a report](reports/initial-1a.json) and [the first 1b report](reports/initial-1b.json).

## Sidon autoconvolution

The search starts from [Gebendorfer's N-R](https://github.com/RhudeJJJJ/optimizationproblems/tree/f36ad9e7b2bc5781af3ccc7efc17ed6a7de8b752/AC1-NR). It changes 857,971 of the 989,586 heights and preserves their sum. [Reference](sidon/NR.bin), [candidate](sidon/candidate.u64), [report](reports/sidon.json), [method](sidon/METHOD.md). The numerical data retain [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). See the [upstream credits](sidon/attribution/CREDIT.md).

Each height covers a cell of width w = 1/(2N) in [−1/4,1/4]. Each pair of indicators contributes a triangle of height w. The peak occurs at a knot, where the maximum discrete linear self-convolution coefficient M gives height wM. The mass is wS. The bound is

    S = 8913398255101964381833
    M = 60319549711766557957705898181634438214 at unique zero-based index 1109437
    2NM/S² = 119382763842136442046268697915941794348878808/79448668454054743311215228537992585820439889
    SHA-256 = 5650ac88f969363b9fce1316caae8d09050d52221051b4c74dcd6e4389258a72

## Erdős minimum overlap

The search starts from [BalAlperen's Bal2026g](https://github.com/BalAlperen/erdos36-1b-ub-1753088/tree/d2d73fb2a8cee98b65b96e3a1fd0de3e83b885bb). It changes 1,006,716 of the 1,753,088 heights and preserves their sum. [Reference](overlap/parent.u64), [candidate](overlap/candidate.u64), [report](reports/overlap.json), [method](overlap/METHOD.md). See the [license](overlap/LICENSE) and [upstream notices](overlap/NOTICE).

Each cell has width 2/N in [−1,1]. For D = 2⁵⁰ the heights aᵢ/D and their complements are extended by zero. The height constraints 0 ≤ aᵢ ≤ D and 2Σ aᵢ = ND ensure admissibility. The overlap interpolates linearly between grid shifts. For T(k) = Σᵢ aᵢ(D−aᵢ₋ₖ) over pairs in range, the bound is

    Σ aᵢ = 986900807943461011456
    M = 423187433127319071194546792507951677 at unique signed shift -206462
    2M/(ND²) = 423187433127319071194546792507951677/1111151527726453112505526214453100544
    SHA-256 = 2e2fcb94d5c9ed5a32a9cca8154dd6ca87860b77a250d4968369123e6e31cf6f

## Checking the interpolation between each public reference and its refinement

Let x and y be the two integer vectors and A and B their raw coefficient arrays. Compute H from x+y using the same formula, doubling D in the overlap case. By bilinearity, the raw profile at (1−t)x+ty is (1−t)²A + t(1−t)(H−A−B) + t²B. Set F=max A, G=max B and L=max(H−A−B). Its peak is at most

    F − t(1−t)(2F−L) − t²(F−G).

Since G < F, a nonnegative margin 2F−L proves that every interpolation with 0 < t ≤ 1 strictly improves on the public reference. The mass is constant and the box constraints are convex. This test does not establish monotonicity.

| Constant | Exact margin 2F−L | Full interval certified |
|---|---:|---|
| 1a | 58403592613062889079135410996 | yes |
| 1b | 27318695994683678427996 | yes |

The endpoint comparisons rely on complete integer calculations. OpenAI Codex assisted with optimization, numerical checks and writing. The computations were performed on the submitting side.
