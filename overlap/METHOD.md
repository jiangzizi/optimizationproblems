# Refining the minimum overlap bound at 1,753,088 cells

## Data and criterion

The reference is [BalAlperen, Bal2026g](https://github.com/BalAlperen/erdos36-1b-ub-1753088/tree/d2d73fb2a8cee98b65b96e3a1fd0de3e83b885bb), the 27 December 2026 [proposal #1583](https://github.com/teorth/optimizationproblems/pull/1583) for [Optimization Constants 1b](https://teorth.github.io/optimizationproblems/constants/1b.html). Credit also goes to Filip Majchrzak, Eren Ercan, Corollary Labs and QUANTÆGIS. See LICENSE and NOTICE for the upstream chain. The input SHA-256 is `74888d1b4b5203ce781261fdf69e24b31867ec970f08a39e7bfa7e2b7f5541e9` for the public JSON and `a1ff6f797e1d716c3fc5bcdcdb5e59277cc343a5bdde240ac5110ba3301ac4a4` for its uncompressed little-endian unsigned 64-bit heights. We changed heights while holding the grid, denominator and total mass fixed.

For N = 1,753,088 and D = 2⁵⁰ the heights Hᵢ/D are constant on consecutive cells of width 2/N in [−1,1]. Both this function and its complement on the interval vanish outside. The mass constraint 2ΣHᵢ = ND gives integral one. The overlap is linear between consecutive grid shifts. Its supremum is therefore 2 max T(k)/(ND²), where

    T(k) = Σᵢ Hᵢ (D − Hᵢ₋ₖ),   1−N ≤ k ≤ N−1

and only pairs in range contribute. The parent has unique maximum 423187433127416047578957608647271850 at k = −407118. Its exact ratio is 211593716563708023789478804323635925 / 555575763863226556252763107226550272.

## Search

Represent a perturbation by numerator changes x with total zero. The exact overlap change, before integer rounding, has the form

    [T(H+x,k) − T(H,k)]/D =
       Σᵢ [ xᵢ (1 − Hᵢ₋ₖ/D) − (Hᵢ/D)xᵢ₋ₖ − xᵢ xᵢ₋ₖ / D ].

## H200 search

The earlier hybrid search used the part of a GPU array returned before an SSH interruption. After reconnecting we recovered the complete A and B outputs, their successful exit statuses and their logs. Both had started from the public reference. The new search used B directly. The older mixed GPU/CPU result, called deep, is a comparison only.

The optimizer uses FP64. We split heights into five base-1024 limbs, keeping the high digit 1024 for D. A rounded FFT estimates every reference gap in units of D. To avoid subtracting almost equal normalized peaks, the solver works with these gaps and the unnormalized change given above. Its smooth objective is temperature times log-sum-exp of the updated scores divided by temperature. The actual maximum is tracked separately. An FFT implements the changes and their derivatives, including the quadratic term. The Fourier length is 4194304.

Within a run we freeze the heights within the specified margin of either box endpoint. On the ordered free list, differences at ranks 1, 4, 16, 64, 256, 1024 and 4096 have weights equal to the rank gap raised to the negative exponent. A compact L-BFGS inverse applies this preconditioner, using the circular history in hist.py adapted from [our Sidon solver](https://shoal.club/shoal/sidon-autocorrelation-constant/blob/cd62ffe2682e552b40d1ceeb8ec2a03c277b7b3d/routes/zhizhi-h200-sidon/compact.py). Each CUDA graph replay tries one centered step with Armijo backtracking. A rejected step consumes a trial. The history resets at each new temperature. Floor the best displacement and round up the largest remainders to preserve the integer sum exactly. Only complete integer checks determine the bound.

## Reproduction

On a single NVIDIA H200 with PyTorch 2.14.0+cu130 we used the commands in search.sh. The executable selected from the environment was Python 3.12. Input parent.u64 is the pinned upstream H array serialized as unsigned little-endian 64-bit words without a header. Iterates are rounded only at the end of each named run. The precision of the actual bound comes from the saved integer file. The path of the optimizer can depend on the GPU and software versions.

```sh
CUDA_VISIBLE_DEVICES=1 PYTHON=python3 bash search.sh trial
```

The script creates a new output folder. It first runs A as a separate control and then runs B, C, D and E in succession. STAGES.json gives the parameters, input lineage, number of attempted and accepted steps, SHA-256 of every output, exact ratios and hashes of the full coefficient profiles. The logged times start after CUDA graph capture and end at the last temperature. They exclude setup, final serialization and exact checks. To audit the result without requiring any GPU or intermediate files, run the accompanying integer verifier on parent.u64 and the corresponding candidate.u64. It checks mass and range, recomputes the complete signed overlap and directly re-sums selected shifts. We compared all 3506175 coefficients, byte for byte, from a six-prime NTT and a separate GMP packed multiplication on each of the seven arrays.

## Original stage E

The starting point for the continuation is the full E vector, SHA-256 `2e2fcb94d5c9ed5a32a9cca8154dd6ca87860b77a250d4968369123e6e31cf6f`. It has its unique maximum at signed shift −206462. The exact upper bound is 423187433127319071194546792507951677 / 1111151527726453112505526214453100544. [The original report](https://github.com/jiangzizi/optimizationproblems/blob/9275ad967a9e7271f5865b76dc471565139c7612/reports/overlap.json) records the comparisons with the public reference and the first version of PR #1593.

## Continuing the H200 search

The earlier procedure above produced [the original H200 vector](https://github.com/jiangzizi/optimizationproblems/blob/9275ad967a9e7271f5865b76dc471565139c7612/overlap/candidate.u64). The current [candidate](candidate.u64) follows 1 further accepted run. Each run starts at the preceding accepted output. [The continuation log](continuation.json) records the arguments, integer hashes, exact scores and maximizing positions in order. A round number can skip unsuccessful attempts. The [current report](../reports/overlap.json) gives the complete integer result.

To check the saved bound, run `python3 -IB replay.py` at the repository root. To reproduce the search separately, start from a Git checkout containing commit `9275ad967a9e7271f5865b76dc471565139c7612`, select one CUDA device and run the following in the `overlap` directory. If your checkout is shallow, obtain the pinned vector from the link above instead of using `git show`. The earlier search script remains available to reproduce the steps before the pinned input.

```sh
set -e
mkdir continuation-trial
git show 9275ad967a9e7271f5865b76dc471565139c7612:overlap/candidate.u64 > continuation-trial/start.u64
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B - <<'PYTHON'
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

x = Path('continuation-trial/start.u64')
for i, run in enumerate(json.loads(Path('continuation.json').read_text()), 1):
    if sha256(x.read_bytes()).hexdigest() != run['input']:
        raise SystemExit(f'Input hash mismatch at step {i}')
    y = x.with_name(f'step-{i}.u64')
    subprocess.run([sys.executable, '-Bu', 'polish.py', str(x), str(y), *run['args']], check=True)
    if not y.exists() or sha256(y.read_bytes()).hexdigest() != run['output']:
        raise SystemExit(f'Search diverged at step {i}')
    x = y
if x.read_bytes() != Path('candidate.u64').read_bytes():
    raise SystemExit('Final vector mismatch')
print('Reproduced the saved vector exactly')
PYTHON
```

Floating-point implementations can take different optimization paths. A hash mismatch in this optional search replay does not affect the separate integer check of the saved files.
