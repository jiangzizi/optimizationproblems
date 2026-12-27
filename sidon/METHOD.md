# GPU refinement on 989,586 cells

The fixed input is Jonas J. Gebendorfer's [N-R](https://github.com/RhudeJJJJ/optimizationproblems/tree/f36ad9e7b2bc5781af3ccc7efc17ed6a7de8b752/AC1-NR), uncompressed SHA-256 `3d7f82c4e55cd8cc4dceed884c7d12fc5381550d16fcdb9c326744006d0b7f6d`. We reoptimized the heights on that grid with the same integer sum, 8913398255101964381833. [Upstream attribution](attribution/CREDIT.md) and [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/) apply to the numerical data. The [first version of PR #1592](https://github.com/jiangzizi/optimizationproblems/tree/de603c8e2a4d09ff657d2445ae69b1ddcbc25816/sidon) serves as a comparison. The run below restarts from N-R.

## Scoring small changes

For an input vector a, write H for its mean, S for its sum and M for the peak of the linear convolution a∗a. First form every gap M−(a∗a)ₖ as an integer. For a displacement x, let s = Σ xᵢ and d = s/S. The solver evaluates the normalized coefficient change in units of H,

    [ (2 a∗x + x∗x)ₖ/H − gapₖ/H − M(2+d)s/(H S) ] / (1+d)².

This follows by rescaling a+x by 1/(1+d) to preserve the original mass. An FFT of length 2,097,152 computes the changes and correlations in double precision. The solver penalizes squared positive excess above a sequence of targets. The peak itself determines the best floating iterate. Projection enforces nonnegative heights. A compact L-BFGS recurrence adapted from [the earlier Sidon search](https://shoal.club/shoal/sidon-autocorrelation-constant/blob/cd62ffe2682e552b40d1ceeb8ec2a03c277b7b3d/routes/zhizhi-h200-sidon/compact.py) uses pair differences at rank gaps 1, 4, 16, 64, 256 and 1024 on the ordered free cells with weights 0.5 divided by the gap raised to the stated exponent. One CUDA graph replay is one trial, including rejected steps.

At an improving stage boundary the solver rescales the displacement, floors it and distributes the mass discrepancy by fractional part. It atomically replaces the saved vector. Each new run uses the rounded output of the preceding run and freshly computed integer gaps. The final bound uses only the saved integers.

## Replay

Use Python 3.12, NumPy and PyTorch 2.14.0+cu130 on one visible NVIDIA H200, plus the GMP runtime and a C++17 compiler. From this directory run

```sh
sh ../verify/square-build.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 bash search.sh trial
```

The script uses a new output directory and writes each stage's log and integer file. The input hash, output hash, exact peak and trial counts can be checked against the included D, E and F logs. Stage D restarts from N-R. E restarts from D. F restarts from E. Timings in those logs exclude initialization, graph capture and the final exact checks. The CUDA path can vary with numerical libraries. Verify the archived candidate directly with the top-level replay script.

## Continuing the H200 search

The earlier procedure above produced [the original H200 vector](https://github.com/jiangzizi/optimizationproblems/blob/9275ad967a9e7271f5865b76dc471565139c7612/sidon/candidate.u64). The current [candidate](candidate.u64) follows 10 further accepted runs. Each run starts at the preceding accepted output. [The continuation log](continuation.json) records the arguments, integer hashes, exact scores and maximizing positions in order. A round number can skip unsuccessful attempts. The [current report](../reports/sidon.json) gives the complete integer result.

To check the saved bound, run `python3 -IB replay.py` at the repository root. To reproduce the search separately, start from a Git checkout containing commit `9275ad967a9e7271f5865b76dc471565139c7612`, select one CUDA device and run the following in the `sidon` directory. If your checkout is shallow, obtain the pinned vector from the link above instead of using `git show`. The earlier search script remains available to reproduce the steps before the pinned input.

```sh
set -e
mkdir continuation-trial
git show 9275ad967a9e7271f5865b76dc471565139c7612:sidon/candidate.u64 > continuation-trial/start.u64
sh ../verify/square-build.sh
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
    subprocess.run([sys.executable, '-Bu', 'optimize.py', str(x), str(y), *run['args']], check=True)
    if not y.exists() or sha256(y.read_bytes()).hexdigest() != run['output']:
        raise SystemExit(f'Search diverged at step {i}')
    x = y
if x.read_bytes() != Path('candidate.u64').read_bytes():
    raise SystemExit('Final vector mismatch')
print('Reproduced the saved vector exactly')
PYTHON
```

Floating-point implementations can take different optimization paths. A hash mismatch in this optional search replay does not affect the separate integer check of the saved files.
