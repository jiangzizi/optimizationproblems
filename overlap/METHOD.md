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

The numerical search works on this change and the gaps of each parent coefficient below its maximum. This avoids directly subtracting almost equal normalized floating-point peaks. We apply the derivative and transpose by FFT, and precondition the search on the ordered free indices by weighted sums of pairwise differences. The integer projection floors a proposed change and rounds up the largest remainders to preserve mass. Only the exact integer audit decides whether to accept a certificate.

First, a CUDA-graph L-BFGS implementation on one H200 minimized a sequence of smooth log-sum-exp objectives. The recurrence in hist.py is adapted from [our Sidon solver](https://shoal.club/shoal/sidon-autocorrelation-constant/blob/cd62ffe2682e552b40d1ceeb8ec2a03c277b7b3d/routes/zhizhi-h200-sidon/compact.py). The parent and proposals were screened with a five-limb floating FFT. SSH disconnected during the transfer of the first optimized vector. The recovered 685,440 numerator differences are stored in prefix.delta.i32.gz as gzipped signed little-endian 32-bit integers. The raw prefix of unsigned 64-bit heights has SHA-256 `14517504736ba38313c360c6c82dafbc4e44de31cd08ea1e7dee88df82f4f094`. This incomplete prefix is initialization data only.

Then hybrid.py took one fifth of this prefix displacement, zero-padded the tail and recentered it on free coordinates. Starting with parent gaps from the six-prime NTT, it minimized squared hinge losses through preconditioned conjugate directions and a piecewise-quadratic line search. The full floating overlap change includes the quadratic residual. The selected integer candidates are rechecked over all 3,506,175 shifts. The reference, the GPU initialization and the final numerical search are separable from the exact certificate.

## Reproduction

For offline replication start with the packaged parent.u64. If that file is absent, prepare.py can also convert an existing upstream JSON or download only that pinned file. The search uses NumPy 2.3.5 and SciPy 1.16.3 on CPU. For the optional CUDA stage we used PyTorch 2.14.0+cu130 on H200. Commands run from this directory with the integer verifier in ../verify. Floating search trajectories may vary. Use the saved unsigned heights for reproducible exact results.

```sh
sh ../verify/build.sh
python3 prepare.py
python3 ../verify/verify.py overlap parent.u64 ../verify/parent.coeff --expect 211593716563708023789478804323635925/555575763863226556252763107226550272
python3 recover.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -Bu hybrid.py ../verify/parent.coeff
python3 emit.py hybrid.u64 --output hybrid.json
```

The optional GPU stage that produced the initialization uses one visible GPU with `python3 -Bu polish.py parent.u64 gpu.u64`. Its split FFT is a screening tool only. The saved prefix allows the subsequent stages to run without the H200.

Finally, deep.py restarts from the first CPU certificate, recomputes the exact input gaps from hybrid.coeff, adjusts the Laplacian exponent from 1.5 to 1.35 and uses smaller targets. On the recorded run the first CPU stage used 196 updates. The second used 300 before the remaining hinge thresholds were satisfied. The seed after the first CPU stage has SHA-256 `1d954108c916585c9e98f6602f0f60b71aa7ef3c2a8666941d544cbeb71398cf` as a raw array. The second stage assumes the same input peak. A different numerical stack can change the optimizer path. To check the final claim, use the packaged final array directly.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -Bu deep.py hybrid.coeff
python3 emit.py deep.u64 --output deep.json
python3 ../verify/verify.py overlap deep.u64 deep.coeff --expect 211593716563707344266431526505389299/555575763863226556252763107226550272 --better-than 211593716563708023789478804323635925/555575763863226556252763107226550272
```

The final unsigned array deep.u64 (candidate.u64 in the verification package) has SHA-256 `3c800bf21d1d418d07dd2e59c126affd4d5009cc8f3c8c142f1b7514fc8e5816`. Its unique maximum T(+665922) is 423187433127414688532863053010778598. Its upper bound is 0.380854836237597599355391788914831583201044 rounded upward, a decrease of about 1.223097 × 10⁻¹⁵ from Bal2026g. We claim only a strict improvement over the identified public witness. No independent review or proof of optimality is implied.
