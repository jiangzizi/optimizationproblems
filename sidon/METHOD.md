# Searching near the N-R certificate

The only input for the selected run was the decompressed [N-R integer vector](https://github.com/RhudeJJJJ/optimizationproblems/blob/f36ad9e7b2bc5781af3ccc7efc17ed6a7de8b752/AC1-NR/NR.u64le.gz). Its SHA-256 is 3d7f82c4e55cd8cc4dceed884c7d12fc5381550d16fcdb9c326744006d0b7f6d. We modified heights on this grid while preserving total mass. See [the upstream credits](attribution/CREDIT.md). The numerical data and the derived vector are shared under [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). The material under attribution/ describes earlier profiles.

We checked the original certificate with a GMP integer square and a six-prime NTT on the H200 host. The local verification obtained the same digest for every coefficient taken together. When the H200 jump host stopped accepting connections, the final search ran on a local CPU.

Write a for the original heights, H for their mean, d for the signed height change, M for the original peak and * for ordinary linear convolution. We first subtract the original coefficients from M in unsigned integer arithmetic. Floating point is then used for the change

    ((a+d)*(a+d) − M)/H = ((a*a)−M)/H + 2(a/H)*d + (d*d)/H.

A squared hinge penalizes coefficients above a target below the best peak. At each stage we apply the gradient by an FFT correlation and precondition it on the ordered free cells by a sum of pair differences at rank gaps 1, 4, 16, 64, 256, 1024 and 4096. The weights are 0.5 divided by the gap raised to 1.05. The free set here contains exactly the cells whose original height exceeds 10¹¹. Every pair contribution has zero sum. Nonlinear conjugate directions with a restart on a non-descent direction and a piecewise-quadratic line search select trial steps. The trial direction uses linearized coefficient changes and a subset of near-active lags. The scoring pass includes every lag and the quadratic term. On a new floating minimum we round down and distribute the mass deficit to the largest remainders. The saved integer vector is evaluated from scratch.

For approximate rediscovery on a little-endian CPU, run the commands below in this directory. We used Python 3.13.9, NumPy 2.3.5, SciPy 1.16.3 and 64-bit GMP. With the listed schedule the recorded run performed 619 outer passes including stage stopping tests. The command writes trial.bin separately. BLAS and FFT implementations can change the trajectory. From the top level, `python3 -IB replay.py` verifies the exact saved certificate without running a search.

```sh
sh ../verify/square-build.sh
python3 -B exact.py NR.bin
THRESHOLD=1e11 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -Bu plateau.py NR.bin trial.bin 2.4e11:260,1e11:180,4e10:150,1.3e10:100,4e9:80,7e8:50,1e8:30 1.05 0
sh ../verify/build.sh
python3 -IB ../verify/verify.py sidon trial.bin trial.coeff --better-than 119382764004417097653578888478137911740040488/79448668454054743311215228537992585820439889
```

The fixed-mass decrease was about 2.64321 × 10⁻¹¹. A separate run with initial target 6 × 10¹¹, exponent 1.22 and free threshold 2 × 10¹¹ reached a smaller decrease of about 2.12713 × 10⁻¹¹. Shorter multiscale and spectral trials reached decreases of about 5.88 × 10⁻¹² and 1.21 × 10⁻¹³. These are exploratory comparisons with different schedules.
