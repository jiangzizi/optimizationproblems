# Offline certificate audit

This standalone checker requires Python 3.9+ with its standard library and a C++17 compiler supporting unsigned 128-bit integers on a little-endian host. No GPU, package install, network access, or optimizer code is needed. The checker uses integer arithmetic for all coefficient and fraction comparisons. It reads headerless, unsigned, little-endian 64-bit heights and accepts 1 through 4,194,304 cells.

## Build and test

Run these commands in the directory containing this README. On macOS the script uses Apple Clang without OpenMP. On Linux it uses G++ with six OpenMP threads. Use `OPENMP=0 sh build.sh` for a serial Linux build. The compiler may be selected with `CXX`.

```sh
sh build.sh
python3 -IB test.py
```

The expected final line is `OK: 30 direct comparisons, signed peak, 8 negative controls, wide fallback`. Tests cover both convolution definitions, lengths across powers of two, agreement of every coefficient with direct multiplication, signed lag orientation, digest and fraction errors, a non-improving tie, invalid lengths and mass, and refusal to truncate large products.

## Reproduce the reference scores

These commands assume the raw reference files are present in the sibling directories. Adjust the paths if necessary. Allow about 500 MB of RAM and 150 MB of free disk space for an individual check at these sizes. Use a scratch path for the output coefficient file. A successful run atomically replaces it, and a failed check exits with nonzero status.

```sh
tmp=$(mktemp -d)
sid=119382764004417097653578888478137911740040488/79448668454054743311215228537992585820439889
ov=211593716563708023789478804323635925/555575763863226556252763107226550272

python3 -IB verify.py sidon ../sidon/NR.bin "$tmp/sid-base.coeff" \
  --expect-n 989586 --expect "$sid" \
  --sha256 3d7f82c4e55cd8cc4dceed884c7d12fc5381550d16fcdb9c326744006d0b7f6d

python3 -IB verify.py overlap ../overlap/parent.u64 "$tmp/ov-base.coeff" \
  --denominator 1125899906842624 --expect-n 1753088 --expect "$ov" \
  --sha256 a1ff6f797e1d716c3fc5bcdcdb5e59277cc343a5bdde240ac5110ba3301ac4a4
```

The Sidon reference is Gebendorfer's [AC1-NR](https://github.com/RhudeJJJJ/optimizationproblems/tree/f36ad9e7b2bc5781af3ccc7efc17ed6a7de8b752/AC1-NR) after gzip decompression. The overlap reference is [Bal2026g](https://github.com/BalAlperen/erdos36-1b-ub-1753088/tree/d2d73fb2a8cee98b65b96e3a1fd0de3e83b885bb) converted to the raw format. Input hashes above refer to the raw arrays. The first reference has its unique peak at coefficient 349935, the second at signed shift −407118. Both baselines are pinned for an exact comparison. Establishing current priority requires a separate literature search.

## Check a candidate

Set `SIDON_FILE` and `OVERLAP_FILE` to the new raw arrays. Run the corresponding command with the variables defined above. The final argument enforces a strict decrease using exact rational arithmetic. Add `--expect` and `--sha256` to check a specific fraction and input file. The overlap denominator defaults to 2⁵⁰ and can be set with `--denominator`.

```sh
python3 -IB verify.py sidon "$SIDON_FILE" "$tmp/sid-new.coeff" --better-than "$sid"
python3 -IB verify.py overlap "$OVERLAP_FILE" "$tmp/ov-new.coeff" --better-than "$ov"
```

The JSON output reports the peak, its first position, tie count, runner-up and gap, exact fraction, decimal upper bound rounded toward positive infinity to 42 places, and SHA-256 of both input and output. The coefficients file contains exactly 2N−1 unsigned little-endian integers without a header. Each slot occupies 16 bytes by default. If the peak exceeds that width the checker refuses and the command should be rerun with `--bytes 24`. Compare hashes only for matching slot widths.

## Exactness

For Sidon, the coefficient array is the ordinary polynomial square of the height vector. Its maximum M gives 2NM/S² for S the sum of heights. For overlap the second polynomial is the reversed array of D−aᵢ, with 0 ≤ aᵢ ≤ D and 2S = ND. The slot k+N−1 stores T(k) = Σᵢ aᵢ (D−aᵢ₋ₖ) over indices in range. Its maximum M gives 2M/(ND²). Both continuous step-function profiles linearly interpolate consecutive knot values, so these finite maxima suffice.

The C++ engine pads to a power of two of length at least 2N−1. At runtime it checks all six distinct primes by trial division and verifies that each chosen root has the full required order. It computes the products modulo each prime by a decimation-in-frequency transform and its inverse. Both zero padding and the coefficient sum are checked modulo each prime. Every coefficient is less than N·2¹²⁸. The engine checks that the product of the primes covers this range and reconstructs coefficients by mixed-radix CRT using three unsigned 64-bit limbs. The Python layer checks total mass again over the integers and re-sums the peak, its neighbors, the runner-up and both endpoints directly from the input.
