#!/usr/bin/env python3
"""Run the standalone six-prime NTT and audit unpadded coefficients and peaks."""
import argparse
from array import array
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ENGINE = Path(__file__).resolve().with_name("ntt")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def ceiling(x, digits=42):
    q, r = divmod(-(-x.numerator * 10**digits // x.denominator), 10**digits)
    return str(q) + "." + str(r).zfill(digits)


def direct(v, D, i):
    """i is the zero-based index in the unpadded coefficient file."""
    n = len(v)
    if D:
        k = i - (n-1)
        return sum(v[j]*(D-v[j-k]) for j in range(max(k, 0), min(n, n+k)))
    return sum(v[j]*v[i-j] for j in range(max(0, i+1-n), min(n, i+1)))


def verify(mode, path, out, denominator=None, width=16, expected=None, expected_hash=None,
           better_than=None, expect_n=None):
    require(mode in ("sidon", "overlap"), "unknown mode")
    require(width in (16, 24), "unsupported coefficient width")
    D = (2**50 if denominator is None else denominator) if mode == "overlap" else 0
    if mode == "sidon":
        require(denominator is None, "Sidon has no fixed denominator")
    else:
        require(0 < D < 2**64, "denominator out of range")
    require(0 < path.stat().st_size <= (1<<25), "invalid length")
    require(path.resolve() != out.resolve() and not out.is_symlink(), "invalid output")
    raw = path.read_bytes()
    require(len(raw)%8 == 0, "truncated input")
    source_sha = hashlib.sha256(raw).hexdigest()
    if expected_hash is not None:
        require(source_sha == expected_hash, "input hash mismatch")
    v = array('Q')
    require(v.itemsize == 8, "requires 64-bit unsigned long long")
    v.frombytes(raw)
    if sys.byteorder == "big":
        v.byteswap()
    n, s = len(v), sum(v)
    if expect_n is not None:
        require(n == expect_n, "wrong number of cells")
    require(s > 0, "zero mass")
    if D:
        require(2*s == n*D and max(v) <= D, "invalid height or total")
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        coeff = Path(tmp)/"product"
        # Run against a snapshot so hashes, mass, direct sums and NTT refer to
        # the same bytes even if a live optimizer replaces its input path.
        snap = Path(tmp)/"input.u64"
        snap.write_bytes(raw)
        subprocess.run([str(ENGINE), str(snap), str(coeff), str(D), str(width)],
                       check=True, stdout=subprocess.PIPE)
        data = coeff.read_bytes()
        require(len(data) == (2*n-1)*width, "bad coefficient file size")
        profile = [int.from_bytes(data[j:j+width],"little") for j in range(0,len(data),width)]
        require(sum(profile) == s*s, "linear convolution mass mismatch")
        peak = max(profile)
        pos = profile.index(peak)
        ties = profile.count(peak)
        at = {0, len(profile)-1, pos, max(0,pos-1), min(len(profile)-1,pos+1)}
        if n > 1:
            profile[pos] = -1
            second = max(profile)
            alternate = profile.index(second)
            profile[pos] = peak
            at.add(alternate)
        else:
            second = alternate = None
        if n <= 32:
            at.update(range(len(profile)))
        for j in sorted(at):
            require(direct(v, D, j) == profile[j], f"direct sum failed at {j}")
        ratio = Fraction(2*peak, n*D*D) if D else Fraction(2*n*peak, s*s)
        if expected is not None:
            require(ratio == Fraction(expected), "exact quotient mismatch")
        offset = n-1 if D else 0
        summary = {
            "mode":mode, "n":n, "denominator":D or None, "sum":s,
            "input_sha256":source_sha, "coeff_count":len(profile),
            "coeff_bytes":width, "coeff_sha256":hashlib.sha256(data).hexdigest(),
            "peak":peak, "index_or_shift":pos-offset, "ties":ties,
            "runner_up":second, "runner_up_index_or_shift":None if n==1 else alternate-offset,
            "gap":None if n==1 else peak-second, "direct_indices_or_shifts":[j-offset for j in sorted(at)],
            "exact":str(ratio), "upper_ceil_42":ceiling(ratio)
        }
        if better_than is not None:
            baseline = Fraction(better_than)
            require(ratio < baseline, "does not strictly improve the reference")
            summary["reference"] = str(baseline)
            summary["decrease"] = str(baseline-ratio)
        coeff.replace(out)
        return summary


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode", choices=["sidon","overlap"])
    ap.add_argument("path", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--bytes", type=int, choices=[16,24],default=16)
    ap.add_argument("--denominator", type=int)
    ap.add_argument("--expect", help="Require this exact fraction")
    ap.add_argument("--sha256",help="Require this SHA-256 of the raw little-endian heights")
    ap.add_argument("--better-than",help="Require a strict improvement over this exact fraction")
    ap.add_argument("--expect-n",type=int,help="Require this number of cells")
    a=ap.parse_args()
    print(json.dumps(verify(a.mode, a.path, a.output, a.denominator, a.bytes, a.expect, a.sha256,
                            a.better_than, a.expect_n),
                     indent=2))
