"""Compare small transforms with direct integer sums and exercise refusals."""
import random
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify import verify, require, ENGINE

rng = random.Random(20261227)
with TemporaryDirectory() as directory:
    f, out = (Path(directory)/name for name in ("x","c"))
    def put(a):
        f.write_bytes(b"".join(x.to_bytes(8,"little") for x in a))
    def reject(fun):
        try:
            fun()
        except (ValueError,subprocess.CalledProcessError):
            return
        raise AssertionError("negative control passed")
    for n in (1,2,3,6,7,8,9,15,16,17,31,32,55,121,1025):
        for mode in ("overlap","sidon"):
            D=2**62
            a=[rng.randrange(D+1) for _ in range(n)]
            if mode=="overlap":
                a=a[:n//2]+[D-x for x in a[:n//2]]+([D//2] if n%2 else [])
                rng.shuffle(a)
                b=[D-x for x in a[::-1]]
            else: b=a
            put(a)
            ref=[0]*(2*n-1)
            for i,x in enumerate(a):
                for j,y in enumerate(b): ref[i+j]+=x*y
            width=16 if max(ref)<2**128 else 24
            verify(mode,f,out,D if mode=="overlap" else None,width)
            require(out.read_bytes()==b"".join(x.to_bytes(width,"little") for x in ref),
                    f"mismatch on {mode}, n={n}")
    put([0,1,3,2])
    report=verify("overlap",f,out,3)
    require(report["index_or_shift"]==2,"unexpected signed shift")
    digest=report["input_sha256"]
    verify("overlap",f,out,3,expected=report["exact"],expected_hash=digest,expect_n=4)
    reject(lambda: verify("overlap",f,out,3,better_than=report["exact"]))
    reject(lambda: verify("overlap",f,out,3,expect_n=5))
    put([3,1,0,2])
    reject(lambda: verify("overlap",f,out,3,expected_hash=digest))
    reject(lambda: verify("overlap",f,out,3,expected="0"))
    put([1,1,2])
    reject(lambda: verify("overlap",f,out,4))
    put([0,0,0])
    reject(lambda: verify("sidon",f,out))
    f.write_bytes(b"x")
    reject(lambda: verify("sidon",f,out))
    put([2**64-1]*7)
    require(subprocess.run([str(ENGINE),str(f),str(out),"0","16"],
                           capture_output=True).returncode != 0,"overflow accepted")
    verify("sidon",f,out,width=24)
    print("OK: 30 direct comparisons, signed peak, 8 negative controls, wide fallback")
