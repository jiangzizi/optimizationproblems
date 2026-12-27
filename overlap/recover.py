"""Reconstruct the saved GPU prefix from compact differences."""
import gzip
from hashlib import sha256
import numpy as np
from pathlib import Path
a=np.fromfile('parent.u64','<i8')
p=Path('prefix.delta.i32.gz').read_bytes()
assert sha256(p).hexdigest()=='78ac497abe9ccc30f98d753b52535be2d152f6e969a1d7299068f1577895b0b3'
d=np.frombuffer(gzip.decompress(p),'<i4')
assert len(d)==685440
raw=(a[:len(d)]+d).astype('<i8').tobytes()
assert sha256(raw).hexdigest()=='14517504736ba38313c360c6c82dafbc4e44de31cd08ea1e7dee88df82f4f094'
Path('a.u64.partial').write_bytes(raw)
