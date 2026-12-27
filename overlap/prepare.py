"""Extract the pinned public witness for the search, retaining its license and attribution."""
from pathlib import Path
import sys,hashlib,json
from array import array
from urllib.request import urlopen
src="https://raw.githubusercontent.com/BalAlperen/erdos36-1b-ub-1753088/d2d73fb2a8cee98b65b96e3a1fd0de3e83b885bb/witness_1753088.json"
p=Path('parent.json')
u=Path('parent.u64')
if u.exists():
    if hashlib.sha256(u.read_bytes()).hexdigest()!='a1ff6f797e1d716c3fc5bcdcdb5e59277cc343a5bdde240ac5110ba3301ac4a4':
        raise ValueError('wrong parent.u64')
    print('Using verified local parent.u64')
    sys.exit(0)
if not p.exists():
    with urlopen(src,timeout=90) as r: p.write_bytes(r.read())
raw=p.read_bytes()
assert hashlib.sha256(raw).hexdigest()=='74888d1b4b5203ce781261fdf69e24b31867ec970f08a39e7bfa7e2b7f5541e9'
d=json.loads(raw)
assert len(d['H'])==d['N']==1753088 and d['D']==2**50
assert all(type(x) is int and 0<=x<=d['D'] for x in d['H'])
assert 2*sum(d['H'])==d['N']*d['D']
v=array('Q',d['H'])
if sys.byteorder=='big':v.byteswap()
Path('parent.u64').write_bytes(v.tobytes())
