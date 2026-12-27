"""Validate and package one signed-lag raw certificate alongside the exact report."""
from fractions import Fraction
from pathlib import Path
import argparse, hashlib, json, subprocess, sys
import numpy as np
PARENT_DIGEST="74888d1b4b5203ce781261fdf69e24b31867ec970f08a39e7bfa7e2b7f5541e9"
TARGET=Fraction(211593716563708023789478804323635925,555575763863226556252763107226550272)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
if __name__=='__main__':
 parser=argparse.ArgumentParser()
 parser.add_argument('candidate',type=Path)
 parser.add_argument('--parent',type=Path,default=Path('parent.json'))
 parser.add_argument('--engine',type=Path,default=Path('../verify/verify.py'))
 parser.add_argument('--output',type=Path,default=Path('witness.json'))
 args=parser.parse_args()
 if args.parent.is_file():
    assert digest(args.parent)==PARENT_DIGEST
    p=json.loads(args.parent.read_bytes());D=p["D"]
    x=np.asarray(p["H"],dtype='<u8')
 else:
    u=Path('parent.u64')
    assert digest(u)=='a1ff6f797e1d716c3fc5bcdcdb5e59277cc343a5bdde240ac5110ba3301ac4a4'
    D=2**50
    x=np.fromfile(u,'<u8')
 y=np.fromfile(args.candidate,dtype='<u8')
 assert len(y)==len(x)==1753088 and D==2**50 and int(y.max())<=D and sum(map(int,y))*2==D*len(y)
 coeff=args.candidate.with_suffix('.coeff')
 record=json.loads(subprocess.check_output([sys.executable,'-B',str(args.engine),'overlap',str(args.candidate),str(coeff)]))
 score=Fraction(record["exact"])
 assert score<TARGET
 raw=(json.dumps({'N':len(y),'D':D,'H':y.tolist()},separators=(',',':'))+'\n').encode('utf-8')
 args.output.write_bytes(raw)
 record.update(witness_sha256=digest(args.output),parent_sha256=PARENT_DIGEST,prior_exact=str(TARGET),gain_exact=str(TARGET-score),gain_approx=float(TARGET-score),changed_cells=int((x!=y).sum()),max_abs_delta=int(np.abs(x.view('<i8')-y.view('<i8')).max()))
 rep=args.output.with_suffix('.report.json')
 rep.write_text(json.dumps(record,indent=2)+'\n')
 print(rep.read_text())
