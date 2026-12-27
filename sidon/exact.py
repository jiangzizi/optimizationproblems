import hashlib,json,subprocess,sys
from pathlib import Path
from decimal import Decimal, getcontext, ROUND_CEILING
from fractions import Fraction
import numpy as np
getcontext().prec=60

def sha(file):
    return hashlib.sha256(Path(file).read_bytes()).hexdigest()

def exact(path,D=0):
    path=str(path)
    coeff=path+'.coeff'
    n,S,M,k,ties,gap=map(int,subprocess.check_output(['./square',path,coeff,str(D)],text=True).split())
    value=Fraction(2*M,n*D*D) if D else Fraction(2*n*M,S*S)
    dec=Decimal(value.numerator)/value.denominator
    data=dict(n=n,D=D,S=S,M=M,k=k,ties=ties,gap=gap,ratio=str(value),decimal=str(dec),
              upper=str(dec.quantize(Decimal('1e-26'), rounding=ROUND_CEILING)),sha256=sha(path),coeffsha=sha(coeff))
    Path(path+'.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps(data),flush=True)
    return data

def diffs(path,D=0):
    p=Path(str(path)+'.json')
    a=json.loads(p.read_text()) if p.exists() else exact(path,D)
    assert a['sha256']==sha(path) and a['coeffsha']==sha(str(path)+'.coeff') and a['D']==D
    hi,lo=divmod(a['M'],1<<64)
    x,y=np.fromfile(str(path)+'.coeff','<u8').reshape(-1,2).T
    # Unsigned 128-bit subtraction first, then round exact differences to FP64.
    delta=(np.uint64(hi)-y-(x>lo)).astype(float)*2.**64+(np.uint64(lo)-x).astype(float)
    assert delta.min()==0 and np.sum(delta==0)==a['ties']
    return a,delta
if __name__=='__main__':
    d=int(sys.argv[2]) if len(sys.argv)>2 else 0
    a=exact(sys.argv[1],d)
    _,gap=diffs(sys.argv[1],d)
    x=np.fromfile(sys.argv[1],'<u8')
    print('quantiles',np.quantile(x,[0,.01,.1,.25,.5,.95,.99,.999,1]),'zero',sum(x==0))
    print('smallest gaps',np.sort(gap)[:12])
    print('near peak',[(p,int(np.sum(gap<a['M']*10.**-p))) for p in range(8,24)])
