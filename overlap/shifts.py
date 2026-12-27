"""GPU screening only. Every proposed certificate still needs an exact NTT."""
from pathlib import Path
import torch as t
import numpy as np
N=1753088;D=1<<50;REFERENCE=423187433127416047578957608647271850
def estimate(x):
    n=len(x)
    length=1 << (2*n-1).bit_length()
    def limbs(a):
        return t.stack([(a>>(10*i)) & (1023 if i!=4 else 2047) for i in range(5)]).double()
    fx=t.fft.rfft(limbs(x), n=length); fy=t.fft.rfft(limbs(D-x),n=length).conj()
    digits=[]; carry=0
    worst=0
    for k in range(9):
        prod=sum(fx[i]*fy[k-i] for i in range(max(0,k-4),min(k+1,5)))
        c=t.fft.irfft(prod,n=length)
        rounded=c.round()
        worst=max(worst,float((c-rounded).abs().max()))
        a=rounded.long()+carry; digits.append(a & 1023); carry=a >> 10
    print("max limb residual",worst)
    assert worst < .15
    high=carry * 1024**3 + (digits[8]<<20)+(digits[7]<<10)+digits[6]
    low=sum(digits[k]<<(10*k) for k in range(6))
    top=int(high.max())
    top_lo=int(t.where(high==top,low,0).max())
    raw=top*(1<<60)+top_lo
    gap=(top-high).double()*1024+(top_lo-low).double()/D
    pos=int(gap.argmin())
    print("raw",raw,"relative gain",(REFERENCE-raw)*2/(n*D*D),"k",pos-length if pos>=n else pos)
    print("top lags", [(int(j) if j<n else int(j)-length, float(gap[j])) for j in gap.topk(12,largest=False).indices])
    print("counts below 10**[0:12] D", [int((gap<=10**k).sum()) for k in range(13)])
    return gap,raw

if __name__=="__main__":
    import sys
    a=t.from_numpy(np.fromfile(sys.argv[1],'<i8')).to('cuda')
    gap,raw=estimate(a)
    gap.cpu().numpy().tofile(sys.argv[1]+'.gap')
