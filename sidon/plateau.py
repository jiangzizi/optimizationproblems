"""Exact-centered, mass-preserving plateau search using nonlinear conjugate gradients."""
import time, os, sys
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy.fft import rfft, irfft, next_fast_len
from exact import diffs,exact

def run(inp,out,schedule,power,initial):
    base,gap=diffs(inp)
    a=np.fromfile(inp,'<i8')
    S=base['S']
    n=len(a)
    H=S/n
    m=next_fast_len(2*n, real=True)
    ix=np.flatnonzero(a>float(os.environ.get("THRESHOLD","1e10")))
    lower=-a[ix].astype(float)
    def fft(x):return rfft(x,n=m,workers=3)
    def inv(x):return irfft(x,n=m,workers=3)
    f=fft(a/H)
    v=np.zeros(n)
    if initial:
        prev=np.fromfile(os.environ.get("PREV","M.bin"),"<i8")
        v[ix]=np.maximum((a[ix]-prev[ix])*initial,lower)
        v[ix]-=v.sum()/len(ix)
    x=v[ix].copy()
    L=2*n-1
    z=fft(v)
    raw=-gap/H
    cur=raw+inv((2*f+z/H)*z)[:L]
    indices=np.flatnonzero(gap/H<2.e14)
    best=0.
    metric=1/(abs(f)**2+0.01*n)
    def pre(g):
        if power<0:
            v[ix]=g-g.mean()
            u=inv(fft(v)*metric)[:n][ix]
            return u-u.mean()
        u=np.zeros_like(g)
        for k in (1,4,16,64,256,1024,4096):
            d=(g[:-k]-g[k:])*(.5/k**power)
            u[:-k]+=d
            u[k:]-=d
        return u
    def save():
        y=np.floor(x).astype(np.int64)
        count=-int(y.sum())
        if count>0:
            y[np.argpartition(y-x,count-1)[:count]]+=1
        b=a.copy()
        b[ix]+=y
        assert b.min()>=0 and int(y.sum())==0
        b.tofile(out+'.part')
        os.replace(out+'.part',out)
    t0=time.perf_counter()
    attempt=0
    for gap_target,iterations in schedule:
        target=gap_target-best
        p=None
        for _ in range(iterations):
            attempt+=1
            e=np.maximum(cur+target,0.)
            if e.max()<=0: break
            g=2*inv(fft(e)*(f+z/H).conj())[:n][ix]
            u=pre(g)
            ug=g@u
            if ug<=0:break
            if p is None:
                p=-u
            else:
                beta=max(0.,min(ug/old,(ug-g@prevu)/old))
                p=beta*p-u
                if p@g>=0:p=-u
            old=ug;prevu=u
            v[ix]=p
            P=fft(v)
            deriv=2*inv(P*(f+z/H))[:L]
            yy=cur[indices]+target
            dy=deriv[indices]
            t=0.
            for _ in range(16):
                E=yy+t*dy
                mask=E>0
                if not np.any(mask):break
                D=dy[mask]
                change=-(D@E[mask])/(D@D)
                t+=change
                if abs(change)<1.e-9*abs(t):break
            if t<=0: break
            if (x+p*t<lower).any():
                t=min(t,float(np.min((lower-x)[p<0]/p[p<0])))
                if t<=0:break
            x+=t*p
            z+=t*P
            cur=raw+inv((2*f+z/H)*z)[:L]
            pk=cur.max()
            if pk<best:
                save()
                best=pk
            if attempt%10==1:
                print(attempt,'target',target,'gain',-pk*2/S,'best',-best*2/S,'max move',abs(x).max(),'seconds',round(time.perf_counter()-t0,2),flush=True)
    print("attempts",attempt, "best gain", -best*2/S,flush=True)
    if best<0:
        y=exact(out)
        print('strict drop',float(Fraction(base['ratio'])-Fraction(y['ratio'])))
if __name__=='__main__':
    run(sys.argv[1],sys.argv[2],[(float(t),int(k)) for t,k in [s.split(':') for s in sys.argv[3].split(',')]],float(sys.argv[4]),float(sys.argv[5]))
