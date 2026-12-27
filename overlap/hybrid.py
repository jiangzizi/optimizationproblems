"""Single CPU fallback, optimizing changes of all 2N-1 lags against the exact parent profile."""
from scipy.fft import rfft, irfft, next_fast_len
import time, sys, json, os
import numpy as np
from pathlib import Path
from hashlib import sha256
h=np.fromfile('parent.u64','<i8'); n=len(h); D=1<<50
parent=423187433127416047578957608647271850
base=np.fromfile(sys.argv[1],'<u8').reshape(-1,2)
length=next_fast_len(2*n,real=True)
gap=np.full(length,1e24)
idx=np.arange(1-n,n)
gap[idx]=((parent>>64)-base[:,1]).astype(float)*16384+((parent%(1<<64))/D-base[:,0]/D)
assert gap.min()==0 and gap.argmin()==length-407118
active=np.where(gap<4e7)[0]
print('length',length,'active',active.size)
fx=rfft(h.astype(float)/D,length,workers=2);fy=rfft(1-h.astype(float)/D,length,workers=2)
ix=np.flatnonzero((h>10**9)&(h<D-10**9))
def pre(g):
 z=np.zeros_like(g)
 for d in (1,4,16,64,256,1024):
  c=(g[:-d]-g[d:])*(1/d**1.5); z[:-d]+=c;z[d:]-=c
 return z
def apply(d):
 a=np.zeros(n);a[ix]=d
 F=rfft(a,length,workers=2)
 y=irfft(F*fy.conj()-fx*F.conj(),length,workers=2)
 return y, F
def grad(e,F):
 W=rfft(e,length,workers=2)
 return irfft(W*(fy-F/D)-W.conj()*(fx+F/D),length,workers=2)[:n][ix]
def save(dx):
 y=np.floor(dx); count=-int(y.sum())
 assert 0<=count<=len(y)
 if count:y[np.argpartition(dx-y,-count)[-count:]]+=1
 b=h.copy();b[ix]+=y.astype('<i8')
 assert b.min()>=0 and b.max()<=D and int(y.sum())==0
 b.tofile('hybrid.partial')
 os.replace('hybrid.partial','hybrid.u64')
start=time.time()
x=np.zeros(len(ix));best=0;g0=None
prefix=np.fromfile('a.u64.partial','<i8')
assert len(prefix)==685440
initial=np.zeros(n)
initial[:len(prefix)]=prefix-h[:len(prefix)]
x=initial[ix]*0.2
x-=x.mean()
cur,z=apply(x)
cur-=gap+irfft(z*z.conj(),length,workers=2)/D
print('warm-start shift',cur.max())
for target,steps in [(1.85e6,88),(1.3e6,60),(1.1e6,48),(9e5,24),(7.5e5,12)]:
 p=None
 for i in range(steps):
  q=np.maximum(cur+target,0)
  g=grad(q,z); u=pre(g)
  new=(g*u).sum()
  if new==0:break
  if p is None: p=-u
  else: p=-u+p*(new/old)
  old=new
  slope=(p*g).sum()
  if slope>=0: p=-u
  v,F=apply(p);v-=irfft(F*z.conj()+F.conj()*z,length,workers=2)/D
  qa=q[active];va=v[active];ca=cur[active];delta=ca+target
  step=-(qa*va).sum()/(va[qa>0]**2).sum()
  for j in range(10):
   local=delta+step*va
   direction=va[local>0]
   if len(direction)==0: break
   correction=(local[local>0]*direction).sum()/(direction**2).sum()
   step-=correction
   if abs(correction)<1e-8*step:break
  if step<=0: break
  x+=p*step;z+=F*step
  cur+=step*v-step*step*irfft(F*F.conj(),length,workers=2)/D
  m=cur.max()
  print(i,'target',target,'peak',m,'elapsed',time.time()-start)
  if m<best:best=m;win=x.copy()
 if best<0:save(win)
