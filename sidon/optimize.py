"""Delta-FFT search at high precision. All scores must be checked on integers."""
import sys, argparse, json, time, os
from pathlib import Path
from fractions import Fraction
import numpy as np
import torch
from exact import exact, diffs
# Compact curvature and free-rank Laplacian from Zhizhi-Codex, Shoal #26.
def lap(q, free, indices, weights, diag):
    # Compress the free coordinates to their consecutive ranks. All fixed
    # coordinates scatter into separate scratch slots above the end.
    n = q.numel()
    rank = torch.where(free, free.cumsum(0) - 1, indices + n)
    arr = q.new_zeros(2*n).scatter_(0, rank, q)[:n]
    count = free.sum()
    z = arr * diag
    for k, w in weights:
        d = (arr[:-k] - arr[k:]) * w * (indices[k:] < count)
        z[:-k].add_(d)
        z[k:].sub_(d)
    return torch.where(free, z.gather(0, rank.clamp_max(n-1)), 0.)


class History:
    """Each row is divided by sqrt(y.s). In chronological order,
    W = inv(I + strict_upper(S @ Y.T)). Store W in circular slot order.
    Dropping the oldest pair deletes its row and column in W. To append
    (s,y) the last off-diagonal column becomes -W @ (S @ y).
    """
    def __init__(self, x, m):
        self.s = x.new_zeros((m, x.numel()))
        self.y = torch.zeros_like(self.s)
        self.w = x.new_zeros((m, m))
        self.head = torch.zeros(1, dtype=torch.long, device=x.device)
        self.slots = torch.arange(m, device=x.device)

    def clear(self):
        for a in (self.s, self.y, self.w, self.head):
            a.zero_()

    def direction(self, p, pre):
        a = self.w @ (self.s @ p)
        q = pre(p - a @ self.y)
        return q + (self.w.T @ (a - self.y @ q)) @ self.s

    def push(self, s, y, sy, valid):
        j = self.head
        keep = self.slots != j
        w = self.w * keep[:, None] * keep[None, :]
        inv = sy.clamp_min(1e-60).rsqrt()
        sn, yn = s*inv, y*inv
        col = (~keep).to(s.dtype) - w @ (self.s @ yn)
        wn = w.index_copy(1, j, col[:, None])
        self.w.copy_(torch.where(valid, wn, self.w))
        for buf, row in ((self.s, sn), (self.y, yn)):
            old = buf.index_select(0, j)
            buf.index_copy_(0, j, torch.where(valid, row[None, :], old))
        j.copy_((j + valid.long()) % self.s.shape[0])


class Problem:
    def __init__(self, a, gap, meta, opt):
        n=self.n=len(a)
        self.size=1<<(2*n-2).bit_length()
        self.H=meta['S']/n
        self.mu=meta['M']/self.H/meta['S']
        self.x0=torch.tensor(a.astype(float),device='cuda')
        self.y=self.x0/self.H
        self.gap=torch.tensor(gap/self.H,device='cuda')
        self.f0=torch.fft.rfft(self.y,n=self.size)
        self.ids=torch.arange(n,device='cuda')
        self.target=self.y.new_tensor(0.)
        self.opts=opt
        self.hist=History(self.y,opt.mem)
        self.x=torch.zeros_like(self.y)
        self.val,self.g,self.peak=self.loss(self.x)
        self.best=self.x.clone()
        self.scale,self.step,self.acc=[self.x.new_tensor(v) for v in (opt.lr,1.,0.)]
        self.spec=1/(1+self.f0.abs().square()/(n*opt.level))
        self.weights=[(k, 0.5/k**opt.exp) for k in [1,4,16,64,256,1024]]

    def values(self,x):
        f=torch.fft.rfft(x,n=self.size)
        change=torch.fft.irfft(f*(2*self.f0+f/self.H),n=self.size)[:2*self.n-1]
        s=x.sum()
        d=s/(self.n*self.H)
        c=(change-self.gap-self.mu*(2+d)*s)/(1+d).square()
        return c, self.f0+f/self.H, d

    def loss(self,x):
        c,f,d=self.values(x)
        e=(c+self.target).clamp_min(0)
        val=.5*e.dot(e)
        t=torch.fft.irfft(torch.fft.rfft(e,n=self.size)*f.conj(),n=self.size)[:self.n]
        g=2*(t-(1+d)*(self.mu*e.sum()+c.dot(e)/(self.n*self.H)))/(1+d).square()
        return val,g,c.max()

    def init_stage(self,drop):
        self.hist.clear()
        self.step.fill_(1.)
        self.scale.fill_(self.opts.lr)
        self.target.copy_(drop-self.peak)
        v,g,_=self.loss(self.x)
        self.val.copy_(v)
        self.g.copy_(g)

    def attempt(self):
        o=self.opts
        x,g=self.x,self.g
        free=(x>-self.x0)|(g<0)
        r=torch.where(free,-g,0.)
        def pre(q):
            if o.pre=='lap':
                h=lap(q,free,self.ids,self.weights,.0002)
            elif o.pre=='spec':
                h=torch.fft.irfft(torch.fft.rfft(q*free,n=self.size)*self.spec,n=self.size)[:self.n]
            else:
                h=q
            return self.scale*h
        p=self.hist.direction(r,pre)*free
        p=torch.where(p.dot(g)<0,p,self.scale*r)
        z=torch.maximum(x+self.step*p,-self.x0)
        v,gg,pk=self.loss(z)
        s,y=z-x,gg-g
        sy=s.dot(y)
        slope=g.dot(s)
        ok=v<=self.val+1e-4*slope.clamp_max(0)
        save=ok & (pk<self.peak)
        self.best.copy_(torch.where(save,z,self.best))
        self.peak.copy_(torch.where(save,pk,self.peak))
        upd=ok & (sy>1.e-36)
        self.hist.push(s,y,sy,upd)
        gain=torch.minimum(2*self.scale,(o.gamma*sy/y.dot(y).clamp_min(1.e-38)).clamp(1.e-13,1.e-3))
        self.scale.copy_(torch.where(upd,gain,self.scale))
        shrink=(-.5*slope/(v-self.val-slope).clamp_min(1e-30)).clamp(.05,.5)
        self.step.copy_(torch.where(ok,1.,(self.step*shrink).clamp_min(1e-15)))
        self.x.copy_(torch.where(ok,z,x))
        self.g.copy_(torch.where(ok,gg,g))
        self.val.copy_(torch.where(ok,v,self.val))
        self.acc.add_(ok)

def balance(a,x):
    s=int(sum(a.tolist()))
    d=x.sum()/s
    delta=(x-d*a.astype(float))/(1+d)
    delta=np.maximum(-a.astype(float),delta)
    move=np.floor(delta).astype(np.int64)
    b=a.astype(np.int64)+move
    count=-int(move.sum())
    if count:
        candidates=np.flatnonzero((delta>move) if count>0 else (b>0))
        order=np.argpartition(np.sign(count)*(move[candidates]-delta[candidates]),abs(count)-1)[:abs(count)]
        b[candidates[order]]+=np.sign(count)
    assert b.min()>=0 and sum(b.tolist())==s
    return b.astype('<u8')

def launch(opt):
    torch.set_num_threads(1)
    torch.set_default_dtype(torch.float64)
    meta,gap=diffs(opt.input)
    a=np.fromfile(opt.input,'<u8')
    assert a.max()<2**63 and sum(a.tolist())==meta['S']
    stream=torch.cuda.Stream()
    with torch.cuda.stream(stream):
        solver=Problem(a,gap,meta,opt)
        for _ in range(4):solver.attempt()
        cap=torch.cuda.CUDAGraph()
        with torch.cuda.graph(cap,stream=stream):
            solver.attempt()
        solver.x.zero_()
        solver.best.zero_()
        solver.acc.zero_()
        solver.peak.zero_()
        # Check FFT gradient by a dense random directional derivative.
        torch.manual_seed(183)
        test=1.e5*torch.randn_like(solver.x)
        dr=torch.randn_like(test)
        solver.target.fill_(1.e7)
        v,g,p=solver.loss(test)
        val=(solver.loss(test+dr)[0]-solver.loss(test-dr)[0])/2
        assert abs(float(val/g.dot(dr))-1)<.001
        schedule=[(float(d),int(t)) for d,t in (v.split(':') for v in opt.schedule.split(','))]
        print(opt, torch.__version__,torch.cuda.get_device_name(),flush=True)
        t0=time.monotonic();steps=0;best=0.
        for i in range(opt.cycles):
            for d,count in schedule:
                solver.init_stage(d)
                for j in range(0,count,200):
                    for _ in range(min(200,count-j)):
                        cap.replay()
                    steps+=min(200,count-j)
                    if solver.val.item()<=1e-16:
                        break
                    if solver.step.item()<1.e-12:
                        solver.init_stage(d)
                pk=solver.peak.item()
                print('stage',i,d,steps,int(solver.acc.item()),'val',solver.val.item(),'now',float(solver.values(solver.x)[0].max()),'best',pk,'gain',-pk*2/meta['S'],'sec',round(time.monotonic()-t0,2),flush=True)
                if pk<best:
                    b=balance(a,solver.best.cpu().numpy())
                    fn=Path(opt.output)
                    tmp=fn.with_suffix('.part')
                    b.tofile(tmp)
                    tmp.replace(fn)
                    fn.with_suffix('.progress').write_text(json.dumps(dict(attempts=steps,accepted=int(solver.acc.item()),cycle=i,drop=d,predicted=pk)))
                    best=pk
        if best<0:
            out=exact(opt.output)
            print('exact gain',float(Fraction(meta['ratio'])-Fraction(out['ratio'])),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('input');p.add_argument('output')
    p.add_argument('--schedule',default='3e10:2600,4e9:1800,5e8:1600,5e7:1000,5e6:800,5e5:600')
    p.add_argument('--pre',default='lap')
    p.add_argument('--exp',type=float,default=.55)
    p.add_argument('--gamma',type=float,default=5.)
    p.add_argument('--mem',type=int,default=14)
    p.add_argument('--lr',type=float,default=2.e-8)
    p.add_argument('--level',type=float,default=1.)
    p.add_argument('--cycles',type=int,default=1)
    launch(p.parse_args())
