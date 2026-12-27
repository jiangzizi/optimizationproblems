"""Minimize the change in all overlaps in numerator units with FP64 on CUDA."""
import sys, time
import numpy as np
import torch as t
from shifts import D,N,REFERENCE,estimate
from hist import History
import argparse
from pathlib import Path

class Fit:
    def __init__(self,h,gap,mem,power,margin):
        self.gap=gap
        self.n=h.numel();self.length=gap.numel()
        self.index=t.nonzero((h>=margin)&(h<=D-margin)).flatten()
        self.fx=t.fft.rfft(h.double()/D,self.length)
        self.fy=t.fft.rfft(1-h.double()/D,self.length)
        self.coeff=[(k,k**(-power)) for k in (1,4,16,64,256,1024,4096)]
        self.old=h
        self.hist=History(h.double()[self.index],mem)
        self.x=t.zeros_like(h[self.index],dtype=t.float64)
        self.temp=self.x.new_tensor(1e5)
        self.best=self.x.clone()
        self.step=self.x.new_tensor(1.)
        self.scale=self.x.new_tensor(1.)
        self.peak=self.x.new_tensor(0.)
        self.f,self.g,_=self.loss(self.x)
        self.accept=self.x.new_tensor(0.)
        print('free',len(self.index))
    def loss(self,x):
        dx=x.new_zeros(self.n).scatter_(0,self.index,x)
        fx=t.fft.rfft(dx,self.length)
        cross=fx*self.fy.conj()-(self.fx+fx/D)*fx.conj()
        delta=t.fft.irfft(cross,self.length)-self.gap
        peak=delta.max()
        e=t.exp((delta-peak)/self.temp)
        norm=e.sum()
        val=peak+self.temp*norm.log()
        w=t.fft.rfft(e/norm)
        u=t.fft.irfft(w*(self.fy-fx/D)-w.conj()*(self.fx+fx/D),self.length)[:self.n]
        return val,u[self.index],peak
    def pre(self,x):
        ans=t.zeros_like(x)
        for k,w in self.coeff:
            diff=w*(x[:-k]-x[k:])
            ans[:-k]+=diff
            ans[k:]-=diff
        return ans
    def stage(self,temperature):
        self.temp.fill_(temperature)
        f,g,_=self.loss(self.x)
        self.g.copy_(g);self.f.copy_(f)
        self.hist.clear()
        self.step.fill_(1.)
        self.scale.fill_(temperature)
    def attempt(self):
        v=self.hist.direction(-self.g,lambda q:self.scale*self.pre(q))
        p=t.where(self.g.dot(v)<0.,v,self.scale*self.pre(-self.g))
        z=self.x+self.step*p
        z=z-z.mean()
        f,g,pk=self.loss(z)
        s=z-self.x
        y=g-self.g
        sy=s.dot(y)
        slope=self.g.dot(s)
        ok=(f<=self.f+1e-4*slope) & (slope<0)
        update=ok & (sy>1e-30)
        save=ok & (pk<self.peak)
        self.best.copy_(t.where(save,z,self.best))
        self.peak.copy_(t.where(save,pk,self.peak))
        self.hist.push(s,y,sy,update)
        py=self.pre(y)
        new_scale=(sy/y.dot(py).clamp_min(1e-40)).clamp(1e-6,1e11)
        self.scale.copy_(t.where(update,t.minimum(new_scale,2*self.scale),self.scale))
        shrink=(-.5*slope/(f-self.f-slope).clamp_min(1e-30)).clamp(.05,.5)
        self.step.copy_(t.where(ok,1.,self.step*shrink))
        self.accept.add_(ok)
        self.x.copy_(t.where(ok,z,self.x)); self.g.copy_(t.where(ok,g,self.g));self.f.copy_(t.where(ok,f,self.f))
    def save(self,out):
        d=self.best
        print('best',self.peak.item(),'max delta',d.abs().max().item())
        y=d.floor()
        count=int(-y.sum())
        assert 0<=count<=len(y)
        if count: y[(d-y).topk(count).indices]+=1
        new=self.old.clone()
        new[self.index]+=y.long()
        assert int(new.min())>=0 and int(new.max())<=D and int(y.sum())==0
        new.cpu().numpy().astype('<i8').tofile(out+'.partial')
        Path(out+'.partial').replace(out)
        return new

def main(args):
    t.set_num_threads(1)
    stream=t.cuda.Stream()
    with t.cuda.stream(stream):
        h=t.tensor(np.fromfile(args.src,'<i8'),device='cuda')
        gap,base=estimate(h)
        obj=Fit(h,gap,args.mem,args.exp,args.margin)
        obj.stage(1e5)
        for _ in range(3):obj.attempt()
        graph=t.cuda.CUDAGraph()
        with t.cuda.graph(graph,stream=stream):obj.attempt()
        obj.x.zero_();obj.peak.zero_();obj.best.zero_();obj.accept.zero_()
        start=time.monotonic()
        for repeat in range(args.cycles):
            for spec in args.schedule.split(','):
                tau,n=spec.split(':')
                obj.stage(float(tau))
                for i in range(int(n)):graph.replay()
                print('t',round(time.monotonic()-start,2),'tau',tau,'done',int(obj.accept),'cost',float(obj.f),'scale',float(obj.scale),'step',float(obj.step),'best',float(obj.peak))
            new=obj.save(args.out)
            _,v=estimate(new)
            print('delta vs seed',base-v)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('src');parser.add_argument('out')
    parser.add_argument('--mem',type=int,default=8); parser.add_argument('--exp',type=float,default=1.3)
    parser.add_argument('--margin',type=int,default=10**10)
    parser.add_argument('--schedule',default='2e5:800,8e4:600,3e4:500,1e4:400,3e3:300,1e3:300')
    parser.add_argument('--cycles',type=int,default=1)
    main(parser.parse_args())
