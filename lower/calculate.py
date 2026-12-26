"""Read additive phase pieces, evaluate the distribution and locate components."""
import numpy as np
from pathlib import Path
import argparse
F=np.longdouble
A0=F(1)/64
rules=['214','224','244','248']
def integrals(r):
    # moments int_0^1 z^k r/(1+rz) dz, k=0,1,2
    u=np.log1p(r)
    v=1-u/r
    w=F(.5)-v/r
    tiny=r<.02
    t=r[tiny]
    if t.size:
        v[tiny]=t*np.polynomial.polynomial.polyval(t,[(-1)**i*F(1)/(i+2) for i in range(12)])
        w[tiny]=t*np.polynomial.polynomial.polyval(t,[(-1)**i*F(1)/(i+3) for i in range(12)])
    return u,v,w
class Law:
    def __init__(self,m,w,path=None,ends=False):
        self.ends=ends
        if path is None:
            w={'241':'214','242':'224'}.get(w,w)
            path=Path(__file__).parent/'data'/f'{m}-{w}.tsv.gz'
        self.m,self.w=m,w
        self.L=3*np.log(1+m+np.sqrt(F(m)*(m+2)))
        self.C=((F(m+48*(m-24))**2)/(16*m*(m+2)))**3
        P,r=divmod(m*m+8*m+18,64)
        self.T=(P-1-int(r<=19))**2*F(m+2*(m//2)*(m-m//2))**2/(16*m*(m+2))
        self.i,self.q,self.j,W,s,t,a,b,c=np.loadtxt(path,dtype=F,skiprows=1,unpack=True)
        self.a,self.b,self.c=a,b,c
        self.x,self.y=W**3/t,W**3/s
        self.r=(t-s)/s
        u,v,h=integrals(self.r)
        self.mass=(a*u+b*v+c*h)/self.L
        self.total=F(1)
        if ends:
            lam=1+np.sqrt(F(1)+F(2)/m)
            self.total-=3*np.log((1+(m-26)*lam)/(1+27*lam))/self.L
        self.atom=self.total-np.sum(self.mass)
        assert np.min(self.mass)>-1e-15
        assert 0<self.atom<1
    def components(self):
        k=np.argsort(self.x)
        lo=self.x[k];hi=np.maximum.accumulate(self.y[k])
        j=np.r_[0,np.flatnonzero(lo[1:]>hi[:-1]*(1+F('2e-14')))+1,len(k)]
        return [(lo[i],hi[z-1],np.sum(self.mass[k[i:z]])) for i,z in zip(j,j[1:])]
    def cdf(self,x):
        x=F(x)
        if self.ends and x>self.C: raise ValueError("outside lower window")
        if x<A0:return F(0)
        ok=(self.x<x)&(self.y>x)
        r=self.y[ok]/x-1
        z=r/self.r[ok]
        u,v,h=integrals(r)
        rem=np.sum(self.a[ok]*u+z*(self.b[ok]*v+z*self.c[ok]*h))/self.L
        return self.total-np.sum(self.mass[self.x>=x])-rem
    def density(self,x):
        x=F(x)
        if self.ends and x>self.C: raise ValueError("outside lower window")
        if x<=A0:return F(0)
        ok=(self.x<x)&(self.y>=x)
        z=(self.y[ok]/x-1)/self.r[ok]
        return np.sum(self.a[ok]+z*(self.b[ok]+z*self.c[ok]))/(x*self.L)
    def quantile(self,p,lower=False):
        """Left generalized inverse. With lower=True, condition on A <= C."""
        assert 0<=p<=1
        if self.ends and not lower: raise ValueError("Specify lower=True")
        target=F(p)*(self.cdf(self.C) if lower else 1)
        if target<=self.atom:return A0
        lo,hi=A0,(self.C if lower else self.y.max())
        for _ in range(65):
            mid=np.sqrt(lo*hi)
            if self.cdf(mid)>=target:hi=mid
            else:lo=mid
        return hi
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument("m",type=int)
    ap.add_argument("rule",choices=rules+["241","242"])
    ap.add_argument("values",nargs="*")
    ap.add_argument("--file",help="raw law.cpp TSV (may be gzipped)")
    ap.add_argument("--ends",action="store_true",help="file covers the 53 end stages only")
    ap.add_argument("--quantile",type=F)
    args=ap.parse_args()
    a=Law(args.m,args.rule,args.file,args.ends)
    fc=a.cdf(a.C)
    print("Atom",a.atom,"cut",a.C,"CDF at cut",fc)
    if args.quantile is not None:
        print("Conditional lower quantile",a.quantile(args.quantile,lower=True))
        if not a.ends: print("Full quantile",a.quantile(args.quantile))
    for v in args.values:
        x=F(v)
        print("A",x,"CDF",a.cdf(x),"continuous density",a.density(x),
              "conditional lower CDF",a.cdf(x)/fc if x<=a.C else 1)
