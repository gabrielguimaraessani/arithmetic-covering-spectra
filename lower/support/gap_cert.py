"""Exact outer-window exclusion for the two filled gaps at m=338.
Run after exact_runs.py. All decisions in Q(sqrt(459680))."""
from celulas import Q,etapas,padroes
from math import ceil,floor
import json
from pathlib import Path
m=338
Q.corpo(4*m*(m+2))
lam=Q(2*m,1,2*m)
states=padroes(m,2,"248",(1,3),False)
sets=json.loads(Path(__file__).with_name("support.json").read_text())
W=next(r["bands"] for r in sets if r["m"]==338 and r["rule"]=="214")
gaps=[(Q(*W[k][1]),Q(*W[k+1][0])) for k in (1,2)]
for g,(left,right) in enumerate(gaps,1):
    seq=[]
    for i,a,b,rows in etapas(m,2,states,lam):
        if i>26 and i<m-26:continue
        for x in rows:
            low=max(1,floor(a/x.C)-x.passo)
            top=min(ceil(b/x.C)-1,floor((ceil(b/rows[0].C)-1)*rows[0].h/x.h))
            for j in range(low,top+1):
                weight=j*x.h
                lo=max(a,j*x.C,weight**3/right)
                hi=min(b,(j+1+x.passo)*x.C,weight**3/left)
                if hi<=lo:continue
                for y in rows:
                    if y!=x:lo=max(lo,ceil(weight/y.h)*y.C)
                if hi<=lo:continue
                seq.append((i,x.p,x.q,j))
                print('gap',g,'stage',i,'row',x.p,x.q,'index',j,'time',lo,hi)
    print('Candidates',seq)
    assert sorted(set(seq))==([(2,1,1,1),(3,1,1,1)] if g==1 else [(3,1,1,3)])
    h=[1+k*lam for k in range(5)]
    c=[v**3*(16*m*(m+2))/(m+2*k*(m-k))**2 for k,v in enumerate(h)]
    j=2*g-1
    low=(j*h[1])**3/right
    high=(j*h[1])**3/left
    assert low>(j+5-1)*c[1] and high<(j+9)*c[1]
    assert low>=6*c[1] if g==1 else low>8*c[1]
    assert low>(ceil(j*h[1])+2)*c[0]
    assert low>(ceil(j*h[1]/h[2])+2)*c[2]
    assert max(low,h[3]**3)>(g)*c[3] and high<(g+4)*c[3]
    assert h[2]**3<low<high<h[4]**3
    assert (low<h[3]**3<high if g==1 else low>h[3]**3)
    assert sorted({(s[4],s[5],s[6],s[7]) for s in states})==[(2,4,2,8),(2,8,2,4)]
    from mpmath import mp
    mp.dps=70
    def real(z):return (z.a+mp.sqrt(Q.D)*z.b)/z.c
    l,r=real(low),real(high)
    z=real(h[3]**3)
    v,s=real(c[1]),real(c[3])
    L=3*mp.log(1+m*real(lam))
    cuts=sorted({l,r,max(l,min(r,z)),max(l,min(r,(j+8)*v))})
    prob=mp.mpf(0)
    for a,b in zip(cuts,cuts[1:]):
        constant,slope=(1,0) if b<=(j+8)*v else (j+9,-1/v)
        k,t=(1,0) if b<=z else (-mp.mpf(g)/4,1/(4*s))
        prob+=(constant*k*mp.log(b/a)+(constant*t+slope*k)*(b-a)+slope*t*(b*b-a*a)/2)/(16*L)
    target=mp.mpf('0.00097824464243266660' if g==1 else '0.00045022908018126236')
    assert abs(prob-target)<mp.mpf('1e-17')
    print('Gap mass, ppm',mp.nstr(10**6*prob,44))
