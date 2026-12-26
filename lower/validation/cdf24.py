"""Independent one-threshold two-torus survival probability for m=338.
Algebraic change-times from primitive circuit relations. Uses mpmath only.
"""
from plateau_crosscheck import m,mp,H,norm,v,integrate
from itertools import combinations,product
from math import gcd
from functools import lru_cache
mp.dps=57
Y=lambda i: H(i)**3*v(1,i)
B=Y(24)
zero,one,eight=map(mp.mpf,(0,1,8))

def clip(P,offset,slope,sgn):
    # sgn*(u+slope*y-offset)>=0
    out=[]
    u,y=P[-1]
    d=sgn*(u+slope*y-offset)
    for x,z in P:
        e=sgn*(x+slope*z-offset)
        if (d<0)!=(e<0):
            w=d/(d-e)
            out.append((u+w*(x-u),y+w*(z-y)))
        if e>=0:out.append((x,z))
        d,u,y=e,x,z
    return out

def area_at(rows,t,i):
    # u=x+i*y, v=-y, so x+qy=u+(i-q)v (mod 8)
    parts=[[(zero,zero),(eight,zero),(eight,eight),(zero,eight)]]
    for q,s,j in sorted(rows,reverse=True):
        r=i-q
        c=t*v(1,q)-j
        assert 0<c<s
        nxt=[]
        for P in parts:
            vals=[u+r*z for u,z in P]
            low=int(min(vals)/s)
            high=int(max(vals)/s)
            for n in range(low,high+1):
                R=clip(P,n*s,r,1)
                if len(R)<3:continue
                R=clip(R,n*s+c,r,-1)
                if len(R)>=3:nxt.append(R)
        parts=nxt
    total=zero
    for P in parts:
        u,z=P[-1]
        for a,b in P:
            total+=u*b-z*a
            u,z=a,b
    return total/128

def triple_cuts(rows,a,b):
    # mod-8 torus removes artificial edges.
    cuts={a,b}
    for trio in combinations(rows,3):
        q,k,l=[r[0] for r in trio]
        g=gcd(k-q,l-q)
        beta=((l-k)//g,(q-l)//g,(k-q)//g)
        G=gcd(*(d*s for d,(_,s,j) in zip(beta,trio)))
        for flags in product((0,1),repeat=3):
            if sum(flags)<1:continue
            u=sum(d*w*v(1,r) for d,w,(r,s,j) in zip(beta,flags,trio))
            c=sum(d*w*j for d,w,(r,s,j) in zip(beta,flags,trio))
            if u==0:continue
            lo,hi=sorted([(u*a-c)/G,(u*b-c)/G])
            for n in range(int(mp.floor(lo))+1,int(mp.ceil(hi))):
                t=(G*n+c)/u
                if a<t<b:cuts.add(t)
    return sorted(cuts)

@lru_cache(None)
def piece(i,rows,a,b):
    if b-a<mp.mpf('1e-40'):return zero
    if len(rows)<3:
        u,t,h=one,zero,zero
        for q,s,j in rows:
            u,t,h=-j*u/s,(v(1,q)*u-j*t)/s,(v(1,q)*t-j*h)/s
        return integrate(a,b,u,t,h)
    ans=zero
    cuts=triple_cuts(rows,a,b)
    for x,z in zip(cuts,cuts[1:]):
        if z-x<mp.mpf('1e-40'):continue
        e=(z-x)/4
        t=(x+z)/2
        L,M,R=[area_at(rows,q,i) for q in [t-e,t,t+e]]
        # f(u) = M + slope*(u-t) + quad*(u-t)^2
        slope=(R-L)/(2*e)
        quad=(R+L-2*M)/(2*e**2)
        err=area_at(rows,t-e/2,i)-M+slope*e/2-quad*e**2/4
        assert abs(err)<mp.mpf('1e-40'),(err,rows)
        ans+=integrate(x,z,M-t*slope+t*t*quad,slope-2*t*quad,quad)
    return ans

def conditional(i,j,k):
    # Odd steps j,k for q=1,3 (mod 4).
    h,z=H(i),H(i+1)
    x0=max(h,h*mp.sqrt(B/Y(i)))
    if x0>=z:return zero
    cuts={x0**3,z**3}
    kept=[]
    for q in range(i+1):
        t=H(q)
        s=2 if q%2==0 else j if q%4==1 else k
        if v(1,q)*x0**3-B*x0/t>=s+1:continue
        kept.append((q,s))
        for l in range(int(mp.ceil(B*x0/t)),int(mp.ceil(B*z/t))+1):
            for e in ((t*l/B)**3,l/v(1,q),(l+s)/v(1,q)):
                if x0**3<e<z**3:cuts.add(e)
    ranges=[]
    cuts=sorted(cuts)
    for a,b in zip(cuts,cuts[1:]):
        if b-a<mp.mpf('1e-40'):continue
        t=(a+b)/2
        x=mp.root(t,3)
        active=[]
        for q,s in kept:
            l=int(mp.ceil(B*x/H(q)))
            c=v(1,q)*t-l
            if c<=0:break
            if c<s:active.append((q,s,l))
        else:
            key=tuple(active)
            if ranges and ranges[-1][1]==a and ranges[-1][2]==key:
                ranges[-1]=(ranges[-1][0],b,key)
            else:ranges.append((a,b,key))
    return sum(piece(i,rows,a,b) for a,b,rows in ranges)/norm

def go():
    print('Threshold',mp.nstr(B**3,45))
    middle=[]
    baseline=zero
    for i in range(m):
        z=H(i+1)/H(i)
        if Y(i)*z*z<=B:continue
        if Y(i)-9*z>B:
            baseline+=3*mp.log(z)/norm
        else:middle.append(i)
    print('Sure survival:',mp.nstr(baseline,47), 'others',middle)
    for w in ('214','224','244','248'):
        j,k=map(int,w[1:])
        A=[(conditional(i,j,k)+conditional(i,k,j))/2 for i in middle]
        print(w,[mp.nstr(t,40) for t in A])
        print('CDF:',mp.nstr(1-sum(A)-baseline,47))
if __name__=='__main__':go()
