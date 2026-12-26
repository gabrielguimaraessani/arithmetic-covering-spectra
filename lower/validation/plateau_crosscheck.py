"""Direct integral of plateau probability for m=338. Needs mpmath only.
We bound plateau by the leading phase and enumerate remaining possible
constraints where xi*d(1,i) is small. The only triple intersection uses 
D_333 = 3 D_335 - 2 D_336 on the torus of period 8, before projection.
"""
from math import gcd
from mpmath import mp
mp.dps=80
m=338
S=mp.sqrt(m*(m+2))
lam=1+S/m
norm=3*mp.log(1+m*lam)
H=lambda i: 1+i*lam
d=lambda p,q: (m*p-2*q/lam)/(2*S)
v=lambda p,q: d(p,q)**2/(4*(p+q*lam))
def options(i):
    h,z=H(i),H(i+1)
    if h*d(1,i)>=mp.sqrt(37):
        return 0,[]
    low=max(h**3,1/v(1,i))
    if low>=z**3:
        return 1,[]
    candidates=[]
    for p in range(1,6):
        for q in range(1-p,i+1):
            k=p+q*lam
            if k<=0 or k>=z or gcd(p,q)!=1:continue
            step=8 if p%2==q%2==1 else 2
            if max(low,k**3)*v(p,q) < step+mp.ceil(z/(4*k)):
                assert p==1
                candidates.append(q)
    return low,candidates

def integrate(a,b,c0,c1,c2):
    return c0*mp.log(b/a)+c1*(b-a)+c2*(b*b-a*a)/2

# A(t,d) = t*tau + d. Integrate [A]_+^2 d tau / tau.
def pos_square(a,b,t,c):
    if t>0:a=max(a,-c/t)
    elif t<0:b=min(b,-c/t)
    elif c<=0:return mp.mpf(0)
    if b<=a:return mp.mpf(0)
    return integrate(a,b,c*c,2*t*c,t*t)

def active_integral(a,b,qs):
    # Each triple in qs is (row, step, lower index).
    if not qs:return mp.log(b/a)
    if len(qs)==1:
        i,s,j=qs[0]
        return integrate(a,b,-mp.mpf(j)/s,v(1,i)/s,0)
    if len(qs)==2:
        i,s,j=qs[0]
        k,r,l=qs[1]
        u,w=v(1,i),v(1,k)
        return integrate(a,b,j*l,-j*w-l*u,u*w)/(s*r)
    assert qs==[(333,8,1),(335,4,1),(336,2,1)],qs
    # U=x+335y mod 4 in (0,A), V=x+336y mod 2 in (0,B).
    # x+333y = 3U-2V mod 4, and the missing high bit is fair.
    # Sum strip areas for 4n < 3U-2V < 4n+C. 
    # Use a difference of rectangle corner antiderivatives.
    av,bv,cv=[v(1,i) for i in [335,336,333]]
    J=mp.mpf(0)
    for n in range(-3,4):
        for u in (0,1):
            for l in (0,1):
                for k in (0,1):
                    slope=u*cv-3*l*av+2*k*bv
                    offset=4*n-u+3*l-2*k
                    J+=(-1)**(u+l+k)*pos_square(a,b,slope,offset)
    return J/(12*16)

def mass(i,odd1,odd3):
    low,candidates=options(i)
    if low==0:return mp.mpf(0)
    start,high=H(i)**3,H(i+1)**3
    if low==1:return mp.log(high/start)
    cuts={low,high}
    rows=[]
    for q in candidates:
        s=2 if q%2==0 else (odd1 if q%4==1 else odd3)
        rows.append((q,s))
        for j in range(1,1+int(mp.ceil(H(i+1)/(4*H(q))))):
            for x in ((4*H(q)*j)**3,j/v(1,q),(j+s)/v(1,q)):
                if low<x<high:cuts.add(x)
    cuts=sorted(cuts)
    excess=mp.mpf(0)
    for a,b in zip(cuts,cuts[1:]):
        t=(a+b)/2
        active=[]
        for q,s in rows:
            j=int(mp.ceil(mp.root(t,3)/(4*H(q))))
            c=v(1,q)*t-j
            if c<=0:break
            if c<s:active.append((q,s,j))
        else:
            excess+=active_integral(a,b,active)
    return mp.log(high/start)-excess

if __name__=='__main__':
    stages=[i for i in range(m) if options(i)[0]!=0]
    print(stages)
    for w in ('214','224','244','248'):
        j,k=map(int,w[1:])
        A=[(mass(i,j,k)+mass(i,k,j))/(2*norm) for i in stages]
        print(w,mp.nstr(sum(A),50))
        for i,a in zip(stages,A):print(i,mp.nstr(a,18))
