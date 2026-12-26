"""Stress checks on the finite-stage cutoff and first-band identity."""
from calculate import *
import tempfile,subprocess
from itertools import product
import math
def first_band(m,w):
    from validation.upper_reference import states,step
    lam=1+np.sqrt(F(1)+F(2)/m)
    c0=16*F(m+2)/m
    c1=(1+lam)*16*m*(m+2)/(m-2/lam)**2
    P=F(0)
    S=list(states(m))
    for st in S:
        s0,s1=step(st,1,0,w),step(st,1,1,w)
        b=(F(1)/s0 if s0>=4 else F(2) if s0==2 else F(0))
        d=-1/(2*c0) if s0==2 else F(0)
        # Integrand (b + d*t) * (t/c1 - 1)/s1
        P+=(-b*np.log(64/c1)+(b/c1-d)*(64-c1)+d*(64**2-c1**2)/(2*c1))/s1
    return P/(len(S)*3*np.log(1+m*lam))
def go():
 with tempfile.TemporaryDirectory() as tmp:
    mx=0;delta=0
    n=0
    for m in (84,85,96,97,249,250,336,337,338,339,400,501,1000):
        for w in rules:
            with open(tmp+'/test.tsv','w') as output:
                subprocess.run(['./law',str(m),w,'ends'],stdout=output,check=True)
            t=Law(m,w,tmp+'/test.tsv',True)
            v=first_band(m,w)
            assert abs(t.components()[0][2]-v)<2e-14
            mx=max(mx,abs(t.components()[0][2]-v))
            print(m,w,'plateau',float(t.atom),'lower',float(t.cdf(t.C)),'first',float(v),flush=True)
            if m in (337,338):
                main=Law(m,w)
                for a in np.geomspace(A0,t.C,65):
                    delta=max(delta,abs(main.cdf(a)-t.cdf(a)))
            n+=1
    assert delta<2e-14
    print('First band comparisons',n,'max abs error',mx)
    print('Full versus end-stage CDF, 520 tests, max abs difference',delta)
if __name__=='__main__':go()
