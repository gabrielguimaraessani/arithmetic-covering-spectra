"""Rebuild summary tables and check phase pieces against independent calculations."""
from calculate import *
from validation.upper_reference import Edge
import csv,json
from decimal import Decimal as D, getcontext
from validation.limit_atom import coefficient, mp
import gzip
getcontext().prec=70
mp.dps=65
def fmt(x):return np.format_float_scientific(F(x),precision=17,unique=False,trim='-')
def exact(c):
    d=D(c['D']).sqrt()
    return [tuple(F(str((D(x)+D(y)*d)/D(z))) for x,y,z in b) for b in c['bands']]
def table(file,columns,rows):
    with open('data/'+file+'.csv','w',newline='') as f:
        c=csv.writer(f)
        c.writerow(columns.split())
        for row in rows:
            c.writerow([fmt(x) if isinstance(x,(np.floating,float)) else x for x in row])
def area(t,idx,pts):
    ret=[]
    for i in pts:
        s=(t.x < i) & idx
        z=s & (t.y > i)
        r=t.y[z]/i-1
        u,v,h=integrals(r)
        f=r/t.r[z]
        ret.append(np.sum(t.mass[s])-np.sum(t.a[z]*u+f*(t.b[z]*v+f*t.c[z]*h))/t.L)
    return ret
def reference():
    atom=list(map(F,('0.24558452143460823608220286244448574','0.25198685917880941525216104105768434','0.26233372339879095681578641739724067','0.28142173108468424067699730939574635')))
    fc=list(map(F,('0.60952179654406393186281965007102350','0.60955128922507952730310366830967082','0.60969595045790761485310060911948474','0.61033019850698099057235851580295581')))
    return dict(zip(rules,zip(atom,fc)))
if __name__=='__main__':
    support=json.load(open('support/support.json'))
    top={m:Edge(m) for m in (337,338)}
    refs=reference()
    data=[];bands=[];stages=[];quants=[];windows=[]
    total=0;maxerr=F(0);maxtop=F(0);maxendpoint=F(0);maxstage=F(0)
    common=exact(next(c for c in support if c['m']==338 and c['rule']=='214'))
    for c in support:
        w=c['rule'];m=c['m']
        law=Law(m,w)
        total+=len(law.i)
        fc=law.cdf(law.C)
        if m==338:
            r,s=refs[w]
            maxerr=max(maxerr,abs(r-law.atom),abs(s-fc))
        upp=F(str(top[m].mass(w)))
        maxtop=max(maxtop,abs(upp-(1-law.cdf(law.T))))
        z=law.components()
        assert len(z)==len(c['bands'])
        calc=exact(c)
        lower=0
        for b,((x,y,p),(l,h)) in enumerate(zip(z,calc),1):
            maxendpoint=max(maxendpoint,abs(x/l-1),abs(y/h-1))
            assert abs(law.cdf(h)-law.cdf(l)-p)<2e-14
            if l<law.C:
                lower+=1
                u=min(law.C,h)
                mass=law.cdf(u)-law.cdf(l)
                bands.append([m,w,'lower',b,l,u,mass,mass/fc])
            bands.append([m,w,'full',b,l,h,p,''])
        lam=1+np.sqrt(F(m+2)/m)
        late=F(0);positive=0
        for s in range(m):
            mask=(law.i==s)
            allmass=3*np.log((1+lam*(s+1))/(1+lam*s))/law.L
            atom=allmass-np.sum(law.mass[mask])
            if min(s,m-s)>=25 and s<=m-25:
                maxstage=max(maxstage,abs(atom))
                assert abs(atom)<1.e-14
            if min(s,m-s)<=26:
                ct=area(law,mask,[law.C])[0]
                if min(s,m-s)>24:assert abs(ct)<1.e-15
                if s>m//2:late+=ct+atom
                if ct>1e-16:positive+=1
                stages.append([m,w,s,max(0,atom),ct,np.sum(law.mass[mask]),allmass])
        data.append([m,w,len(z),lower,law.atom,law.C,fc-law.atom,fc,law.atom/fc,late,law.T,1-law.cdf(law.T),np.sum(law.mass[law.q==-1]),len(law.i)])
        if m==338:
            edges=[v for row in common[:4] for v in row][:-1]+[law.C]
            for k,(l,h) in enumerate(zip(edges,edges[1:])):
                M=law.cdf(h)-law.cdf(l)
                windows.append([w,['B1','G1','B2','G2','B3','G3','B4'][k],l,h,max(M,F(0)) if abs(M)>1e-17 else F(0)])
        for p in (0.25,0.5,0.75,0.9,0.95,0.99):
            a=law.quantile(p,True);b=law.quantile(p)
            if a>A0:assert abs(law.cdf(a)-p*fc)<1e-12
            if b>A0:assert abs(law.cdf(b)-p)<1e-12
            quants.append([m,w,p,a,b])
        print(m,w,'lower',lower,'atom',float(law.atom),'cut CDF',float(fc),'positive stages',positive,flush=True)
    assert maxerr<2e-14 and maxendpoint<2e-14 and maxtop<2e-14
    print('Additive density pieces:',total)
    print('Max relative endpoint deviation from exact field calculation:',maxendpoint)
    print('Max absolute discrepancy in reference atom and CDF at m=338:',maxerr)
    print('Max absolute discrepancy in upper probabilities:',maxtop)
    print('Max absolute stage mass residual in forced-excess region:',maxstage)
    table('summary','m rule full_count lower_count atom cut lower_continuous cdf_cut conditional_atom late_total T above_T extra_row_mass pieces',data)
    table('bands','m rule scope ascending_band left right continuous_mass conditional_on_lower',bands)
    table('stages','m rule stage plateau lower_continuous all_continuous stage_total',stages)
    table('quantiles','m rule p conditional_lower_quantile full_quantile',quants)
    table('windows338','rule window left right continuous_mass',windows)
    table('plateau_limits','rule even odd',[[w]+[mp.nstr(coefficient(e,w),25) for e in range(2)] for w in rules])
