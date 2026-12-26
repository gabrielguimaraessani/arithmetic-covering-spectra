"""Render support, gap densities and lower CDF from the additive phase data."""
from calculate import *
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import csv
from matplotlib.ticker import NullFormatter,NullLocator
from matplotlib.patches import Rectangle
colors={'214':'#1B588E','224':'#058B81','244':'#BB761A','248':'#AA305D'}
ink='#132E40'; slate='#475D70'; grid='#DDE6EA'; fill='#F8E7EE'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'pdf.fonttype':42,'text.color':ink,
 'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
 'axes.edgecolor':'#BCCCD6','axes.labelcolor':slate,'ytick.color':slate,'xtick.color':slate,
 'axes.axisbelow':True,'xtick.major.pad':6,'ytick.major.pad':5,'xtick.major.size':0,'ytick.major.size':0,
 'mathtext.fontset':'dejavusans'})
def label(f,x,y,s,fs=11,bold=False,col=ink):
 f.text(x,y,s,fontsize=fs,weight='bold' if bold else 'normal',color=col,va='center')
def save(f,name):
 f.savefig('figures/'+name+'.pdf')
 f.savefig('figures/'+name+'.png',dpi=180)
 plt.close(f)
laws={w:Law(338,w) for w in rules}
def support():
 f=plt.figure(figsize=(10.4,6.1))
 label(f,.052,.94,'Two gaps close under rule 248',21,True)
 label(f,.052,.875,'Lower support at m = 338. The bars show the first part of the spectrum on a logarithmic scale.',11.2,False,slate)
 ax=f.add_axes([.205,.641,.75,.137])
 ax.set_xscale('log')
 for y,w in [(1,'214'),(0,'248')]:
    for x,z,_ in laws[w].components():
        if x>3:break
        ax.fill_between([float(x),float(min(z,3))],y-.17,y+.17,color=colors[w],lw=0)
 ax.set_yticks([1,0],['Weighted (5 rules)','Farey (248)'])
 ax.set_xlim(.014,3.15);ax.set_ylim(-.6,1.6)
 ax.xaxis.set_minor_locator(NullLocator())
 ax.set_xticks([.015625,.037,.062,.093,.2,.5,1,1.72,3],['1/64','.037','.062','.093','.2','.5','1','1.72','3'])
 for x in [.062132352941,.092831244924,1.3285986387,1.72188858655]:ax.vlines(x,.2,.8,ls=':',lw=1,color=slate)
 for x in [.076,1.509]:ax.scatter(x,1,s=20,marker='v',color='#A63760')
 label(f,.052,.49,'A   First filled gap',13,True)
 label(f,.548,.49,'B   Second filled gap',13,True)
 for k,(l,r,start,end,xt) in enumerate([(.062132352941,.092831244924,.055,.104,[.06,.07,.08,.09,.10]),(1.3285986387,1.72188858655,1.24,1.83,[1.3,1.4,1.5,1.6,1.7,1.8])]):
    a=f.add_axes([.087+k*.496,.199,.378,.205]);a.grid(axis='y',color=grid)
    a.axvspan(l,r,color=fill)
    for w in ['214','248']:
        t=laws[w];ok=(t.x<=end)&(t.y>=start)
        x,y,b,c,d,r0=[v[ok] for v in [t.x,t.y,t.a,t.b,t.c,t.r]]
        cuts=sorted(set([start,end]+[float(u) for u in np.r_[x,y] if start<u<end]))
        for le,ri in zip(cuts,cuts[1:]):
           if ri-le<1e-12:continue
           v=np.linspace(le,ri,42)
           sel=(x<(le+ri)/2)&(y>(le+ri)/2)
           z=(y[sel,None]/v-1)/r0[sel,None]
           fval=(b[sel,None]+z*(c[sel,None]+z*d[sel,None])).sum(axis=0)/(t.L*v)
           a.plot(v,fval,lw=2.25,color=colors[w],solid_capstyle='butt')
    a.set_xticks(xt);a.set_xlim(start,end);a.set_ylim(bottom=0)
    a.tick_params(labelsize=10)
    a.yaxis.set_major_locator(mpl.ticker.MaxNLocator(3))
    a.set_ylabel('Density',fontsize=10)
    label(f,.089+.496*k,.438,['978.245 ppm inside the gap','450.229 ppm inside the gap'][k],11,True,colors['248'])
 label(f,.052,.083,'Continuous density per unit of A. Blue shows rule 214. Red shows rule 248. The two panels use different scales.',10.1,False,slate)
 save(f,'Lower-gaps-338')
def curves():
 f=plt.figure(figsize=(10.4,5.6))
 label(f,.05,.935,'Similar totals, different lower distributions',19,True)
 label(f,.05,.858,'Unconditional probability through A, including the atom at 1/64. The lower window ends at 2,154,115.73.',11,False,slate)
 a=f.add_axes([.091,.193,.50,.49]); b=f.add_axes([.715,.193,.234,.49])
 for k,w in enumerate(rules):
    t=laws[w]
    label(f,.072+.222*k,.766,{'214':'214 / 241','224':'224 / 242'}.get(w,w),11.5,True,colors[w])
    # Evaluate the CDF by independently integrating each interval intersected by the point.
    gridx=np.geomspace(float(A0),float(t.C),530)
    vals=np.array([float(t.cdf(xx))*100 for xx in gridx])
    a.plot(gridx,vals,color=colors[w],lw=1.95)
    a.scatter([A0],[100*t.atom],s=23,color=colors[w],zorder=5)
    b.barh(3-k,float(100*t.atom/t.cdf(t.C)),height=.48,color=colors[w])
    b.text(float(100*t.atom/t.cdf(t.C))+.6,3-k,f'{float(100*t.atom/t.cdf(t.C)):.2f}%',fontsize=10,weight='bold',va='center')
    with open('data/grid-'+w+'.csv','w',newline='') as out:
        cw=csv.writer(out);cw.writerow(['A','CDF','density','conditional_lower_CDF'])
        for v,u in zip(gridx,vals):cw.writerow([v,u/100,t.density(v),u/vals[-1]])
 a.set_xscale('log');a.set_xlim(.012,3e6);a.set_ylim(21,65);a.grid(axis='y',color=grid)
 a.set_yticks([25,35,45,55,65],['25%','35%','45%','55%','65%'])
 a.set_xticks([1/64,1,100,1e4,1e6],['1/64','1','100','10⁴','10⁶']);a.xaxis.set_minor_locator(NullLocator())
 b.set_yticks([3,2,1,0],rules);b.set_xlim(0,57);b.set_xticks([0,20,40],['0','20%','40%']); b.grid(axis='x',color=grid)
 label(f,.09,.066,'A   Cumulative probability on a log scale for A',10.8,True)
 label(f,.642,.066,'B   Atom as a share of lower mass',10.8,True)
 save(f,'Lower-cdf-338')
support()
curves()
