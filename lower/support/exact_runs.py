"""Recompute complete support independently in the quadratic field.
Uses the original W v1.0.0 two-module enumerator, including its general
step-table entry point for 248. Use plain Python from this directory."""
import json,sys,os
from concurrent.futures import ProcessPoolExecutor
from celulas import bandas
def run(mw):
    m,w=mw
    x=bandas(m,2,w)
    print(m,w,len(x),flush=True)
    return dict(m=m,rule=w,D=4*m*(m+2),bands=[[[a.a,a.b,a.c] for a in row] for row in x])
if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=6) as pool:
        r=list(pool.map(run,[(m,w) for m in (337,338) for w in ('214','224','244','248')]))
    with open(os.path.join(os.path.dirname(__file__),'support.json'),'w') as f:json.dump(r,f,indent=1)
