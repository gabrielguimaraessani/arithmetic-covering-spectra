"""Run the complete numerical reproduction in a disposable directory."""
from pathlib import Path
import csv
import gzip
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parent

def check(condition, msg):
    if not condition:
        raise RuntimeError(msg)

def compare_csv(src, new):
    def read(p):
        with p.open(encoding="utf8", newline="") as f:
            return list(csv.reader(f))
    a,b=read(src),read(new)
    check(len(a)==len(b) and a[0]==b[0], f"structure differs in {src.name}")
    for n,(s,t) in enumerate(zip(a,b),1):
        check(len(s)==len(t),f"column count in {src.name}, line {n}")
        for j,(x,y) in enumerate(zip(s,t)):
            if x==y:
                continue
            try:
                ok=math.isclose(float(x),float(y),abs_tol=2e-12,rel_tol=1e-11)
            except ValueError:
                ok=False
            check(ok,f"{src.name}, line {n}, column {j+1}: {x} vs {y}")

def rebuild(work):
    env={**os.environ,'PYTHONDONTWRITEBYTECODE':'1','MPLBACKEND':'Agg',
         'MPLCONFIGDIR':str(work/'mpl'),'OPENBLAS_NUM_THREADS':'1'}
    py=[sys.executable,'-B']
    def run(*args):
        print("Running", *args, flush=True)
        return subprocess.run(args,cwd=work,env=env,check=True,stdout=subprocess.PIPE,
                             text=True).stdout
    for src in ROOT.iterdir():
        if src.suffix in {'.py','.cpp','.sh'}:
            shutil.copyfile(src,work/src.name)
    for name in ('support','validation'):
        (work/name).mkdir()
        for src in (ROOT/name).glob('*.py'):
            shutil.copyfile(src,work/name/src.name)
    for name in ('data','figures'):
        (work/name).mkdir()
    # Neither the exact endpoints nor the probability pieces are copied.
    with ThreadPoolExecutor(max_workers=3) as pool:
        build=pool.submit(run,'bash','run.sh')
        support=pool.submit(run,*py,'support/exact_runs.py')
        for name,cmd in [('atom',['validation/plateau_crosscheck.py']),
                         ('cdf',['validation/cdf24.py']),('limit',['validation/limit_atom.py','--check'])]:
            out=run(*py,*cmd)
            old=(ROOT/'validation'/(name+'.txt')).read_text()
            # Compare the reference lines. The quadrature residual can vary.
            vals=lambda txt:[line for line in txt.splitlines() if not line.startswith('Integration check:')]
            check(vals(out)==vals(old),name+' reference mismatch')
        build.result()
        ends=pool.submit(run,*py,'check_ends.py')
        support.result()
        raw=lambda p:json.loads((p/'support/support.json').read_text())
        check(raw(work)==raw(ROOT),'exact components differ')
        log=run(*py,'support/gap_cert.py')
        check(log.splitlines()==(ROOT/'validation/gaps.txt').read_text().splitlines(),'gap certificates differ')
        plot=pool.submit(run,*py,'draw.py')
        print(run(*py,'analyze.py'),end='')
        plot.result()
        print(*ends.result().splitlines()[-2:],sep='\n')
    old=set(p.name for p in (ROOT/'data').iterdir() if p.is_file())
    new=set(p.name for p in (work/'data').iterdir() if p.is_file())
    check(old==new,'unexpected data files')
    for src in (ROOT/'data').glob('*.csv'):
        compare_csv(src,work/'data'/src.name)
    print(run(*py,'verify_release.py'),end='')
    # Compression headers may depend on gzip. Compare uncompressed rows.
    import numpy as np
    equal=0
    for src in (ROOT/'data').glob('*.tsv.gz'):
        newpath=work/'data'/src.name
        with gzip.open(src,'rb') as a,gzip.open(newpath,'rb') as b:
            if a.read()==b.read():
                equal+=1
                continue
        x,y=(np.loadtxt(p,skiprows=1) for p in (src,newpath))
        np.testing.assert_array_equal(x[:,:3],y[:,:3])
        np.testing.assert_allclose(x[:,3:],y[:,3:],atol=2e-12,rtol=1e-11,equal_nan=False)
    for path in (ROOT/'figures').glob('*'):
        rebuilt=work/'figures'/path.name
        check(rebuilt.is_file() and rebuilt.stat().st_size>1000,'missing plot '+path.name)
    print(f"PASS: all exact endpoints, CSV files, numerical pieces and regenerated plot files checked. {equal}/8 TSVs byte-identical after decompression.")

if __name__=='__main__':
    if not __debug__:
        sys.exit('Assertions required. Run without -O.')
    with tempfile.TemporaryDirectory(prefix='lower-band-law-') as tmp:
        rebuild(Path(tmp))
