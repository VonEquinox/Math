#!/usr/bin/env python3
"""Rebuild and check every case for K(6)=27 from the included sources."""
import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile
from math import comb

def bounds(p,m=27,cap=6):
    if 2*p>m:return -1
    d=[2]*p;extra=m-2*p
    for i in range(p):
        take=min(extra,cap-2);d[i]+=take;extra-=take
    return sum(comb(x,2) for x in d)

def run_proc(args,infile=None,outfile=None):
    a=open(infile,'rb') if infile else subprocess.DEVNULL
    b=open(outfile,'wb') if outfile else subprocess.DEVNULL
    try:
        r=subprocess.run(args,stdin=a,stdout=b,stderr=subprocess.PIPE,check=True,text=False)
        out=r.stderr.decode().strip()
        print(out,flush=True)
        return out
    finally:
        if infile:a.close()
        if outfile:b.close()

def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    ap=argparse.ArgumentParser()
    ap.add_argument('--export',type=Path,help='keep newly rebuilt intermediate text output in this new or existing directory')
    opts=ap.parse_args()
    src=Path(__file__).resolve().parent
    counts={}
    with tempfile.TemporaryDirectory() as tmp:
        d=opts.export or Path(tmp)
        d.mkdir(parents=True,exist_ok=True)
        cc=os.environ.get('CXX','g++')
        tools=['enumerate_rank6','universal_colors','sign6']
        prog={}
        for t in tools:
            exe=Path(tmp)/t
            subprocess.run([cc,'-std=c++17','-O3',str(src/(t+'.cpp')),'-o',str(exe)],check=True)
            prog[t]=str(exe)
        dims=[(p,q) for p in range(7,14) for q in range(p,14)
              if comb(q,2)<=bounds(p) and comb(p,2)<=bounds(q)]
        assert dims==[(7,7),(7,8),(7,9),(7,10),(8,8),(8,9),(8,10),(9,9)],dims
        for p,q in dims:
            print(f'\n{p} x {q}',flush=True)
            prefix=f'{p}_{q}'
            a=d/(prefix+'.shapes')
            gen=run_proc([prog['enumerate_rank6'],str(p),str(q),'6','27'],outfile=a)
            sh=int(re.search(r'parityorbits (\d+)',gen)[1])
            b=d/(prefix+'.sign')
            col=run_proc([prog['universal_colors'],str(p),str(q),'6'],a,b)
            co,co_input,nos=map(int,re.search(r'coloring: (\d+)/(\d+) remainder (\d+)',col).groups())
            assert co+nos==co_input==sh
            s=run_proc([prog['sign6'],str(p),str(q)],b,d/(prefix+'.fails'))
            nsh,N,M,E,F,X=map(int,re.search(r'shapes (\d+) parity (\d+) merge (\d+) elbow (\d+) forest (\d+) failed (\d+)',s).groups())
            assert nsh==nos and M+E+F==N and X==0
            counts[p,q]=(sh,nos,N,M,E,F)
    print('Summary (eligible shapes, post-filter shapes, signs, merges, pivots, forest witnesses):',counts)
    assert sum(v[0] for v in counts.values())==171977
    assert counts[7,7]==(162594,2814,109121408,108014809,986558,120041)
    assert sum(v[1] for v in counts.values())==2814
    print('COMPLETE: no admissible core survives; K(6)=27.')
if __name__=='__main__':main()
