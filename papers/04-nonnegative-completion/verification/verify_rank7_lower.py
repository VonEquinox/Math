#!/usr/bin/env python3
"""Certified lower bound K(7)>=32; no prelisted shapes. Python stdlib + C++17.
The argument uses K(6)=27 (separate exact artifact)."""
from pathlib import Path
from math import comb
from tempfile import TemporaryDirectory
from subprocess import run
import os,re
from verify_threshold6 import bounds
ROOT=Path(__file__).resolve().parent
def pycolor(P,cols,k):
    E=[(i,j) for j,c in enumerate(cols) for i in range(P) if c>>i&1];es=set(E)
    adj=[{a for a,(b,u) in enumerate(E) if b!=i and u!=j and ((b,j) in es or (i,u) in es)} for i,j in E]
    color=[-1]*len(E)
    def go():
        if -1 not in color:return True
        opts=(-1,None,None)
        for i,c in enumerate(color):
            if c>=0:continue
            blocked={color[j] for j in adj[i] if color[j]>=0}
            if len(blocked)==k:return False
            key=(len(blocked),sum(color[j]==-1 for j in adj[i]))
            if opts[1] is None or key>opts[1]:opts=(i,key,blocked)
        i,_,blocked=opts
        for tag in range(min(k,max(color)+2)):
            if tag in blocked:continue
            color[i]=tag
            if go():return True
            color[i]=-1
        return False
    assert go()
    for tag in range(k):
        covered={e for n,e in enumerate(E) if color[n]==tag}
        X={i for i,j in covered};Y={j for i,j in covered}
        assert {(i,j) for i,j in E if i in X and j in Y}==covered
        assert all(sum(a==i for a,b in covered)==1 or sum(b==j for a,b in covered)==1 for i,j in covered)
def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    m=32;cap=m-28
    dims=[(p,q) for p in range(8,m//2+1) for q in range(p,m//2+1) if comb(q,2)<=bounds(p,m,cap) and comb(p,2)<=bounds(q,m,cap)]
    assert dims==[(8,8),(8,9),(8,10),(9,9)]
    with TemporaryDirectory() as t:
        d=Path(t);exe=d/'shapes'
        run([os.environ.get('CXX','g++'),'-O3','-std=c++17',str(ROOT/'enumerate_rank7low.cpp'),'-o',str(exe)],check=True)
        ns=[];tot=0
        for p,q in dims:
            v=run([str(exe),str(p),str(q),str(cap),str(m)],capture_output=True,text=True,check=True)
            print(v.stderr.strip(),flush=True);lines=v.stdout.splitlines();ns.append(len(lines))
            assert len(lines)==int(re.search(r'parityorbits (\d+)',v.stderr)[1])
            for s in lines:pycolor(p,tuple(map(int,s.split())),7);tot+=1
        assert ns==[178,0,0,0] and tot==178
        print('COMPLETE: 178/178 exact reconstructed rectangle partitions; K(7)>=32.')
if __name__=='__main__':main()
