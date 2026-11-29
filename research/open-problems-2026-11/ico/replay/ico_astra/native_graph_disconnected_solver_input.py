"""Build exact ranges on augmented native+primitive coordinates and real
coefficient-fiber basis supports; no point in a fiber selected as target."""
from pathlib import Path
from original_eleven_cone_game import E,A
from fractions import Fraction as Q
from functools import reduce
from math import lcm
from operator import and_,or_
from refined_cnf import load,best_fooling
import subprocess,sys,json
p=Path(__file__).resolve().parent;t=p/'nativeGraph';m=int(sys.argv[1]);S=load(False);B=[v for j,v in enumerate(A)if not m>>j&1];n,_,_,*raw=map(int,subprocess.run(['/tmp/ico9sixpure/elevenCoords'],input=' '.join(map(str,[len(B),*(x for r in B for x in r)]))+'\n',capture_output=True,text=True,check=True).stdout.split());rad=[raw[33*i]for i in range(n)];L=(t/f'disconnectedValue{m}.fib').read_text().splitlines();old=(t/f'disconnectedFiber{m}.fib').read_text().splitlines();assert L[::2]==old
Y=[[[a,b,1,a,b,1]for a,b in r]for r in S]+[[[0,0,1,0,0,1]for j in range(30)]for i in range(n)]
for j,l in enumerate(L[1::2]):
 n0,*q=map(int,l.split());assert len(q)==7*n0
 for r in range(n0):
  i,*b=q[7*r:7*r+7];Y[32+i][j]=b
a=best_fooling(S,.8);print('native',len(a),flush=True)
with(t/f'disconnectedSAT{m}.dat').open('w')as f:
 print(n,file=f);print(*rad,file=f);print(*(x for r in Y for v in r for x in v),file=f);print(len(a),*(v for ii in a for v in ii),file=f);print(*old,sep='\n',file=f)
