"""Exact portable setup: all remaining planar dictionaries and all actual failed pentavalent sets. Numeric DD hence no target symmetry imposed on the lift."""
from polar_angular_seed import groups
from polar_capacity_census import reps
from polar_dd_audit import S,A,B,I,H,physical,equations
from refined_cnf import O
from itertools import combinations
from pathlib import Path
from collections import Counter
import subprocess,sys,json
here=Path(__file__).resolve().parent
def make(stage):
 QW=[(l,int(n),sorted(map(int,v),key=lambda x:(x.bit_count(),x)))for s in (here/'five_dimensional_polar_dictionaries.dat').read_text().splitlines()if(l:=s.split()[0])and(n:=s.split()[1])and(v:=s.split()[2:])];cases=[];dsets=set();can=Counter();two=[(0,2,16),(0,4,12)]
 K={k:reps(k)for k in range(3,stage+1)}
 for id,N,c in QW:
  if N<38:continue
  z,h=groups(c);nshort=sum(h)+z
  if nshort!=stage:continue
  assert not z;can[nshort]+=1
  for k in range(3,nshort+1):
   if k==3 and max(h)<3:continue # all three genuine failures must lie on one quotient line
   if k==nshort and len(h)==2 and min(h)==1:continue # a lone failed block on one of precisely two lines cannot cancel
   for D,w in K[k]:
    if k==3 and D in two:continue # separately, outright impossibility in these entire cones
    cases.append((id,c,D));dsets.add(D)
 print('profile cases',stage,dict(can),'angular/failure-set assignments',len(cases),'different actual failure sets modulo H3',len(dsets),flush=True)
 fac={tuple(i for i,v in enumerate(r)if v==O)for r in S};edges={tuple(sorted(set(f)&set(g)))for f,g in combinations(fac,2)if len(set(f)&set(g))==2};F=sorted(fac|edges);t='/tmp/ico_polar_outer'+str(stage)
 with open(t+'.dat','w')as f:
  print(32,len(F),file=f);print(*(sum(1<<v for v in p)for p in F),file=f);f.write(Path('/tmp/ico_gridpolar.dat').read_text());print(len(cases),file=f)
  for id,c,D in cases:
   cs=set(c);ind={m:i for i,m in enumerate(c)};GG=[]
   for i,j in combinations(range(11),2):
    seq=[x^(1<<i|1<<j)if (x>>i^x>>j)&1 else x for x in c]
    if set(seq)==cs:GG.append([ind[x]for x in seq])
   print(id+'_D'+'_'.join(map(str,D)),len(c),*c,len(GG),file=f)
   for gg in GG:print(*gg,file=f)
   print(sum(1<<j for j in D),file=f)
 # When a subset J of failed pairs is assigned to the same quotient line as slot l, it satisfies every balance in those J blocks.
 sets=sorted({q for d in dsets for k in range(len(d)+1)for q in combinations(d,k)},key=lambda v:(len(v),v));cache=here/'polar_dd_ray_cache';cache.mkdir(exist_ok=True)
 with open(t+'_cones.dat','w')as f:
  print(len(sets),file=f)
  for d in sets:
   F0=cache/(('_'.join(map(str,d))or'empty')+'.dat');K0=equations(d,H,A,I)
   if not F0.exists():
    inp=' '.join(map(str,[len(K0),*(x for r in K0 for x in r)]))+'\n';out=subprocess.run(['/tmp/ico_polar_dd'],input=inp,text=True,capture_output=True,check=True).stdout;tmp=F0.with_suffix('.'+str(__import__('os').getpid())+'.part');tmp.write_text(out);tmp.replace(F0)
   n,m,p,*r=map(int,F0.read_text().split());assert len(r)==len(set(r))==n and all(0<x<1<<30 for x in r);print(sum(1<<j for j in d),len(r),*r,file=f)
  print(*(sum(1<<i for i in range(30)if S[i][j]==O)for j in range(32)),file=f)
 print('complete all exact restricted cone data',stage,len(sets),flush=True)
if __name__=='__main__':make(int(sys.argv[1]))
