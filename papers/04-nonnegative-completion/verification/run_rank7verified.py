#!/usr/bin/env python3
"""Replay the high-positive search for exactly 34 or 35 observations."""
import argparse,concurrent.futures,re,subprocess as sp,tempfile,os
from pathlib import Path
from math import comb
from verify_threshold6 import bounds
ROOT=Path(__file__).resolve().parent

def shard_jobs(m):
 cap=m-28
 dims=[(p,q) for p in range(8,m//2+1) for q in range(p,m//2+1) if comb(q,2)<=bounds(p,m,cap) and comb(p,2)<=bounds(q,m,cap)]
 assert max(q for p,q in dims)<=13
 jobs=[]
 for p,q in reversed(dims):
    div=6 if (p,q)==(8,8) and m==34 else 24 if (p,q)==(8,8) else 4 if (p,q)==(8,9) and m==35 else 2 if (p,q)==(8,9) else 1
    for i in range(div):jobs.append((p,q,i,div))
 return jobs

def symbolic_counts(log):
 return tuple(map(int,re.search(r'shapes (\d+) xor-signs (\d+) tree nodes (\d+) propagated complete (\d+) terminal (\d+)',log.read_text()).groups()))

def forest_counts(log):
 return tuple(map(int,re.search(r'shapes (\d+) parity (\d+) merge (\d+) elbow (\d+) forest (\d+) failed (\d+)',log.read_text()).groups()))

def doit(m,nworkers,out):
 cap=m-28
 jobs=shard_jobs(m)
 progs=[]
 for name in ['enumerate_rank7stream','universal_colors7','symbolic7','explicit7']:
    a=out/(name+'.bin');sp.run([os.environ.get('CXX','g++'),'-O3','-std=c++17',str(ROOT/(name+'.cpp')),'-o',str(a)],check=True);progs.append(str(a))
 def job(t):
  p,q,i,div=t;pref=out/f'{p}_{q}_{i}'
  ext=lambda s:Path(str(pref)+'.'+s)
  with ext('genlog').open('w') as a,ext('collog').open('w') as b,ext('sign').open('wb') as s:
   g=sp.Popen([progs[0],str(p),str(q),str(cap),str(m),str(i),str(div)],stdout=sp.PIPE,stderr=a)
   col=sp.Popen([progs[1],str(p),str(q),'7'],stdin=g.stdout,stdout=s,stderr=b);g.stdout.close()
   col_status=col.wait()
   gen_status=g.wait()
   assert col_status==gen_status==0
  with ext('sign').open('rb') as s,ext('symlog').open('w') as l,ext('residual').open('wb') as b:
   sp.run([progs[2],str(p),str(q)],stdin=s,stderr=l,stdout=b,check=True)
  with ext('residual').open('rb') as s,ext('signlog').open('w') as l,ext('fail').open('wb') as b:
   sp.run([progs[3],str(p),str(q)],stdin=s,stderr=l,stdout=b,check=True)
  N=int(re.search(r'parityorbits (\d+)',ext('genlog').read_text())[1])
  G,Tot,L=map(int,re.search(r'coloring: (\d+)/(\d+) remainder (\d+)',ext('collog').read_text()).groups())
  LH,raw,nodes,cmpl,res=symbolic_counts(ext('symlog'))
  sh,NA,MG,EL,FC,BAD=forest_counts(ext('signlog'))
  assert N==Tot==G+L and L==LH and res==NA==sh==FC
  assert MG==EL==BAD==0 and not ext('fail').stat().st_size
  counts=(N,L,raw,nodes,cmpl,res,FC)
  print(f'{p}x{q} {i}/{div}',*counts,flush=True)
  return counts
 with concurrent.futures.ThreadPoolExecutor(max_workers=nworkers) as pool:results=list(pool.map(job,jobs))
 sums=list(map(sum,zip(*results)))
 expected={
  34: [20_024_257,13_892,43_779_616_768,1,1,1],
  35: [92_573_609,1_099_467,28_460_809_406_464,23_651,21_881,21_881],
 }
 assert sums[:3]+sums[4:]==expected[m],sums
 print('COMPLETE: m=',m,'TOTAL orbit/remaining/xor-sign/node/complete/resid/forest',sums,flush=True)
if __name__=='__main__':
 if not __debug__:raise RuntimeError('Run with Python assertions enabled.')
 ap=argparse.ArgumentParser();ap.add_argument('m',type=int,choices=(34,35));ap.add_argument('--workers',type=int,default=4);ap.add_argument('--out',type=Path);o=ap.parse_args()
 if o.out:
  o.out.mkdir(exist_ok=False,parents=True);doit(o.m,o.workers,o.out)
 else:
  with tempfile.TemporaryDirectory() as tmp:doit(o.m,o.workers,Path(tmp))
