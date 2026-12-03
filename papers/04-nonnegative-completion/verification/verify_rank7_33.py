#!/usr/bin/env python3
"""From-scratch 33-observation K7 test. A zero-failure run plus documented eliminations is a certificate."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
from math import comb
from verify_threshold6 import bounds
import os,re
def main():
 if not __debug__:
  raise RuntimeError("Run with Python assertions enabled.")
 src=Path(__file__).resolve().parent
 with TemporaryDirectory() as t:
  d=Path(t);exes=[]
  for name in ['enumerate_rank7fast','universal_colors7','sign7low']:
   out=d/name
   run([os.environ.get('CXX','g++'),'-O3','-std=c++17',str(src/(name+'.cpp')),'-o',str(out)],check=True)
   exes.append(out)
  m=33;cap=5
  dims=[(p,q) for p in range(8,m//2+1) for q in range(p,m//2+1) if comb(q,2)<=bounds(p,m,cap) and comb(p,2)<=bounds(q,m,cap)]
  assert dims==[(8,8),(8,9),(8,10),(8,11),(9,9),(9,10),(10,10)]
  counts=[]
  for p,q in dims:
   a=run([exes[0],str(p),str(q),str(cap),str(m)],capture_output=True,check=True)
   ag=a.stderr.decode().strip();n=int(re.search(r'parityorbits (\d+)',ag)[1]);assert n==len(a.stdout.splitlines())
   print(ag,flush=True)
   b=run([exes[1],str(p),str(q),'7'],input=a.stdout,capture_output=True,check=True)
   bs=b.stderr.decode().strip();g,tot,rem=map(int,re.search(r'coloring: (\d+)/(\d+) remainder (\d+)',bs).groups());print(bs,flush=True)
   assert g+rem==tot==n and rem==len(b.stdout.splitlines())
   c=run([exes[2],str(p),str(q)],input=b.stdout,capture_output=True,check=True)
   cs=c.stderr.decode().strip();z,na,ng,ne,nf,fail=map(int,re.search(r'shapes (\d+) parity (\d+) merge (\d+) elbow (\d+) forest (\d+) failed (\d+)',cs).groups())
   print(cs,flush=True);assert z==rem and ng+ne+nf==na and not fail and not c.stdout
   counts.append((p,q,n,rem,na,ng,ne,nf))
  assert [a[2] for a in counts]==[1294239,7290,0,0,2,0,0] and all(a[3]==0 for a in counts)
  print('ACCEPTED: 33 cells have a rank-seven completion; counts:',counts)
if __name__=='__main__':main()
