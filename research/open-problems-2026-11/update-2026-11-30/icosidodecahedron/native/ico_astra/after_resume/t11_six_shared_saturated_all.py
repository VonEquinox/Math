"""Saturating six genuinely shared calibrated shapes on seven native columns."""
from q16_beta_forms import actual,SS
from real_rays import *
from collections import Counter
import json,tempfile,subprocess,sys
A=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
T=[m for m in range(1,4096)if sum((s&m)==m for s in SS)>1];assert len(T)==62
R0,_,_,_=actual()
RP=[sum(1<<j for j,x in enumerate(r)if x!=O)for r in R0]
def sor(s):
 a=0
 for i in range(12):
  if s>>i&1:a|=RP[i]
 return a
rr=list(map(sor,T)); J=[tuple(i for i in range(12)if s>>i&1)for s in SS]
ob=[tuple(sum(1<<j for j,s in enumerate(SS)if s&m==m and m>>J[j][k]&1)for k in range(4))for m in T]
if __name__=='__main__':
 with tempfile.TemporaryDirectory(prefix='ico11six_')as d:
  exe=Path(d)/'go'
  subprocess.run(['g++','-O3','-march=native',P/'t11_six_shared_saturated_all.cpp','-o',exe],check=True)
  t=' '.join(map(str,[len(T),*(v for z in A for v in z),*(v for i,q in enumerate(ob)for v in (rr[i],*q))]))+'\n'
  f=P/'t11_six_shared_saturated_all.dat'
  with f.open('w')as a:
   p=subprocess.run([exe],input=t,text=True,stdout=a,check=True)
  S={};M=Counter()
  for r in f.read_text().splitlines():
   e,*t=map(int,r.split());S.setdefault(e,[]).append(tuple(t));M[len(S[e])]+=1
  print('real saturation and pure cycle masks',len(S),'total layouts',sum(map(len,S.values())),flush=True)
