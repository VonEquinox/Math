"""Positive search for 18 true noncut hyperplanes covering the 7-cube sixfold. Native final verification only."""
from pathlib import Path
import numpy as np,sys,itertools,json,warnings
from collections import Counter
from scipy.optimize import Bounds,LinearConstraint,milp,linprog
from seven_round_search_many import group
P=Path(__file__).parent;warnings.filterwarnings('ignore')
def read(mins):
 C=[]
 for l in (P/'seven_augmented_orbits.tsv').read_text().splitlines()[1:]:
  d,v,*_=l.split('\t');v=tuple(map(int,v.split()));d=int(d);z=[0]
  for y in v[:7]:z+=[x+y for x in z]
  n=z.count(d)
  if mins<=n<64:C.append((d,v))
 return C
def go(name,k,m,rmin,sec):
 G=group(name);q=set(range(1,128));I=[]
 while q:
  s=min(q);I.append(s);q-={min(u:=sum(1<<p[j]for j in range(8)if s>>j&1),255^u)for p in G}
 B=[];O=[];I0=np.array([[(s>>i)&1 for i in range(8)]for s in I],dtype=int)
 for d,v in read(rmin):
  S=set(itertools.permutations(v))
  while S:
   a=S.pop();W={tuple(a[i]for i in p)for p in G};S-=W
   if len(W)>m:continue
   W=sorted(W);x=(I0@np.array(W).T==d).sum(axis=1);B.append([*x,len(W)]);O.append((d,W))
 if not B:return
 Z=np.array(B).T;lo=np.array([k]*len(I)+[m]);hi=np.array([np.inf]*len(I)+[m]);r=milp(np.zeros(Z.shape[1]),integrality=np.ones(Z.shape[1]),bounds=Bounds(0,m//Z[-1]),constraints=LinearConstraint(Z,lo,hi),options=dict(time_limit=sec,threads=1,mip_rel_gap=1.));print(name,k,m,rmin,'status',r.status,'size',Z.shape,flush=True)
 if r.x is None:return
 t=np.rint(r.x).astype(int);Y=[dict(den=d,normal=a[:7],mult=int(w))for w,(d,W)in zip(t,O)if w for a in W];h={s:sum(y['mult']for y in Y if sum(x for j,x in enumerate(y['normal'])if s>>j&1)==y['den'])for s in range(128)};assert h[0]==0 and min(list(h.values())[1:])>=k and sum(o['mult']for o in Y)==m
 J=dict(n=7,k=k,m=m,group=name,planes=Y);f=P/'certificate_examples'/f'noncut7_k{k}_m{m}_{name}.json';f.write_text(json.dumps(J,separators=(',',':'))+'\n');print('YES',name,Counter(list(h.values())[1:]),flush=True);return True
if __name__=='__main__':
 for g in sys.argv[1].split(','):
  if go(g,*map(int,sys.argv[2:])):break
