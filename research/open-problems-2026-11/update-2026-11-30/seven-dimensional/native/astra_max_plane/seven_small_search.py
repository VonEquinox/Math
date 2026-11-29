"""Constructive Cauchy-free symmetry-assisted search. Accept only an expanded 127-point native COVER; no infeasibility inferences."""
from seven_round_search_many import group
from functools import lru_cache
from pathlib import Path
from itertools import permutations
from collections import Counter
import numpy as np,json,sys,warnings,random
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore',message='Unrecognized options')
R=Path(__file__).parent
def getreps(hmin):
 f=(R/'seven_augmented_orbits.tsv').open();next(f)
 for l in f:
  den,s,size,w=l.rstrip().split('\t');a=tuple(map(int,s.split()));ts=Counter({0:1})
  for v in a:ts+=Counter({x+v:c for x,c in ts.items()})
  if ts[int(den)]//2>=hmin:yield int(den),a
def per(a):
 A=Counter(a);keys=tuple(A);v=[]
 def run():
  if len(v)==len(a):yield tuple(v);return
  for i in keys:
   if A[i]:
    A[i]-=1;v.append(i);yield from run();v.pop();A[i]+=1
 yield from run()
def main(g,k,m,hmin,time):
 G=group(g);points=set(range(1,128));ps=[]
 while points:
  s=min(points);ps.append(s);O={min(v:=sum(1<<p[i]for i in range(8)if s>>i&1),255^v)for p in G};points-=O
 patt=np.array([[(s>>i)&1 for i in range(8)]for s in ps],dtype='int16')
 A=[];O=[];L=[]
 for den,a in getreps(hmin):
  choices=set(per(a))
  while choices:
   x=min(choices);orb=sorted({tuple(x[i]for i in p)for p in G});choices-=set(orb)
   if len(orb)>m:continue
   Z=(patt@np.array(orb,dtype=np.int16).T==den).sum(axis=1);A.append(Z);O.append((den,orb));L.append(len(orb))
 A=np.vstack([np.array(A).T,L]);print('start',g,k,m,hmin,len(G),len(ps),len(L),flush=True)
 y=np.array([k]*len(ps)+[m]);up=np.array([float('inf')]*len(ps)+[m]);hi=np.array([m//v for v in L]); # repeated cuts cannot occur if m−1=f6(k)
 if k in [5,6,7,8,9,10,11,12,13,14,15]:
  f6={5:14,6:16,7:18,8:21,9:23,10:26,11:28,12:30,13:33,14:35,15:38}[k]
  for i,(d,o)in enumerate(O):
   if o[0].count(1)==2 and o[0].count(0)==6 and d==1:hi[i]=min(hi[i],m-f6)
 opt=milp(np.zeros(len(L)),integrality=np.ones(len(L)),bounds=Bounds(0,hi),constraints=LinearConstraint(A,y,up),options={'time_limit':time,'threads':1,'mip_rel_gap':1,'presolve':True,'random_seed':k+m})
 print('result',g,opt.status,opt.x is not None,flush=True)
 if opt.x is None:return
 x=np.rint(opt.x).astype('int64');assert np.all(A@x>=y)and (A@x)[-1]==m and min(x)>=0;C=[dict(den=d,normal=v[:7],mult=int(t))for (d,o),t in zip(O,x)if t for v in o]
 Z=[sum(z['mult'] for z in C if sum(c for i,c in enumerate(z['normal'])if s>>i&1)==z['den'])for s in range(128)];assert min(Z[1:])>=k and Z[0]==0 and sum(z['mult']for z in C)==m
 J=dict(n=7,k=k,m=m,group=g,planes=C);(R/'certificate_examples'/('small7_k%d_m%d.json'%(k,m))).write_text(json.dumps(J,separators=(',',':'))+'\n');print('YES',g,k,m,sorted(Counter(Z[1:]).items()),flush=True)
if __name__=='__main__':main(sys.argv[1],*map(int,sys.argv[2:]))
