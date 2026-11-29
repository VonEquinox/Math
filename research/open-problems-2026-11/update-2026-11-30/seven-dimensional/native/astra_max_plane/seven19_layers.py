from itertools import combinations,combinations_with_replacement
from collections import Counter
from pathlib import Path
from math import comb
import sys
P=Path(__file__).parent;W=(660,5,184,243);N=(8,28,56,35);base=(2,12,30,20)
def signatures():
 H={}
 funcs=[tuple(map(int,l.split()))[:9]for l in (P/'seven_augmented_orbits.tsv').read_text().splitlines()[1:]]
 for d,*a in funcs+[(2,0,0,0,0,0,1,1,2)]:
  if a==[0]*6+[1,1]:continue
  s=[0]*4;z=[0]*128
  for x in range(1,128):
   z[x]=z[x&(x-1)]+a[(x&-x).bit_length()-1]
   if z[x]==d:s[min(x.bit_count(),8-x.bit_count())-1]+=1
  H.setdefault(tuple(s),[]).append((d,*a))
 return H
def solve(p,H,allout=None):
 t=19-p;need=tuple(7*x-p*y for x,y in zip(N,base));D=8820*t-sum(v*w for v,w in zip(need,W));T=sorted([s for s in H if (df:=8820-sum(q*w for q,w in zip(W,s)))<=D],key=lambda s:(sum(q*w for q,w in zip(W,s)),s));assert all(8820>=sum(q*w for q,w in zip(W,s))for s in H);print('cuts',p,'budget',D,'signatures',len(T),'near-orbits',sum(len(H[z])for z in T),flush=True)
 I=tuple(8820-sum(q*w for q,w in zip(W,s))for s in T);trials=surv=0;progress=Counter();samples=[]
 def find(j,r,S,d,ct):
  nonlocal trials,surv
  if j==len(T)-1:
   if I[j]*r>d:return
   trials+=1;ss=tuple(v+r*w-u for v,u,w in zip(S,need,T[j]))
   if min(ss)>=0:
    surv+=1;progress[sum(ss)]+=1
    if allout is not None:allout.append(([(T[i],n)for i,n in enumerate(ct+(r,))if n],ss))
    if len(samples)<5:samples.append((ct+(r,),ss))
   return
  # componentwise envelopes for future layers, exact prune only
  if any(v+r*w<u for v,u,w in zip(S,need,maximum[j])):return
  for n in range(min(r,d//I[j]) + 1 if I[j] else r+1):find(j+1,r-n,tuple(v+n*w for v,w in zip(S,T[j])),d-n*I[j],ct+(n,))
 maximum=[tuple(map(max,zip(*T[j:])))for j in range(len(T))];find(0,t,(0,0,0,0),D,());print('checked',trials,'feasible',surv,'excess',sorted(progress.items()),'examples',samples,flush=True)
if __name__=='__main__':
 H=signatures()
 for p in sys.argv[1:]:solve(int(p),H)
