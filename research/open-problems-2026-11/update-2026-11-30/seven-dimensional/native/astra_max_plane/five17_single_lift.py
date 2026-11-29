"""Can *any* raw 5D six-cut 17-plane seven-cover occur as the contraction of an arbitrary real 6D 18-plane seven-cover? A raw full-dimensional trace fixes all but one scalar in each parent. Off the marked cut we need six on 32 labelled Boolean points. Explore complete ratio orbits, prices and/or native upper certificates; skips/timeout do not imply impossibility."""
from pathlib import Path
from itertools import permutations
from collections import Counter
from functools import cache
import json,gzip,sys,time,os
import numpy as np
from five17_raw_template_library import get0,P
from seven19_orbit_integer import solve
from seven19_orbit_proof import test
def systems():
 L,raw=get0();idx={h:i for i,h in enumerate(L)};base={*range(6)};chosen=raw[0]
 # Work with all marked configurations modulo S6: first put the merged block at label 5, then quotient by the other 5 labels.
 W=[]
 for p in permutations(range(5)):
  p=list(p)+[5];W.append(np.array([idx[(d,*[v[j]for j in p])]for d,*v in L],dtype=np.uint8))
 tr=set(a.tobytes()for a in raw);RR=[]
 while tr:
  t=min(tr);v=np.frombuffer(t,dtype=np.uint8);o={np.sort(w[v]).tobytes()for w in W};tr-=o;RR.append((v.tolist(),len(o)))
 assert sum(j for i,j in RR)==46080;return L,RR
def make(L,t):
 a=np.array([[s>>i&1 for i in range(5)]for s in range(32)],dtype=int);G={};par={}
 for j in t:
  d,*v=L[j];z=a@v[:5];vl=sorted(set(z));G[str(j)]=[(z==k).astype(int).tolist()for k in vl];par[j]=[d-k for k in vl]
 return dict(options=G,profiles=[([] ,[(j,1)for j in t])],layers=[],target=[6]*32),par
def run(dst,sec):
 L,tt=systems();print('all marked orbit reps',len(tt),'lab',sum(s for l,s in tt),flush=True);dst=Path(dst);dst.mkdir(exist_ok=True,parents=True);rr=Counter()
 for j,(t,o)in enumerate(tt):
  J,par=make(L,t);p=dst/f'case{j:04d}.json'
  if p.exists():continue
  z=solve(J,0,time.monotonic()+sec);rr[z['st']]+=1;p.write_text(json.dumps(z,separators=(',',':')))
  if z['st']=='yes':
   P0=[(k,v)for k in t for v in par[k]];S=[[1,0,0,0,0,0,1,1]];orig=[]
   for i,q in z['wit']:
    k,b=P0[i];d,*v=L[k];orig.append(k);S.append([d,*v[:5],b,v[5]-b])
   assert len(S)==18 and sorted(orig)==sorted(t);h=[sum(sum(v[i]for i in range(7)if s>>i&1)==d for d,*v in S)for s in range(1,64)];assert min(h)>=7;print('NATIVE LIFT',j,len(tt),Counter(h),flush=True);(P/'certificate_examples'/'five17_sixcuts_lift_yes.json').write_text(json.dumps(S)+'\n');break
  if j%30==0:print(j,dict(rr),flush=True)
 print('summary',rr,flush=True)
if __name__=='__main__':run(sys.argv[1],float(sys.argv[2]))
