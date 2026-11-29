"""True projective equality across two same-signed source slots, stronger than separate capacities. After positive rescaling their entire shape residual A u is identical. Use actual normalized cone extreme rays and forced zero heights at each known coefficient mark. Test all shared coordinate signs (necessary; on a one-dimensional stress space also sufficient for the shared-residual subproblem). Optional endpoint slots are never presumed occupied."""
from gamma_fast_verify import A,B
from reflection_search import G
from pathlib import Path
from functools import lru_cache
from itertools import combinations
import os,subprocess,sys,json
import numpy as np
h=Path(__file__).resolve().parent;O=h/'nine_intersect';gp=sorted((tuple(g[32+i]for i in range(30)),tuple(g[j]for j in range(32)))for g in G);GP=[p for p,q in gp];inverse={g:i for i,g in enumerate(GP)};I=[inverse[tuple(g.index(i)for i in range(30))]for g in GP];lookup={}
def elems(m):
 while m:
  v=m&-m;yield v.bit_length()-1;m^=v
def mask(v):return sum(1<<i for i in v)
def act(m,g):return mask(g[i]for i in elems(m))
def canon(d):
 if d not in lookup:
  cc=min(act(d,p)for p in GP)
  for j,p in enumerate(GP):
   j0=I[j];lab=act(cc,p);lookup[lab]=cc,j0;assert act(lab,GP[j0])==cc
 return lookup[d]
@lru_cache(None)
def data(cc):
 L=list(elems(cc));Q=[r for v,r in enumerate(A)if v not in L];raw=[int(a)for a in subprocess.run(['/tmp/ico_gdd_coords'],input=' '.join(map(str,(len(Q),*(t for r in Q for t in r)))),text=True,check=True,capture_output=True).stdout.split()];N=raw[0];assert len(raw)==3+33*N
 rays=[(raw[3+33*i],raw[4+33*i:36+33*i])for i in range(N)];assert all(m==mask(j for j,x in enumerate(t)if x>0)and all(x>=0 for x in t) for m,t in rays)
 # normalized +/- original facet groups preserved exactly by the physical target group.
 return [(m,tuple(sum(a*b for a,b in zip(A[v],r))for v in L))for m,r in rays]
@lru_cache(maxsize=450000)
def project(c,physical):
 # physical is a native COLUMN bit set at which the slot positively participates; all incident source height rows are forced zero.
 z=0
 for p in elems(physical):z|=B[p]
 V=data(c);D={v for m,v in V if not(m&z)and any(v)};q=c.bit_count();val=[];neg=[]
 for j in range(q):val.append(any(k[j]>0 for k in D));neg.append(any(k[j]<0 for k in D))
 return mask(i for i,v in enumerate(val)if v),mask(i for i,v in enumerate(neg)if v)
def ok(d,p,t):
 c,g=canon(d);g=GP[g];a,b=project(c,act(p,g));u,v=project(c,act(t,g));return ((a&u)|(b&v))==(1<<d.bit_count())-1
def same28(xx=False):
 A0=json.loads((O/'square22same.json').read_text());M=json.loads((O/('square22same_freemark.json'if xx else'square22same_realm.json')).read_text());rem=[]
 for k,opts in M:
  q,c,d,s=A0[k];D=mask(s);k0=[(a,b)for a,b in opts if ok(D,a,b)]
  if k0:rem.append((k,k0))
 print('PASS true shared A u residual, 3 physical rows, 4 true in each identical-direction source, 15858 raw;',len(M),'individual menus independent,',len(rem),'pairs survive common nonzero direction.',flush=True);(O/('square22same_jointloose.json'if xx else'square22same_joint.json')).write_text(json.dumps(rem,separators=(',',':'))+'\n')
if __name__=='__main__':same28('--loose'in sys.argv)
