"""All possible incidence for 7 true vertices from a proper 7/8-vertex slice of simplex products.
No floating feasibility. Weak orders of up to six labelled numbers give every possible cut."""
from replay_common import *
import json
def vset(H,m,n):
 u=[(1<<(i//n))|(1<<(m+i%n))for i in range(m*n)]
 r=[v for z,v in zip(H,u)if not z]
 if min(H)!=-1 or max(H)!=1:return []
 for i,j in combinations(range(len(H)),2):
  if H[i]*H[j]==-1 and (i//n==j//n or i%n==j%n):r.append(u[i]|u[j])
 assert len(set(r))==len(r)
 return sorted(r)
def canon(F,n):
 sizes=defaultdict(list)
 for a in F:sizes[a.bit_count()].append(a)
 def ident(a):
  C=tuple(sorted(mask(j for j,f in enumerate(a)if f>>i&1)for i in range(n)))
  return C
 return min(ident(sum(x,()))for x in product(*(permutations(sizes[k])for k in sorted(sizes))))
def weak(m,n):
 H=set()
 for L in permutations(range(m+n)):
  for a in range(1<<(m+n-1)):
   z=[0]*(m+n);v=0
   for j,i in enumerate(L):
    z[i]=v;v+=a>>j&1
   H.add(tuple((z[i]>z[j])-(z[i]<z[j])for i in range(m)for j in range(m,m+n)))
 return H
all0=[]
for m,n in ((2,4),(3,3)):
 facT={7:{},8:{}}
 for H in weak(m,n):
  Q=vset(H,m,n);k=len(Q)
  if k not in facT:continue
  F=tuple(mask(j for j,a in enumerate(Q)if not(a>>i&1))for i in range(6))
  # k >= 7 -> at least 6 facets by Euler; all coordinate masks are actual, distinct facets.
  assert len(set(F))==6 and min(f.bit_count()for f in F)>=3
  T=canon(F,k)
  facT[k].setdefault(T,(Q,F,H))
 T=facT[7].copy();M0={}
 for z,(Q,F,H)in facT[7].items():M0[7,z]=(Q,F,7,H)
 for z,(Q,F,H)in facT[8].items():
  for e in range(8):
   # Don't equate charts when extra vertex lies on different coordinate faces.
   a=tuple(sum(1<<j for j,f in enumerate(F)if f>>i&1)for i in range(8))
   v=[q for i,q in enumerate(a)if i!=e]+[a[e]]
   F1=[mask(i for i,z in enumerate(v)if z>>j&1)for j in range(6)]
   G=[f&127 for f in F1]
   g0=[f>>7 for f in F1]
   grp=defaultdict(list)
   for i,f in enumerate(G):grp[(f.bit_count(),g0[i])].append(i)
   def ident(L):
    a=tuple(sorted(mask(j for j,l in enumerate(L)if G[l]>>i&1)for i in range(7)))
    return a+(mask(j for j,l in enumerate(L)if g0[l]),)
   zz=min(ident(sum(L,()))for L in product(*(permutations(grp[k])for k in sorted(grp))))
   M0.setdefault((8,zz),(Q,F,e,H))
 print('pure product',m,n,'7/8 unmarked types',[(k,len(d))for k,d in facT.items()],'marked types',Counter(k for k,T in M0),flush=True)
 for (k,T),(Q,F,e,H) in M0.items():
  whole=[i for i in range(k)if i!=e]+([e]if k==8 else [])
  f2=[mask(i for i,j in enumerate(whole)if f>>j&1)for f in F]
  a2=[Q[j]for j in whole]
  all0.append((m,k,f2,a2,H))
(P/'t11_seven_source_charts.json').write_text(json.dumps(all0,separators=(',',':'))+'\n')
