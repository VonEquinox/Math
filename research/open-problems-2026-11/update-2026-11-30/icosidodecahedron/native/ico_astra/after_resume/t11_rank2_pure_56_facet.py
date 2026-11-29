"""2x3 proper 5-saturation (+ a fully direct calibrated 2x3 of six) in original t11,s2."""
from real_rays import *
from original_eleven_cone_game import A
from native_global_balance_joint_exact import Gp
from itertools import combinations
from collections import Counter
import json
S=data0()[0];Scol=list(zip(*S));basis=ref(Scol)[0];V=[tuple(v[k]for k in basis)for v in Scol];ONE=(Q(1),Q(0))
def ii(x):return [i for i in range(x.bit_length())if x>>i&1]
def im(x,p):return sum(1<<p[i]for i in ii(x))
def dot(v,w):return sumq(mul(a,b)for a,b in zip(v,w))
def mm(X):return sum(1<<i for i in X)
SR=[mm([i for i,x in enumerate(v)if x!=O])for v in Scol]
Pj=[mm([i for i,x in enumerate(a)if x>0])for a in A];Nj=[mm([i for i,x in enumerate(a)if x<0])for a in A]
F6=sorted({mm(j)for j,w in json.loads((P/'t11_grid_all_direct_six_pure.json').read_text())})
F5=json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text())['5']
Gp=tuple(tuple(g)for g,f in Gp)
ALL=(1<<32)-1
all0=Counter();live=[]
for f in F5:
 if f!=min(im(f,p)for p in Gp):continue
 stab=tuple(p for p in Gp if im(f,p)==f)
 J=ii(f);p=ref([V[j]for j in J])[0];assert len(p)==3
 W=[tuple(V[j][i]for i in p)for j in J];F=[];R=[];ed=[]
 for a,b in combinations(range(5),2):
  c=ker([W[a],W[b]]);assert len(c)==1
  h=[dot(c[0],w)for w in W]
  if {sign(v)for v in h}=={0,-1,1}:continue
  h=[div(x,next(y for y in h if y!=O))for x in h];assert all(sign(v)>=0 for v in h)
  ed.append((J[a],J[b]));r=ALL
  for j,v in zip(J,h):
   if v!=O:r&=SR[j]
  R.append(r);F.append(h)
 assert len(F)==5
 print('pure five orbit',f,J,'orbit',len(Gp)//len(stab),'facets',ed,flush=True)
 for d in F6:
  if d&f or d!=min(im(d,p)for p in stab):continue
  all0['pair orbits']+=1
  B=[]
  for h in R:
   old=h^1
   while old!=h:
    old=h
    for j in ii(((1<<30)-1)^d):
     if not h&Pj[j]:h&=~Nj[j]
     if not h&Nj[j]:h&=~Pj[j]
   B.append(h)
  if not all(all(h&(Pj[j]|Nj[j])for j in ii(d))for h in B):continue
  all0['after exact zero-row trim']+=1
  for r in range(32):
   allowed=[h for k,h in enumerate(F)if B[k]>>r&1];M=[S[r][j]for j in J]
   if all(v==O for v in M):continue
   poss=False
   for k in range(1,min(3,len(allowed))+1):
    for T in combinations(allowed,k):
     p,L=ref([(*x,y)for x,y in zip(zip(*T),M)])
     if p==list(range(k))and all(sign(h[-1])>=0 for h in L[:k]):
      poss=True;break
    if poss:break
   if not poss:
    all0['one true row cone fails']+=1;break
  else:live.append((f,d,B))
print('exact rank-four proper five-facet slots against direct six',dict(all0),'live',len(live),live[:20],flush=True)
(P/'t11_rank2_pure_56_facet_candidates.json').write_text(json.dumps(live,separators=(',',':'))+'\n')
