'''Complete every positively homogenized 3×k grid to all possible further rows, using actual Q(phi) coordinates and common already-fixed column scales.'''
from gale_joint_witness import O
from construct_ico import U,mul,sub,add,sign
from reflection_search import vs,fs,F,G
from residual_screen import div
from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations,permutations
from fractions import Fraction
import json,sys
def ge(n):
 V=vs if n==30 else [tuple(div(x,F[f][1])for x in F[f][0])for f in fs];V=[p+(U,)for p in V];dpos={q:i for i,q in enumerate(V)}
 def da(a,b):return tuple(sub(x,y)for x,y in zip(a,b))
 def ad(a,b):return tuple(add(x,y)for x,y in zip(a,b))
 def sc(x,q):return tuple(mul(x,v)for v in q)
 def secondpair(u,v,d):
  # λ_v p_v−λ_u p_u=d ; subtract d_last * p_v to obtain λ_u*(p_v-p_u). 
  dp=da(V[v],V[u]);i=next(i for i,a in enumerate(dp)if a!=O);m=div(sub(d[i],mul(d[-1],V[v][i])),dp[i]);return (m,add(m,d[-1]))if sc(m,dp)==da(d,sc(d[-1],V[v])) else None
 def canon(rows):return min(tuple(sorted(zip(*(rows[i]for i in perm))))for perm in permutations(range(len(rows))))
 classes=defaultdict(set);W=json.loads((Path(__file__).parent/f'gale_affine_grids{n}.json').read_text());group=[g[32:]if n==30 else g[:32]for g in G]
 for w in W:
  if not w['homogeneous_additive']:continue
  G0=list(map(tuple,zip(*w['representative'])));k=len(G0[0]);L={int(v):tuple(map(Fraction,h))for v,h in w['scales'].items()};V0=[sc(L[v],V[v])for v in G0[0]];d=da(V0[1],V0[0]);free=set(range(n))-set(sum(G0,())); R=set()
  for u in free:
   for v in free-{u}:
    h=secondpair(u,v,d)
    if not h or min(map(sign,h))<=0:continue
    D=da(sc(h[0],V[u]),V0[0]);r=[]
    for a in V0:
     q=ad(D,a);l=q[-1]
     if sign(l)<=0:break
     p=tuple(div(x,l)for x in q);j=dpos.get(p,-1)
     if j not in free or j in r:break
     r.append(j)
    if len(r)==k:R.add(tuple(r))
  R=sorted(R)
  def rec(old,idx,used):
   rr=len(old)
   if rr>3:
    K=(rr,k);g=canon(old);classes[K].add(g)
   for i,r in enumerate(R[idx:],idx):
    if not(set(r)&used):rec(old+[r],i+1,used|set(r))
  rec(G0,0,set())
 out=[];ans={}
 for (m,k),Sr in sorted(classes.items()):
  S=set(Sr);os=[]
  while S:
   c=min(S);rr=tuple(zip(*c));orb={canon([tuple(g[v]for v in r)for r in rr])for g in group};S-=orb;os.append((len(orb),c));out.append({'rows':m,'cols':k,'orbit_size':len(orb),'representative':c})
  ans[m,k]=len(os)
 print(n,'H3,row,col exact homogeneous additive grid orbits with ≥4 rows,≥3 cols:',ans,flush=True);(Path(__file__).parent/f'gale_larger_grids{n}.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':ge(int(sys.argv[1]))
