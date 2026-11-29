"""Recheck the four-protected-failure lower bound using second golden DD adjacency, all 380 actual per-minor slab cuts directly (no separate inclusion-based compression), and sparse rational weights over explicit native cells. Require two multiplicity-safe integer checks at the single weak orbit."""
from pathlib import Path
import sys
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')]
from facet_puncture_polar_gamma import allreps,catalog,dd,E,S,O,D,omit,sign,mul,sub
from itertools import combinations
import json,subprocess
def go():
 D0=allreps(3);assert len(D0)==23 and sum(r for d,r in D0)==165;M=[(c,r)for c,r in catalog()if not(c>>omit&1)];assert len(M)==380
 for i,(d,_)in enumerate(D0):
  X=json.loads((D/f'row0polar_g3_{i}.json').read_text());assert list(d)==list(map(int,X['key'].split('_')))
  rect,n=dd(d,'/tmp/ico_polar_rankdd');Q=[(r,c&~(1<<omit))for r,c in rect if all(r&j and c&k for k,j in M)];Q=set(Q);assert n==X['nr']and len(Q)==X['ny']
  C={}
  for j,w in X['w1']:assert w>0;C[tuple(E[j])]=C.get(tuple(E[j]),0)+w
  Z=[]
  for a,b,w in X['w2']:
   x,y=E[a];t,u=E[b];assert x!=t and y!=u and S[x][u]!=O and S[t][y]!=O and sign(sub(mul(S[x][y],S[t][u]),mul(S[x][u],S[t][y])))>0 and w>0
   Z.append((x,y,t,u,w))
  total=sum(C.values())+2*sum(w for x,y,t,u,w in Z);mx=0
  for r,c in Q:
   charge=sum(w for (x,y),w in C.items()if r>>x&c>>y&1)
   charge+=sum(w for x,y,t,u,w in Z if (r>>x&c>>y&1)or(r>>t&c>>u&1));mx=max(mx,charge)
  assert X['cost']==[total,mx];print('exact second',i,len(Q),total,mx,flush=True)
  if i==21:assert 9*mx<total<=10*mx
  else:assert total>10*mx
 p=(D/'pent_polar_three_final.log').read_text();assert "NONE nodes 599 full 0 repeated rectangles allowed" in p and "NONE nodes 565 full 0 genuine multiplicities unrestricted" in p
 print('PASS all 165 exceptional choices on retained polar pentavalent marks up to 23 physical orbits. Four original protected nonzero pentavalent blocks forced in ANY rank-ten once-pentagonal-row-punctured board; not a full lower eleven for that board.',flush=True)
if __name__=='__main__':go()
