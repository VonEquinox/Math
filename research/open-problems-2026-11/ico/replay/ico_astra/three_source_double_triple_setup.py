"""Exhaust every three-row genuine cross-shore configuration containing two full triple columns (up to row permutation, physical H3 and projective gauge), then compute the full finite family of all simultaneously legal >=2-hit columns and all singletons."""
from itertools import combinations
from functools import lru_cache
from collections import Counter
from pathlib import Path
import json,inspect
from original16_direct_geometry import build
from original16_exact_finish import P,E,st,minus,plus,ray,val,mul,div,sub,sumq,sign,Q,O
h=Path(__file__).resolve().parent
def go():
 s=inspect.getsource(build).split(' assert Counter(map(len,T.values()))')[0]+' return V,T\n';ns={};exec(s,build.__globals__,ns);_,T0=ns['build'](h)
 def nrm(v):
  a=next(w for w in v if w!=O);return tuple(div(k,a)for k in v)
 T={nrm(tuple((Q(a),Q(b))for a,b in k)):E for k,E in T0.items()};assert len(T)==2237
 seedpath=h/'original17_many_native/seeds3';lines=seedpath.read_text().splitlines();a=[list(map(int,g.split()))for g in lines[2:]];G=set(tuple(sorted(zip(w[::2],w[1::2])))for w in a);assert len(G)==104
 fix={nrm(x):i for i,x in enumerate(P)};IC=[[j for j,L in enumerate(E)if sumq(mul(a,b)for a,b in zip(L,x))==O]for x in P];assert set(map(len,IC))=={4}
 tab=[];H=Counter()
 for root in sorted(G):
  cols,A=st(*zip(*root));assert len(A)==3 and len(cols)==2
  W={};rows=[[sumq(map(mul,F,a))for F in E]for a in A]
  one={v for v,ic in enumerate(IC)if any(all(sign(sub(rows[l][f],rows[i][f]))>=0 for f in ic for l in range(3))for i in range(3))}
  for i,j in combinations(range(3),2):
   d=minus(A[i],A[j]);edges=T[nrm(d)]
   for x,y in edges:
    for x0,y0 in[(x,y),(y,x)]:
     z,err=ray(d,x0,y0)
     if err:continue
     b=minus(z,A[i]);cells=tuple(plus(b,u)for u in A)
     if not all(map(val,cells)):continue
     hits=frozenset(fix[nrm(k)]for k in cells if nrm(k)in fix)
     assert 2<=len(hits)<=3 and hits<=one
     W[b]=hits
  for b,M in zip(cols,zip(*root)):assert W[b]==frozenset(M)
  MH=set(W.values());rows0=tuple(sorted(sum(1<<t for t in e)for e in MH));assert len(rows0)==len(set(rows0))
  tab.append((sorted(root),sorted(one),rows0));H[len(one),len(rows0),sum(len(t)==3 for t in MH)]+=1
 print('PASS all104 native K3,2 anchor arrangements from624 ordered seeds; all simultaneous >=2 native contact columns and all tangent-eligible singleton natives computed exactly.',sorted(H.items()),flush=True)
 (h/'three_source_double_triple_setup.json').write_text(json.dumps(tab,separators=(',',':'))+'\n')
 (h/'three_source_double_triple_setup.dat').write_text('\n'.join(' '.join(map(str,[i,len(o),len(m),*m]))for i,(r,o,m)in enumerate(tab))+'\n')
if __name__=='__main__':go()
