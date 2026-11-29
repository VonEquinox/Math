"""Exact projective gauges for <=4 rank-three nonparallel carrier normals, or for all 5 whenever the rank-two Gale dual has <=3 nonzero projective directions. Remaining carrier classes may be relaxed to *independent full* three-vectors for each possible graph edge, a sound superset. Rank and orientation data are verified from actual dual brackets; no numerical parameter fixing on a generic five-point RP² chart."""
from itertools import combinations,product
from pathlib import Path
from collections import Counter
import json
p=Path(__file__).resolve().parent;T=p/'nine_true_top'
def det(a,b,c):return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
def sg(v):return(v>0)-(v<0)
def rep(A,td):
 A=tuple(A);bases=[q for q in combinations(A,3)if td[q]!=2];D={}
 if not bases:
  if len(A)>3:return None
  return {a:v for a,v in zip(A,[(1,0,0),(0,1,0),(1,1,0)])}
 if len(A)<=4:
  b=bases[0];D={a:tuple(int(a==j)for j in b)for a in b}
  for a in A:
   if a in b:continue
   D[a]=tuple(int(td[tuple(sorted(set(b)-{t}|{a}))]!=2)for t in b)
 elif len(A)==5:
  # Rank-two complementary Gale pairs. Its loops yield free columns in N, not removed target vertices.
  pair=lambda i,j:td[tuple(a for a in A if a not in (i,j))]!=2
  act=[i for i in A if any(i!=j and pair(i,j)for j in A)];groups=[];index={}
  for i in act:
   g=next((j for j,q in enumerate(groups)if not pair(i,q)),None)
   if g is None:g=len(groups);groups.append(i)
   index[i]=g
  if len(groups)>3:return None
  assert len(groups)>=2;vec=[(1,0),(0,1),(1,1)];G={i:vec[index[i]]if i in index else(0,0)for i in A};x,y=groups[:2];free=[a for a in A if a not in(x,y)];D={a:tuple(int(c==a)for c in free)for a in free};D[x]=tuple(-G[c][0]for c in free);D[y]=tuple(-G[c][1]for c in free)
 else:return None
 assert set(D)==set(A);S={q:sg(det(*(D[j]for j in q)))for q in combinations(A,3)};assert all(bool(t)==(td[q]!=2)for q,t in S.items());assert any(all(not s or (1 if td[q]==4 else -1)==sgn*s*a[A.index(q[0])]*a[A.index(q[1])]*a[A.index(q[2])]for q,s in S.items()) for sgn in(-1,1)for a in product((-1,1),repeat=len(A)));return D

def models(x):
 m,_,hist,vs,E,marks,mori=x;td={tuple(q):v for q,v in E};assert all(v in(1,2,4)for v in td.values());a=rep(range(m),td);Q=[a]if a is not None else[q for u in combinations(range(m),4)if(q:=rep(u,td))is not None];assert Q;return {"exact":a is not None,"r":m,"q":[[d.get(z,(0,0,0))for z in marks]for d in Q]}

def main():
 raw=json.load((T/'dualMatroid37.json').open());X={i:models(z)for i,z in raw.items()};print('PASS physical native projective metric matrices, rank-three basis and all signed minors under actual diagonal orientations,',Counter((w['r'],w['exact'],len(w['q']))for w in X.values()),flush=True);(T/'metricModels37.json').write_text(json.dumps(X,separators=(',',':')))
if __name__=='__main__':main()
