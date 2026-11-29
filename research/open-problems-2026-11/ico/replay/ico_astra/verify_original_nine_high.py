"""Reconstruct the true-failure contraction proof without template transfers, no orientation solver. From each original full nine-direction atlas row derive the rank-two carriers from independent 3-way signed brackets. A contraction on original nine rays or a virtual intersection of carrier planes can force a singleton, multiple conflicting antipodes, or a rank-three dependency containing an incompatible antipodal pair. Independently checks all candidate 43s; collects 42s for full native search."""
from itertools import combinations
from collections import Counter
from pathlib import Path
import sys,json
h=Path(__file__).resolve().parent;S=h/'nine_true_top';L0=h/'nine_allpure/byN'
def verify(m):
 f=(L0/f'n{m}.dat').read_text().splitlines();ids={int(l.split()[1])for l in f};R={i:list(map(int,k.split()[4:]))for i,k in enumerate((h/'nine_nondouble/charts.dat').open())if i in ids};assert all(len(v)==84 for v in R.values());T=list(combinations(range(9),3));cnt=Counter();op=[];witness={}
 for l in f:
  a,ix,_,_,k,n,ns,*cc=l.split();a,ix,n,ns=int(a),int(ix),int(n),int(ns);assert n==m and ns==11
  G=[i//2 for i,u in enumerate(k)for j in range(ord(u)-97)];C=[c for e in cc if(c:=int(e)).bit_count()<=3];assert len(C)==11 and all(c.bit_count()==3 for c in C);z=[frozenset(s)for s,v in zip(T,R[ix])if not v];carr=[]
  for c in C:
   s=frozenset(G[i]for i in range(11)if c&(1<<i));assert s in z
   U=set(s)
   for t in z:
    if len(s&t)>=2:U.update(t)
   carr.append(frozenset(U))
  rays=[]
  for i in range(9):
   s=tuple(j for j,k in enumerate(carr)if i not in k);rays.append((('source',i),set(s),set(s)))
  for p,q in combinations(set(carr),2):
   if p&q:continue
   near={i for i,t in enumerate(carr)if t!=p and t!=q};sure={i for i in near if carr[i]&p or carr[i]&q};rays.append((('meet',sorted(p),sorted(q)),near,sure))
  pairs=[];trip=[];found=None
  for x,U,D in rays:
   if len(U)==1 and D:found=('singleton',x,sorted(U));break
   if len(U)==2 and D:pairs.append((x,U))
   if len(U)==3 and U==D:trip.append((x,U))
  if not found:
   for (x,u),(y,v)in combinations(pairs,2):
    if len(u&v)==1:found=('two_antipodes_of_one',x,sorted(u),y,sorted(v));break
  if not found:
   for x,u in pairs:
    for y,v in trip:
     if u<=v:found=('antipodal_pair_inside_true_triple',x,sorted(u),y,sorted(v));break
    if found:break
  if found:cnt[found[0]]+=1;witness[a]=found
  else:op.append(a)
 (S/f'ind{m}_witness.json').write_text(json.dumps(witness,separators=(',',':'),sort_keys=True));print('PASS original nine-axis physical source stress,',len(f),'N=',m,'explicit necessary collision types',dict(cnt),'independent nonexcluded',len(op),flush=True)
 if m==43:assert not op
 return set(op)
if __name__=='__main__':
 from sympy import Matrix
 X=json.loads((h.parent/'ico_mining/ico_exact.json').read_text());fs=X['facets'];vs=X['vertices'];A=Matrix([[((1 if len(f)==3 else -1)if j in f else 0)for f in fs]for j in range(30)]);K=Matrix.hstack(*A.T.nullspace());p=[tuple(v)for v in K.tolist()];assert len(p[0])==5 and all(any(v)for v in p)
 sto={}
 for i,r in enumerate(p):
  q=next(x for x in r if x);ss=tuple(a/q for a in r);sto.setdefault(ss,[]).append(i)
 assert len(sto)==15 and all(len(x)==2 and all(vs[x[0]][j][k]==-vs[x[1]][j][k]for j in range(3)for k in range(2))for x in sto.values())
 print('PASS actual physical 30 stress columns nonzero; the fifteen projective pairs are exactly literal native antipodes.',flush=True);verify(43);op=verify(42)
 if '--native'in sys.argv:
  for n0 in (42,41):
   op=verify(41)if n0==41 else op;status=json.loads((S/f'status{n0}.json').read_text());needed={int(k)for k,s in status.items()if not s};assert op==needed
   hits={int(x[0].split('_')[1])for p in S.glob(f'actual{n0}_*.log')for l in p.open()if(x:=l.split())and x[-1]=='NONE'};print('N',n0,'full native complementary',len(needed&hits),'out of',len(needed),'remaining',len(needed-hits),flush=True);assert needed<=hits
