"""Candidate noncut catalogue for G(5)=13: integer projection-weights on every partition lattice of the seven vertex labels, and all true maximal 6D traces. No hypothetical 13-cover assumed symmetric."""
import numpy as np,sys,json
from itertools import combinations,permutations,product
from collections import Counter
from pathlib import Path
p=Path(__file__).resolve().parent;o=Path(sys.argv[2]).resolve();o.mkdir(exist_ok=True)
D=sorted(int(s)<<1 for s in Path(sys.argv[1]).read_text().splitlines());assert len(D)==223559
E=list(combinations(range(7),2));M=[sum(1<<v for v in range(1,64)if ((v>>i)^(v>>j))&1)for i,j in E];M_=set(M);col=np.array([m for m in D if m not in M_],dtype=np.uint64);assert len(col)==223538
V=range(1,64);WG={1:[0,60],2:[0,30,30],3:[0,20,10,20],4:[0,15,5,5,15],5:[0,12,3,2,3,12],6:[0,10,2,1,1,2,10]};H=[0,60,90,110,125,137,147];f=[0,5,8,10,11,13,14]
def prt(L):
 if len(L)==7:yield list(L);return
 for i in range(1+max(L)+1):yield from prt(L+[i])
part=[];SS=0
for L in prt([0]):
 n=max(L);N=n+1
 if n<1:continue
 rows=[v for v in V if all(((v>>i)^(v>>j))&1==0 for i,j in E if L[i]==L[j])]
 assert len(rows)==(1<<n)-1
 def z(v):return sum((v>>L.index(j))&1 for j in range(N))
 holes=3 in rows;qs=min(z(3),N-z(3))if holes else 0;ware=WG[n][z(3)]if holes else 0
 if holes and qs==1:bound=f[n-1]
 elif holes:bound=max(f[n-1],(5*(H[n]-ware)+59)//60)
 else:bound=f[n]
 good=[v for v in rows if v!=3];reach=sum(1<<v for v in good);layers={w:sum(1<<v for v in good if WG[n][z(v)]==w)for w in set(WG[n])-{0}}
 part.append((n,reach,bound,layers));SS+=1
assert SS==876
def wt(mask,W):return sum(w*(mask&t).bit_count()for w,t in W.items())
def vwt(m,W):return sum(w*np.bitwise_count(m&np.uint64(t)).astype(np.int16) for w,t in W.items())
z=lambda v:min(v.bit_count(),7-v.bit_count());MM=lambda v: v if v.bit_count()<=3 else 127^v
A=sum(1<<v for v in V if v!=3);w0={v:sum(1<<s for s in V if s!=3 and z(s)==w) for w,v in [(1,10),(2,2),(3,1)]};defs=[(0,1,4),(0,2,2),(0,3,2),(1,0,5),(1,1,1),(1,2,3),(2,1,4)]
cs={w:sum(1<<v for v in V if any(x==w and(MM(v)&3).bit_count()==aa and(MM(v)&124).bit_count()==bb for aa,bb,x in defs)) for aa,bb,w in defs};assert sum(w*t.bit_count()for w,t in cs.items())==160 and max(vwt(col,cs))==60
assert all(wt(m,cs)==80 for m in M);col.tofile(o/'noncut.u64')
# 10 BB edges simple: contracting a BB edge produces a 5D marked pair, hence >=12 remaining; AA multiplicity at most 2 as marked singleton 5D has >=11. Any AB cut would leave fewer than f(5,5)=13, since hole falls outside its five-dimensional homogeneous base.
BB=list(combinations(range(2,7),2));done=set();G=[];records=[]
for g in range(1024):
 if g in done:continue
 regs={sum(1<<BB.index(tuple(sorted((pg[i-2],pg[j-2]))))for t,(i,j)in enumerate(BB)if g>>t&1)for pg in permutations(range(2,7))};done.update(regs)
 for aa in range(3):
  op=[E.index((0,1))]*aa+[E.index(e)for j,e in enumerate(BB)if g>>j&1];n=len(op);R=13-n;labels=[M[j]for j in op];idx=len(records);record=[idx,g,aa,n,len(regs)]
  if n<2:records.append(record+['strict global odd-cut capacity',0]);continue
  needs=[max(0,5-sum((m>>v)&1 for m in labels))if v not in (0,3)else 0 for v in range(64)]
  Rg=[];bad=[];new=[]
  for dim,reach,b,w in part:
   ech=sum(bool(m&reach)for m in labels);rem=b-ech
   if rem>R:bad.append((dim,b,ech))
   wanted=sum(needs[v]*u for u,mask in w.items()for v in V if mask>>v&1);th=wanted-60*(R-1)
   if th>0:new.append((th,w))
   if rem==R and R>0:Rg.append(reach)
  if bad:records.append(record+['partition',0]);continue
  J=np.arange(len(col),dtype=np.int32)
  # Every noncut row maximal has <=24 points; the puncture-specific cut dual scores <=60. Pointwise deficits can only increase the weighted demand versus unclipped expression.
  act=sum(1<<i for i,u in enumerate(needs)if u);th=sum(needs)-24*(R-1)
  if th>0:J=J[np.bitwise_count(col[J]&np.uint64(act))>=th]
  TR=sum(needs[i]*w for w,mask in cs.items()for i in V if mask>>i&1)-60*(R-1)
  if TR>0:J=J[vwt(col[J],{w:a&act for w,a in cs.items()})>=TR]
  for flat in sorted(set(Rg),key=int.bit_count):
   if not len(J):break
   J=J[(col[J]&np.uint64(flat))!=0]
  cond=list({(th,tuple(sorted(w.items())))for th,w in new})
  for th,w in sorted(cond,key=lambda z:-z[0]):
   if not len(J):break
   J=J[vwt(col[J],dict(w))>=th]
  if R and not len(J):records.append(record+['root integer filter',0]);continue
  reachable=set(map(int,col[J]));miss=any(needs[v] and not any(s>>v&1 for s in reachable)for v in V)
  if miss:records.append(record+['unreachable',len(J)]);continue
  J.tofile(o/f'{idx}.i32');(o/f'{idx}.json').write_text(json.dumps(dict(index=idx,r=R,graph=g,aa=aa,cuts=labels,needs=needs)));records.append(record+['retain',len(J)]);print('retain',idx,g,aa,n,len(J),flush=True)
assert len(records)==102
(o/'graphs.json').write_text(json.dumps(records));print('graph roots',len(records),Counter(r[-2]for r in records),'labelled total',sum(r[4]for r in records),flush=True)
