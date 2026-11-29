from itertools import combinations,combinations_with_replacement,product
from collections import Counter
from functools import lru_cache
from pathlib import Path
from json import loads,dumps
p=Path(__file__).resolve().parent;I=range(7);P=list(combinations(I,2));T=list(combinations(I,3));S=[(i,)for i in I]+P+T;Q=list(combinations(I,4));H=[list(map(int,l.split()[1:]))for l in(p.parent.parent/'height_spectrum/h5.txt').read_text().splitlines()[1:]];base=[sum(sum(r[i]for i in u)==1 for r in H)for u in S];V=range(128);mask=lambda A:sum(1<<i for i in A);QQ=list(map(mask,Q));Rc=sorted({tuple(1-t.count(i)for i in I)for t in combinations_with_replacement(I,5)});N=[(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,)*5];F=[[]for _ in range(7)];H4=[]
def pack(a):return sum((int(v)%16)<<(8*j)for j,v in enumerate(a))
M=pack([15]*35);O=sum(16<<(8*i)for i in range(35));M3=pack([3]*35)
def add(u,v):return (u+v)&M
def sub(u,v):return (u+O-v)&M
def combine(v):return sum(v)&M # sums at most 12 with byte headroom
for i,r in enumerate(Rc):
 f=N.index(tuple(sorted((1-x for x in r if x!=1),reverse=True)));F[f].append(i);pts=[s for s in V if sum(a for j,a in enumerate(r)if s>>j&1)==1];H4.append(pack([sum(1-2*((s&q).bit_count()%2)for s in pts)for q in QQ]))
C32=[[int(x==-2)-int(x==-1)for x in r]for r in Rc];assert all(H4[r]==0 for t in(3,5,6)for r in F[t])
@lru_cache(None)
def bank(labels):
 def side(ls):
  opt=[[H4[i]for i in F[1]if Rc[i][j]==0]for j in ls]
  return {combine(v)for v in product(*opt)}
 ls=tuple(j for j,n in enumerate(labels)for _ in range(n));k=len(ls)//2;return side(ls[:k]),side(ls[k:])
@lru_cache(None)
def oriented(e,c,U):
 job=[];erows=[(i,)for i in F[4]]if e else[()];assert e<=1
 for cs in combinations_with_replacement(F[2],c):
  for ee in erows:
   n=tuple(v-sum(C32[r][i]for r in cs)-2*sum(Rc[r][i]==0 for r in ee)for i,v in enumerate(U))
   if min(n)>=0:job.append((tuple(cs)+tuple(ee),n))
 return job
for h in (9,10,11,12):
 ones=loads((p/f'monotone-standalone-h{h}.json').read_text());st=Counter();sur=[]
 for j,(ch,a,b,c,e,A,U)in enumerate(ones):
  val=base.copy();val[S.index((0,1))]=h
  for t in ch:val[28+t]-=1
  d=[2*sum(v*(1-2*((mask(q)&t).bit_count()%2))for q,v in zip(S,val))for t in QQ];tar=pack(d);g0=combine([H4[r]for i,w in enumerate(A)for _ in range(w)for r in F[0]if Rc[r][i]==-4]);v0=sub(tar,g0);did=False
  for rs,n in oriented(e,c,tuple(U)):
   if sum(n)!=b:continue
   v=sub(v0,combine(H4[r]for r in rs));st['high']+=1
   if v&M3:continue
   st['mod4']+=1;l,r=bank(n)
   if any(sub(v,u)in r for u in l):st['possible41']+=1;did=True;break
  if did:sur.append(ones[j])
 print('exact upper monotone',h,'local candidates',len(ones),'quartic stages',dict(st),'didnt exclude',len(sur),flush=True);(p/f'monotone-quartic-surv-h{h}.json').write_text(dumps(sur,separators=(',',':')))
