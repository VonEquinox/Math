from pathlib import Path
p=Path(__file__).resolve().parent
exec((p/'monotone_upper_quartic.py').read_text().split('for h in (9,10,11,12):')[0])
from collections import defaultdict
from functools import lru_cache
from itertools import chain
def native_char(ls):
 bits=[mask(u)for u in ls];vals=[]
 for r in Rc:
  pts=[s for s in V if sum(r[i]for i in I if s>>i&1)==1];vals.append(tuple(sum(1-2*((s&q).bit_count()%2)for s in pts)for q in bits))
 return vals
F4=native_char(Q);F2=native_char(P);F6=native_char(list(combinations(I,6)));A0=[sum(Hh==1 for Hh in [sum(r[i]for i in I if v>>i&1)for v in V]) for r in Rc]
@lru_cache(None)
def half(n):
 A=defaultdict(list)
 for rs in product(*[[r for r in F[1]if Rc[r][j]==0]for j in n]):
  A[combine(H4[i]for i in rs)].append(tuple(rs))
 return A
def physical_c(neg,st,j,tar,high,cnt4,d,y,z):
 st['integral D+Y']+=1;opts=[]
 for qv,n in enumerate(cnt4):
  assert n>=0
  if n==0:continue
  hr=[r for r in F[5]if set(i for i,x in enumerate(Rc[r])if x)==set(Q[qv])];assert len(hr)==4
  opts+=([hr]*n)
 for Y in product(*opts):
  st['true Y']+=1;ras=high+neg+list(Y);s2=[tar[1][t]-sum(F2[r][t]for r in ras)for t in range(21)]
  if any(v>0 or v%64 for v in s2)or sum(s2)!=-64*z:continue
  su=sum(A0[r]for r in ras)+64*z
  assert su==tar[0]
  cuts=[]
  for e,v in enumerate(s2):
   r=next(r for r in F[6]if tuple(i for i,w in enumerate(Rc[r])if w==1)==P[e]);cuts +=[r]*(-v//64)
  rows=ras+cuts;assert len(rows)==32
  for f in V:
   t=tuple(i for i in I if f>>i&1)
   if len(t)>3:t=tuple(i for i in I if i not in t)
   w=0 if not t else tar[4][S.index(t)]
   assert sum(sum(Rc[r][i]for i in I if f>>i&1)==1 for r in rows)==w
  raise RuntimeError('REAL WITNESS '+str([Rc[r]for r in rows]))
def dd(v,rem,lo,C,neg,st,idx,tar,high,y,z,d):
 if not rem:
  if any(x<0 or x%3 for x in v)or sum(v)!=3*y:return
  physical_c(neg,st,idx,tar,high,[x//3 for x in v],d,y,z);return
 for j in range(lo,len(C)):
  r,ws=C[j]
  if any(v[q]<x for q,x in ws):continue
  w=v.copy()
  for q,x in ws:w[q]-=x
  dd(w,rem-1,j,C,neg+[r],st,idx,tar,high,y,z,d)
def low(idx,tar,rare,st,ds):
 st['native high quartic-compatible']+=1
 w=[v-sum(F4[r][u]for r in rare)for u,v in enumerate(tar[2])];assert all(v%16==0 for v in w)
 if any(v>0 for v in w):return
 assert all(t-sum(F6[r][j]for r in rare)==0 for j,t in enumerate(tar[3]))
 st['quartic nonpositive']+=1;w=[-v//16 for v in w];C=[]
 for r in F[3]:
  ws=[(i,-x//16)for i,x in enumerate(F4[r])if x<0];assert len(ws)==5 and sum(x for i,x in ws)==6
  if all(x<=w[i]for i,x in ws):C.append((r,ws))
 for d,y,z in ds:dd(w,d,0,C,[],st,idx,tar,rare,y,z,d)
def go():
 X=loads((p/'monotone-quartic-surv-h10.json').read_text());whole=Counter()
 for idx,(ch,a,b,c,e,A,U)in enumerate(X):
  vals=base.copy();vals[S.index((0,1))]=10
  for t in ch:vals[28+t]-=1
  def score(q):return 2*sum(v*(1-2*((mask(s)&q).bit_count()%2))for v,s in zip(vals,S))
  tar=[score(0),[score(mask(v))for v in P],[score(v)for v in QQ],[score(mask(v))for v in combinations(I,6)],vals];G=[r for i,n in enumerate(A)for _ in range(n)for r in F[0]if Rc[r][i]==-4];v0=sub(pack(tar[2]),combine(H4[r]for r in G));st=Counter();seen=set()
  y0=27-4*a-3*(b+c)-2*e;z0=32-a-b-c-e-y0;ds=[(d,y0-2*d,z0+d)for d in range(y0//2+1)if z0+d>=0]
  for other,ng in oriented(e,c,tuple(U)):
   v=sub(v0,combine(H4[r]for r in other));lb=tuple(j for j,n in enumerate(ng)for _ in range(n));k=len(lb)//2;L,R=half(lb[:k]),half(lb[k:])
   for key,lh in L.items():
    for rh in R.get(sub(v,key),[]):
     for rr in lh:
      high=tuple(sorted(G+list(other)+list(rr)+list(rh)))
      if high in seen:continue
      seen.add(high);low(idx,tar,list(high),st,ds)
  print('upper h10 residual',idx,'type',a,b,c,e,'d',ds,'native',dict(st),flush=True);whole+=st
 print('PASS all17 physical upper targets NO; total statistics',dict(whole),flush=True)
go()
