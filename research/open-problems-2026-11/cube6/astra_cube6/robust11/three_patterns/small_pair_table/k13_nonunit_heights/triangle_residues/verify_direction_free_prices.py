from pathlib import Path
from itertools import combinations
from collections import Counter
import random
p=Path(__file__).resolve().parent;I=range(7);E=list(combinations(I,2));T=list(combinations(I,3));rng=random.Random(11013)
def hs(r,t):return sum(r[i]for i in t)==1
def gtyp(r):return tuple(sorted([1-x for x in r if x!=1],reverse=True))
def chk(name,H,k):
 Y=[r for r in H if gtyp(r)==(2,1,1,1)];S=Counter(tuple(i for i in I if r[i]==0)for r in H if gtyp(r)==(3,1,1));D=Counter(tuple(i for i in I if r[i]<=0)for r in H if gtyp(r)==(3,1,1));X=Counter(tuple(i for i in I if r[i]==1)for r in H if gtyp(r)==(1,)*5);F=[r for r in H if gtyp(r)in ((5,),(3,2),(2,2,1))];V=[tuple(i for i in I if r[i]!=0)for r in Y];inc={e:sum(v for f,v in S.items()if set(f)&set(e))for e in E}
 def price(choices):
  base=[tuple(-1 if i==u else int(i in t) for i in I)for t,u in zip(V,choices)];U={t:sum(hs(r,t)for r in H)+D[t]-sum(hs(r,t)for r in F+base)for t in T};A={e:(sum(v for t,v in U.items() if set(e)&set(t))-14*sum(X.values())-2*sum(S.values()))for e in E};assert all(q%3==0 for q in A.values());return {e:a//3-sum(set(e)<=set(t)and u in e for t,u in zip(V,choices))for e,a in A.items()}
 v0=price([r.index(-1)for r in Y]);assert all(v0[e]+sum(set(e)<=set(t)and r.index(-1)in e for t,r in zip(V,Y))==2*X[e]+inc[e]for e in E)
 for _ in range(4):assert v0==price([rng.choice(t)for t in V])
 for _ in range(256):
  weight={e:rng.randrange(5)for e in E};L=sum(weight[e]*max(0,inc[e]-v0[e])for e in E);B=sum(max(sum(weight[tuple(sorted([i,j]))]for j in t if j!=i)for i in t)for t in V);assert L<=B
 print('PASS all21 orientation-free prices, 4 independent actual baseline substitutions, 256 joint weighted quotas',name,'number 2111',len(Y))
for f in sorted(p.glob('plant*.native')):
 chk(f.stem,[tuple(map(int,l.split()))for l in f.read_text().splitlines()],int((p/(f.stem+'.jobs')).read_text().split()[1]))
