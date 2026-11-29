"""Canonical decorated fixed defects: positive singleton and a sole permissible maximal nonunit. Query lattice B,C not heuristic."""
from pathlib import Path
from itertools import combinations_with_replacement,permutations
import collections,sys
p=Path(__file__).resolve().parent
S=range(7);V=[v for v in range(1,128)if v.bit_count()<=3];w={v:(10,2,1)[v.bit_count()-1]for v in V}
G=list(permutations(S))
def im(g,v):return sum(1<<g[j]for j in S if v>>j&1)
orig=set()
for l in (p.parents[1]/'astra_clifton4/real_orbits6.tsv').read_text().splitlines():
 d,*a,m=map(int,l.split());orig.add((d,tuple(sorted(a+[2*d-sum(a)]))))
assert len(orig)==243
shapes=[]
for d,a in sorted(orig):
 wt=sum(w[v]for v in V if sum(a[i]for i in S if v>>i&1)==d)
 if 37<=wt<60:shapes.append((d,a,60-wt))
qp=[(1,3),(1,6),(1,7),(1,14),(1,1),(1,2)];files={};out=collections.Counter();tid=0
for x,y in qp:
 G0=[g for g in G if sorted([im(g,x),im(g,y)])==[x,y]]
 L=3+w[x]+w[y]
 for j in range(L//10+1):
  ss=set(combinations_with_replacement([1<<i for i in S if 1<<i not in (x,y)],j))
  while ss:
   pos=min(ss);sg=[g for g in G0 if sorted(im(g,t)for t in pos)==list(pos)];so={tuple(sorted(im(g,t)for t in pos))for g in G0};assert so<=ss;ss-=so
   for d,a,loss in ([(0,(0,)*7,0)] if j else [])+shapes:
    W=L-10*j-loss
    if W<0:continue
    T=set(permutations(a))
    while T:
     c=min(T);orb={tuple(c[g[i]]for i in S)for g in sg};assert orb<=T;T-=orb
     cname='mixed' if y.bit_count()!=1 else 'ss'
     typ=('s' if d else 'u')+str(j)
     chain=cname+'-'+('small'if W<=6 else 'mid'if W<=11 else 'large')
     if chain not in files:files[chain]=(p/('two-decor-'+chain+'.in')).open('w')
     for B in range(W//2+1):
      print(tid,x,y,B,j,*pos,d,*c,file=files[chain]);tid+=1;out[chain,typ,W]+=1
print('complete',tid,dict(sorted(out.items())))
