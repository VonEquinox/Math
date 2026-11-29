"""Compress six real one-folds for an original six-cut response choice. All 63-point masks use short sides of a seven-label bipartition, as in the independently generated 223559 maximal six-dimensional traces. Known noncuts are kept as their ACTUAL restrictions. Further free rows can be enlarged, so full geometry and sharp integer weight-loss budgets remain valid."""
from pathlib import Path
from itertools import combinations
from collections import Counter
from functools import lru_cache
import sys,numpy as np
E=list(combinations(range(8),2));E7=list(combinations(range(7),2));v=[s for s in range(1,128)if s.bit_count()<=3];Q=(1<<63)-1;cuts=[sum(1<<i for i,s in enumerate(v)if(s>>a^s>>b)&1)for a,b in E7];Ly=[sum(1<<i for i,s in enumerate(v)if s.bit_count()==j)for j in range(1,4)];wt=lambda h:10*(h&Ly[0]).bit_count()+2*(h&Ly[1]).bit_count()+(h&Ly[2]).bit_count()
def data(g,known):
 G=[e for j,e in enumerate(E)if g>>j&1];Hs=[sum(1<<s for s in range(1,128)if(s>>a^s>>b)&1)for a,b in G]+list(known)
 for j,(a,b)in enumerate(G):
  B=[1<<x for x in range(8)if x not in(a,b)]+[(1<<a)|(1<<b)];st=[min((t:=sum(B[i]for i in range(7)if s>>i&1)),255^t)for s in v];h=[sum(((x>>s)&1)<<i for i,s in enumerate(st))for x in Hs];assert h.count(0)==1;h.remove(0);cts=[i for i,c in enumerate(cuts)if c in h];assert len(cts)>=7 and all(h.count(cuts[i])==1 for i in cts);rem=51-sum(60-wt(x)for x in h);d=[max(0,7-sum(x>>i&1 for x in h))for i in range(63)];free=18-len(h);U=[];extras=[]
  for o in cts:
   sl=Q^cuts[o];n5=sum((x&sl).bit_count()==16 for x in h);U.append(max(0,7-n5))
  yield(j,rem,free,cts,d,U,h)
def collect(root,K,dest):
 root=Path(root);z=Path(dest);z.mkdir(exist_ok=True,parents=True);K=int(K);cost=Counter();ctr=Counter();count=0
 for d in sorted(root.glob(f'*-{K}')):
  if not(d/'x.keep').exists():continue
  lines=(d/'input').read_text().splitlines();g=int(d.name.split('-')[0]);nn=int(lines[0].split()[2]);H=[int(v[0])+(int(v[1])<<64)for l in lines[2:2+nn]for v in[l.split()]];ids=np.fromfile(d/'x.keep','<i4');keys=np.fromfile(d/'x.key','<i4').reshape(-1,K)
  for i in ids:
   cases=list(data(g,[H[j]for j in keys[i]]));cost.update(c[1]for c in cases);ctr[min(c[1]for c in cases)]+=1;count+=1
   with(z/f'{g}-{i}').open('w')as f:
    print(len(cases),file=f)
    for j,rem,n,cts,need,U,h in cases:
     print(j,rem,n,len(cts),len(h),*cts,*need,*U,*h,file=f)
 print('actual source candidates',count,'all on-fold remaining harmonic budgets out of 60:',sorted(cost.items()),'minimum per core',sorted(ctr.items()))
if __name__=='__main__':collect(*sys.argv[1:])
