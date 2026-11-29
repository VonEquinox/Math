'''Second, independent count of all signed graphic rank-3 quotients on 5/6 nonzero directions, by rational circuits (not directed-walk generation) and unoriented-edge capacity orbit normalization.'''
from verify_low6_types import circuits,wg
from itertools import permutations,combinations,product
from math import prod
from collections import Counter
from pathlib import Path

def go():
 edge=list(combinations(range(4),2));X=[(1,0,0),(0,1,0),(0,0,1),(0,0,0)];B=[]
 for u,v in edge:
  w=tuple(x-y for x,y in zip(X[u],X[v]));B.extend((w,tuple(-v for v in w)))
 sets=circuits(B);assert Counter(map(len,sets))=={2:6,3:8,4:6};G=[];U=[]
 for p in permutations(range(4)):
  a=[edge.index(tuple(sorted((p[i],p[j]))))for i,j in edge];U.append(a);sg=[int(p[u]>p[v])for u,v in edge];v=[2*a[i//2]+(sg[i//2]^(i%2))for i in range(12)];G.extend((v,[j^1 for j in v]))
 out={30:{},32:{}};mm=Counter()
 for z in(0,1):
  for cap in wg(11-z,6):
   ns=sum(bool(c)for c in cap)
   if ns<5 or any(tuple(cap[i]for i in a)<tuple(cap)for a in U):continue
   stab=[p for p in G if all(cap[p[2*i]//2]==cap[i]for i in range(6))]
   for ori in product(*[range(c+1)for c in cap]):
    M=sum(([t,cap[i]-t]for i,t in enumerate(ori)),[]);m=tuple(M)
    if any(tuple(M[i]for i in a)<m for a in stab):continue
    C=[s for s in sets if all(M[k]for k in s)];sizes=[prod(M[k]for k in s)for s in C];eff=set(v for c in C for v in c)
    if any(v and i not in eff for i,v in enumerate(M)):continue
    n=z+sum(sizes);mm[ns]=max(mm[ns],n)
    if n<30:continue
    counts={t:sum(s//M[t]for c,s in zip(C,sizes)if t in c)for t in eff}
    if z and any(v<3 for v in counts.values()):continue
    if any(M[i]>=2 and counts[i]*2<4 for i in eff):continue
    if any(counts[i]+counts[j]-sum(v//(M[i]*M[j])for s,v in zip(C,sizes)if i in s and j in s)<4 for i,j in combinations(eff,2)):continue
    key='graph'+str(z)+'_'+''.join(str(c)for c in min(tuple(M[i]for i in perm)for perm in G));
    for t in out:
     if n>=t:out[t][key]=n
 print('rational nullspaces enumerate directed supports',dict(Counter(map(len,sets))),'max real circuit counts',dict(mm));
 for n,Q in out.items():
  actual={y.split()[0]:int(y.split()[1])for y in Path(f'/tmp/ico_graph6_{n}.list').read_text().splitlines()};assert actual==Q,(len(actual),len(Q),set(actual)^set(Q));print('fully matching graph census for target',n,len(Q),'including 5/6 nonzero projective lines, zero, duplicate and opposite rays')
if __name__=='__main__':go()
