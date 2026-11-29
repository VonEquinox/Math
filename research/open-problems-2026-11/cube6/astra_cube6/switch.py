from top import *
import json
from functools import lru_cache
from itertools import combinations
from collections import Counter
I=tuple(range(7));edges=list(combinations(I,2));edgeids={e:i for i,e in enumerate(edges)}
P4=[i for i,t in enumerate(T) if len(t)==4]; P2=[i for i,t in enumerate(T) if len(t)==2]; rr=P2+P4
# Ford matching test via orientations of obligatory odd edges
def orientable(beta,l):
 cap=sum(l)
 if beta.bit_count()>cap or (cap-beta.bit_count())%2:return False
 for mask in range(1,128):
  e=inside[mask].bit_count() if False else (inside[mask]&beta).bit_count()
  if e>sum(l[i] for i in I if mask>>i&1):return False
 return True
inside=[sum(1<<i for i,(a,b) in enumerate(edges) if mask>>a&1 and mask>>b&1) for mask in range(128)]
cuts=[sum(1<<j for j,(a,b) in enumerate(edges) if ((s>>a)^(s>>b))&1) for s in range(64)]
allmask=(1<<21)-1
tripmask={s:sum(1<<i for i in s) for s in combinations(I,3)}
def surfcalc(k,p,n0,N,u):
 n5,n41,n32,n221=N
 wtar=(W@target(k,p))[rr]
 A5=[next(j for j,b in enumerate(B) if b[i]==5) for i in I]
 base5=F[np.ix_(rr,A5)]@n0
 t32=np.flatnonzero(typeb==2);ei32=[(B[j].index(3),B[j].index(2)) for j in t32]
 pi6=np.array([((0,)*i+(-1,)+(0,)*(6-i)) for i in I],int)
 s32=[pi6[a]-pi6[b] for a,b in ei32] # -1 at 3, +1 at 2
 cnt=0
 for s in combinations_with_replacement(range(42),n32):
  demand=sum((s32[j] for j in s),np.zeros(7,int))-np.array(u)
  if np.any(demand<0) or np.sum(demand//2)<n221:continue
  sump32=(F[np.ix_(rr,[t32[j] for j in s])].sum(1) if s else 0)
  # Contributions of B41 and B221 base = 2 L(T^c)+4 H(T^c) (mod 8), independent of splitting!
  base=base5+sump32+np.array([2*sum(demand[i] for i in set(I)-set(t)) for t in [T[j] for j in rr]])
  ni=wtar-base
  if any(ni%4):continue
  c0=(ni//4)%2
  for hs in product(*[range(int(d)//2+1) for d in demand]):
   if sum(hs)!=n221:continue
   ls=tuple(int(d)-2*h for d,h in zip(demand,hs))
   # equations beta[R]=c(Q)+L(Q)+n41 mod 2, R=Q-complement.
   inside_goal=[(c0[i]+sum(ls[j] for j in T[x])+n41)%2 for i,x in enumerate(rr)]
   dct={tuple(sorted(set(I)-set(T[x]))):int(v) for x,v in zip(rr,inside_goal)}
   beta=sum((dct[tuple(sorted((a,b,6)))]<<h) for h,(a,b) in enumerate(edges) if b!=6)
   if any((inside[sum(1<<i for i in r)]&beta).bit_count()%2!=v for r,v in dct.items()):continue
   for cut in cuts:
    beta1=beta^cut
    if not orientable(beta1,ls):continue
    cnt+=1
    yield {'n5':list(n0),'n32':[ei32[j] for j in s], 'n41':list(ls),'n221':list(hs),'beta':beta1,'e':list(p)}
def group_complete(k,id):
 p=P[id][0]; Z=set((a,(N[0],N[1],N[2],N[4]),u) for a,N,u in top(k,p));j=0
 for a,N,u in sorted(Z):
  for c in surfcalc(k,p,a,N,u):
   yield c
if __name__=='__main__':
 import sys
 k=int(sys.argv[1]);ids=[int(x) for x in sys.argv[2:]] or range(len(P))
 for id in ids:
  f=path/f'switch-{k}-{id}.jsonl'
  with open(f,'w') as o:
   h=Counter()
   for z in group_complete(k,id):h[(sum(z['n5']),len(z['n32']),sum(z['n41']),sum(z['n221']))]+=1;o.write(json.dumps(z)+'\n')
   print(id,sum(h.values()),h,flush=True)
