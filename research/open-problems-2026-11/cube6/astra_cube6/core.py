from itertools import combinations, combinations_with_replacement, product, permutations
from collections import Counter
from functools import lru_cache
from math import comb
import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import csc_matrix
def weak_comps(n,k):
    if k==1:
        yield (n,);return
    for i in range(n+1):
        for q in weak_comps(n-i,k-1): yield (i,)+q
B=list(weak_comps(5,7))
S=[s for r in (1,2,3) for s in combinations(range(7),r)]
A=np.array([[int(sum(b[i] for i in s)==len(s)-1) for b in B] for s in S], dtype='i')
gtrans=[tuple(range(j))+(j+1,j)+tuple(range(j+2,7)) for j in range(6)]
rowtrans=[[S.index(tuple(sorted(g[i] for i in s))) for s in S] for g in gtrans]
def defect_patterns():
    rest=set(combinations_with_replacement(range(28,63),3))|set(product(range(7,28),range(28,63)))
    o=[]
    while rest:
        p=min(rest); si=1;rest.remove(p);st=[p]
        while st:
            t=st.pop()
            for g in rowtrans:
                q=tuple(sorted(g[i] for i in t))
                if q in rest:rest.remove(q);st.append(q);si+=1
        o.append((p,si))
    return o
P=defect_patterns()
def target(k,p):
    t=np.full(63,k);np.add.at(t,list(p),1);return t
def bits(p):return [tuple(i+1 for i in S[s]) for s in p]
def RREF(A,p):
 m=(A.T.copy() % p).astype('int64');rr=0;valid=[]
 for j in range(len(m[0])):
  ids=np.nonzero(m[rr:,j])[0]
  if len(ids)==0:continue
  i=rr+ids[0];m[[rr,i]]=m[[i,rr]];t=pow(int(m[rr,j]),-1,p);m[rr]=m[rr]*t%p
  jj=m[:,j].copy();jj[rr]=0;m-=jj[:,None]*m[rr];m%=p;rr+=1;valid.append(j)
 free=sorted(set(range(m.shape[1]))-set(valid))
 K=np.zeros((len(free),m.shape[1]),dtype='int64')
 for i,f in enumerate(free):K[i,f]=1;K[i,valid]=-m[:rr,f]%p
 assert not np.any(K@A%p)
 return K
if __name__=='__main__':
 print('A',A.shape,'true dim',np.linalg.matrix_rank(A))
 print('patterns',len(P),sum(c for _,c in P));print([(i,bits(p),c) for i,(p,c) in enumerate(P)])
 allowed=set(range(len(P)))
 for l in [2,3,5,7,11,13,17,19,23,29,31]:
    K=RREF(A,l);ix=[i for i,(p,c) in enumerate(P) if not any(K@target(11,p)%l)]
    print('mod',l,'codim',len(K),'survive',ix);allowed&=set(ix)
 print('survive',sorted(allowed))
