from itertools import product,combinations,permutations
from collections import Counter
import numpy as np,sys
def comps(n,t):return [(t,)] if n==1 else [(j,)+s for j in range(t+1) for s in comps(n-1,t-j)]
b=sorted(comps(6,4),key=lambda a:(tuple(sorted(a,reverse=True)),a),reverse=True)
vs=range(32)
a=np.array([[sum(1-c[i] for i in range(5) if x>>i&1)==1 for c in b] for x in vs],int)
chars={i:[sum(1<<j for j in q) for q in combinations(range(6),i)] for i in (0,2,4,6)}
def W(S):return np.array([[(-1)**((x&s).bit_count()) for x in vs] for s in S])
F={d:W(chars[d])@a for d in chars}
types=sorted(set(tuple(sorted(c,reverse=True)) for c in b),reverse=True)
if __name__=='__main__':
 for t in types:
  j=b.index(t);print(t,[Counter(F[d][:,j]) for d in (0,2,4,6)])
 for k in [7,10,14]:
  v=next(x for x in range(1,32) if x.bit_count()==3); e=np.ones(32,dtype=int)*k;e[0]=0;e[v]+=1;print(k,[Counter(W(chars[d])@e) for d in chars])
