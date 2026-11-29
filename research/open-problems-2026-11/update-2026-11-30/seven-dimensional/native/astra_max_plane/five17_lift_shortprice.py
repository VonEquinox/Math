"""Find short unordered and marked prices for no-six-cut lift. Simple integer enumeration, no assertions beyond exact price slack."""
from five17_single_lift import systems
from itertools import combinations,product
from collections import Counter
import numpy as np
L,T=systems();Z=np.array([[s>>i&1 for i in range(5)]for s in range(32)]);opts=[]
for d,*a in L:
 v=Z@a[:5];opts.append(np.array([v==s for s in sorted(set(v))],dtype=int))
T=np.array([tt for tt,o in T]);b=np.minimum(Z.sum(1),5-Z.sum(1));S=np.eye(3,dtype=int)[b];L2=[np.unique(v@S,axis=0)for v in opts];words=np.array(list(product(range(1,101),range(0,31),range(0,21))),dtype=np.int32);best=(0,None);cover=np.zeros(len(T),dtype=bool);tr=np.arange(len(T))
for s in range(0,len(words),200):
 w=words[s:s+200];cost=np.stack([(o@w.T).max(0)for o in L2]);score=(6*(S.sum(0)@w.T)-cost[T].sum(axis=1));hit=score>0;v=hit.sum(axis=0);j=np.argmax(v)
 if v[j]>best[0]:best=(int(v[j]),w[j].tolist())
 cover|=np.any(hit,axis=1)
print('single best count,w',best,'union of bounded symmetric prices',cover.sum(),len(T),flush=True)
# Mark-specific weights on the five singleton classes, with the two-set level flat or zero. Determine a single price for the full S5 orbit as needed, exact using all 16 complement-pair cells.
Q=np.array([min(s,31-s) for s in range(32)]);Q0=np.eye(16,dtype=int)[Q];orbs=sorted((s for s in range(16)),key=lambda s:(min(s.bit_count(),5-s.bit_count()),s));q=Q0[:,orbs];D=[np.unique(o@q,axis=0)for o in opts];tt=np.ones((len(T),1),dtype=int);seen=set()
# primitive weights (empty, singletons, pairs) with one distinguished singleton, optionally edges incident to it differentiated, small cutouts.
