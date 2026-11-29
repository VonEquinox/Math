from trace_fibre import fingerprint
from itertools import product,permutations,combinations_with_replacement
from fractions import Fraction as F
import random
def truth(c):return {s for s in range(1,1<<len(c)) if sum(x for i,x in enumerate(c) if s>>i&1)==1}
for n in range(1,6):
 perms=tuple(permutations(range(n)));maps=tuple(tuple(sum(1<<p[i] for i in range(n) if s>>i&1) for s in range(1<<n)) for p in perms);f2t={};t2f={};ct=0
 for c in combinations_with_replacement([-2,-1,0,F(1,3),F(1,2),F(2,3),1,2],n):
    T=truth(c);C=min(tuple(sorted(m[s] for s in T)) for m in maps);K=fingerprint(c)
    assert f2t.setdefault(K,C)==C and t2f.setdefault(C,K)==K
    if c[0]!=c[-1]: assert fingerprint(c[::-1])==K
    ct+=1
 print('n',n,'normals',ct,'different true S_n traces',len(t2f))
print('PASS all finite fingerprints agree exactly with complete Boolean masks quotiented by n! permutations')
