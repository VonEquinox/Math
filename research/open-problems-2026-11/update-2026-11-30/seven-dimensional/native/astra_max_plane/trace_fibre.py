"""Canonical S_n fingerprint and the exact real affine fibre of a rational Boolean trace.
For a high-weight trace only boundedly many genuinely free coordinates occur.
Examples: python trace_fibre.py '[1,1,"1/3","2/3"]'   (JSON numbers or fraction strings).
--max-free limits the factorial canonical pass on arbitrary low-weight input, never its correctness.
"""
from fractions import Fraction as F
from math import lcm
from collections import Counter
from itertools import permutations
import sys,json,argparse
from subset_weight_rank import divfactor
def rref(A,n):
 R=[[F(v) for v in row] for row in A];k=0; piv=[]
 for j in range(n):
    i=next((i for i in range(k,len(R)) if R[i][j]),None)
    if i is None:continue
    R[k],R[i]=R[i],R[k];z=R[k][j];R[k]=[v/z for v in R[k]]
    for i in range(len(R)):
        if i!=k and R[i][j]:
            z=R[i][j];R[i]=[a-z*b for a,b in zip(R[i],R[k])]
    k+=1;piv.append(j)
 return tuple(tuple(row) for row in R[:k]),piv
def gram(c):
 D=lcm(*(v.denominator for v in c));V=tuple(int(v*D) for v in c);P={0:1}
 for v in V:
    Q=Counter(P)
    for s,h in P.items():Q[s+v]+=h
    P=Q
 A={a:divfactor(P,a) for a in set(V)};D1={a:Q.get(D-a,0) for a,Q in A.items()};D2={}
 for i,a in enumerate(V):
    for z in V[:i]:
        k=tuple(sorted((a,z)))
        if k not in D2:D2[k]=divfactor(A[a],z).get(D-a-z,0)
 return [[D1[a] if i==j else D2[tuple(sorted((a,b)))] for j,b in enumerate(V)] for i,a in enumerate(V)]
def fingerprint(values,maxfree=None,with_holes=False):
 c=tuple(map(F,values));n=len(c);G=gram(c);R,piv=rref(G,n);free=[i for i in range(n) if i not in piv]
 U=sorted(set(free)|{p for row,p in zip(R,piv) if any(row[f] for f in free)})
 if maxfree is not None and len(U)>maxfree:raise ValueError(f'{len(U)} movable coordinates, exceeding supplied factorial limit {maxfree}')
 forced=tuple(sorted(c[i] for i in range(n) if i not in U));best=None;order=None
 for P in permutations(U):
    K=[ [row[i] for i in P]+[sum(row[i]*c[i] for i in P)] for row in G];N=rref(K,len(U))[0]
    if best is None or N<best:best,order=N,P
 key=(forced,best,len(U))
 if not with_holes:return key
 # For each movable subset, test whether its sum is genuinely variable on the canonical affine space.
 Fp={0}
 for x in forced:Fp|={y+x for y in Fp}
 before,p=rref([row[:-1] for row in best],len(U));vary=[]
 for mask in range(1,1<<len(U)):
    v=[int(mask>>i&1) for i in range(len(U))]
    if len(rref(list(before)+[v],len(U))[1])>len(p):vary.append(mask)
 return {'sorted_forced_coefficients':[str(x) for x in forced], 'movable_coordinates':len(U),
         'canonical_affine_rref_rows':[[str(x) for x in row] for row in best],
         'avoid':{'subset_bits_in_canonical_movable_order':vary,'for_each_subset_forbidden_levels':list(map(str,sorted(1-a for a in Fp))) if vary else []}}
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('values');p.add_argument('--max-free',type=int,default=8);a=p.parse_args()
 print(json.dumps(fingerprint(json.loads(a.values),a.max_free,True),indent=2))
