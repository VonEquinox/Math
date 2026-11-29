"""Exact Boolean weight and trace maximality from a rational normal. No Boolean rows are enumerated.
Example: python subset_weight_rank.py '[["1/2",3],["1",7],["-2",2],["0",1]]'
The coefficient multiplicities are compressed for the Gram determinant. Output size may grow with n.
"""
from math import comb,lcm
from collections import Counter
from fractions import Fraction as F
import json,sys
def divfactor(P,a):
    if not a:return {k:v//2 for k,v in P.items()}
    Q={}
    for k in sorted(P,reverse=a<0):
        v=P[k]-Q.get(k-a,0)
        assert v>=0
        if v:Q[k]=v
    return Q
def determinant(A):
    if not A:return 1
    A=[r[:] for r in A];n=len(A);den=1;sign=1
    for k in range(n-1):
        i=next((j for j in range(k,n) if A[j][k]),None)
        if i is None:return 0
        if i!=k:A[i],A[k]=A[k],A[i];sign=-sign
        for i in range(k+1,n):
            for j in range(k+1,n):
                v=A[k][k]*A[i][j]-A[i][k]*A[k][j];assert v%den==0;A[i][j]=v//den
        den=A[k][k]
        for i in range(k+1,n):A[i][k]=0
    return sign*A[-1][-1]
def exact(rows):
    c=Counter()
    for v,m in rows:
        if type(m)!=int or m<=0:raise ValueError('positive integer multiplicity required')
        c[F(v)]+=m
    n=sum(c.values())
    if not n:raise ValueError('nonempty normal required')
    D=lcm(*(v.denominator for v in c));a=sorted((int(v*D),m) for v,m in c.items());M=[m for _,m in a]
    dp=[{0:1}]+[{} for _ in range(n)];last=0
    # A labelled subset chooses each occurrence independently, even for equal entries.
    for v,m in a:
        for _ in range(m):
            for j in range(last+1,0,-1):
                b=dp[j]
                for k,r in dp[j-1].items():b[k+v]=b.get(k+v,0)+r
            last+=1
    count=[b.get(D,0) for b in dp];w=sum(F(count[j],j*comb(n,j)) for j in range(1,n+1))
    P=Counter()
    for b in dp:P.update(b)
    K=len(a);T=[[0]*K for _ in a];diff=[]
    for i,(v,m) in enumerate(a):
        Q=divfactor(P,v);diag=Q.get(D-v,0)
        pair=divfactor(Q,v).get(D-2*v,0) if m>=2 else 0
        if m>=2:diff.append(diag-pair)
        T[i][i]=m*(diag+(m-1)*pair)
        for j,u in enumerate(a[:i]):
            z=divfactor(Q,u[0]).get(D-v-u[0],0)
            T[i][j]=T[j][i]=m*u[1]*z
    det=determinant(T);assert det>=0 and all(x>=0 for x in diff)
    return {'dimension':n,'weight':str(w),'maximal':all(diff) and det!=0,'hits_by_size':count,'reduced_gram_determinant':str(det),'within_group_eigenvalues':diff}
if __name__=='__main__':print(json.dumps(exact(json.loads(sys.argv[1]) if len(sys.argv)>1 else json.load(sys.stdin)),indent=2))
