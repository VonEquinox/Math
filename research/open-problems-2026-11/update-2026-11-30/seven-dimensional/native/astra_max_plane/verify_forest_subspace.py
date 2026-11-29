"""Exhaust raw labelled forests and test rational and graphic subspaces using block sums."""
from itertools import product
from functools import lru_cache
from fractions import Fraction as Q
from math import comb, factorial,prod
from collections import defaultdict,Counter
from random import Random
from verify_prufer_capacity import decode
from verify_paired_multipartition import partitions,subsetsums

def rr(M,N):
    A=[list(map(Q,x))for x in M];j=0
    for i in range(N):
        v=next((v for v in range(j,len(A))if A[v][i]),None)
        if v is None:continue
        A[j],A[v]=A[v],A[j];c=A[j][i];A[j]=[x/c for x in A[j]]
        for v in range(len(A)):
            if v!=j and A[v][i]:
                z=A[v][i];A[v]=[x-z*y for x,y in zip(A[v],A[j])]
        j+=1
    return tuple(map(tuple,A[:j]))

def graphic(pi,N):
    a=[]
    for S in pi:
        et=[i for i in range(N)if S>>i&1]
        for i in et[1:]:
            t=[0]*N;t[i]=1;t[et[0]]=-1;a.append(t)
    return rr(a,N)

def main(N):
    F=defaultdict(Counter);T=N+1
    for w in product(range(T),repeat=T-2):
        a,S=decode(w,T);p=tuple(1-x for x in a[1:]);pi=tuple(s for s in S if all((s&r)!=s or r==s for r in S))
        F[p][pi]+=1
    for p,C in F.items():
        m=N-sum(p);assert sum(C.values())==factorial(N-1)//(factorial(m-1)*prod(factorial(x)for x in p))
    gs={graphic(pi,N)for b in range(1,N+1)for pi in partitions(N,b)}
    X=set(gs);R=Random(38742+N)
    for _ in range(800):
        a=[([R.randrange(-3,4) for i in range(N-1)])for j in range(R.randrange(1,N))]
        X.add(rr([x+[-sum(x)]for x in a],N))
    pis=list({pi for C in F.values()for pi in C});chk=0
    second={}
    for V in X:
        k=len(V);sup=sum(1<<i for i in range(N)if any(v[i]for v in V))
        sums=[subsetsums(v)for v in V]
        eligible={pi for pi in pis if all(all(z[b]==0 for z in sums)for b in pi)}
        for p,C in F.items():
            E=sum(p);m=N-E;z=sum(n for pi,n in C.items()if pi in eligible);tot=sum(C.values());num=comb(E,k)if k<=E else 0;den=comb(N-1,k)
            assert z*den<=tot*num,(N,p,V,z,tot,num,den)
            if m>=2 and 1<=k<=E:
                eq=(sup.bit_count()==k+1 and all(not t or sup>>i&1 for i,t in enumerate(p)))
                assert (z*den==tot*num)==eq,(N,p,V,z,tot,eq)
                if not eq:
                    b2=(Q(comb(E-1,k),comb(N-2,k)) if k<E else (Q(num,den*k) if k>=2 else Q(0)))
                    assert Q(z,tot)<=b2,(N,p,V,z,tot,b2)
                    second[E,k]=max(second.get((E,k),Q(0)),Q(z,tot))
            chk+=1
    for (E,k),v in second.items():
        target=Q(comb(E-1,k),comb(N-2,k)) if k<E else (Q(1,comb(N-1,k)*k) if k>=2 else Q(0))
        assert v==target,(N,E,k,v,target)
    print(f'N={N}: {T**(T-2)} full labelled Prüfer trees/forests; {len(F)} (component-count,offspring) types; {len(gs)} graphic and {len(X)-len(gs)} other rational subspaces; {chk} exact inequalities and equality tests PASS',flush=True)
if __name__=='__main__':
    for n in range(2,7):main(n)
