"""Exact q-specific first/second probabilities on all ordinary set partitions, no forest."""
from itertools import combinations
from collections import deque
from fractions import Fraction as F
from math import comb, factorial, prod
from verify_paired_multipartition import partitions,subsetsums
import sys
def weak(n,k):
    for q in combinations(range(n+k-1),k-1):
        t=(-1,)+q+(n+k-1,);yield tuple(t[i+1]-t[i]-1 for i in range(k))
def calc(N,m):
    E=N-m;den=factorial(N-1);D=factorial(m-1)
    if E==0:return
    pi=list(partitions(N,m));weights=[D*prod(factorial(b.bit_count()-1)for b in x)for x in pi]
    A=[]
    for p in weak(E,N):
        z=subsetsums(p)
        A.append(sum(1<<j for j,x in enumerate(pi)if all(z[b]==b.bit_count()-1 for b in x)))
    all_=(1<<len(pi))-1
    g={all_:0};Q=deque([all_]);best=[[-1,-1]for _ in range(len(A)+1)];pair=0
    while Q:
        t=Q.popleft();d=g[t];c=0;u=t;w=0
        while u:
            x=u&-u;u^=x;w+=weights[x.bit_length()-1]
        for s in A:
            x=s&t
            if x==t:c+=1
            elif x not in g:g[x]=d+1;Q.append(x)
        for q in range(max(1,d),c+1):
            pair+=1;h,h2=best[q]
            if w>h:best[q]=[w,h]
            elif h>w>h2:best[q][1]=w
    for q in range(1,len(A)+1):
        k=next(i for i in range(N)if q<=comb(E+i,i));B=lambda NN,EE,k:F(comb(EE,k),comb(NN-1,k)) if k<=EE else F(0)
        a=den*B(N,E,k);b=-1
        if 1<=k<E:b=den*(B(N-1,E-1,k)if q<=comb(E+k-1,k)else B(N,E,k+1))
        elif k==E and E>=2:b=den*B(N,E,E)/E if q<=2*comb(2*E-2,E-1)else 0
        assert best[q]==[a,b],(N,m,E,q,k,best[q],(a,b))
    print('N=%d m=%d: %d original partitions, %d integer rows, %d closed traces, %d attainable trace/q pairs: all exact maxima and strict second maxima PASS'%(N,m,len(pi),len(A),len(g),pair),flush=True)
if __name__=='__main__':
    for N in range(3,1+int(sys.argv[1]if len(sys.argv)>1 else 7)):
        for m in range(3,N):calc(N,m)
