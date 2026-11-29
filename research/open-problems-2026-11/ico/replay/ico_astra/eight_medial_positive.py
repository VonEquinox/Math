"""Positive control of all facet-link necessity on the actual known twelve-source crosspolytope outer, not a synthetic malformed chart. Project the thirty genuine vertex supports and six hidden center circuits. Check every physical face, sign chamber and slack reconstruction in Q(phi)."""
from refined_cnf import O
from construct_ico import build,mul,sub,add,dot,neg,sign
from fractions import Fraction as Q
from itertools import combinations
from functools import reduce
from operator import or_
from pathlib import Path
import subprocess,os
def div(x,y):
 a,b=x;c,d=y;den=c*c+c*d-d*d;return (Q(a*(c+d)-b*d,den),Q(b*c-a*d,den))
def go():
 V,F=build();fs=list(F);n=[tuple(div(z,F[f][1])for z in F[f][0])for f in fs];G=[r for f,r in zip(fs,n)if len(f)==5 and sign(next(z for z in r if z!=O))>0];assert len(G)==6
 q=lambda z:reduce(add,z,O);magn=lambda z:z if sign(z)>=0 else neg(z);sl=[[sub((1,0),dot(n0,v))for v in V]for n0 in n];D=[[dot(v,g)for g in G]for v in V];cc={q(map(magn,p))for p in D};assert len(cc)==1;C=next(iter(cc));assert sign(C)>0;v0=[sum(1<<(2*i+int(sign(x)>0))for i,x in enumerate(d)if x!=O)for d in D];assert len(set(v0))==30 and all(e.bit_count()==4 for e in v0)
 full=((1<<30)-1);raw={full}
 for i in range(12):A=sum(1<<j for j,q in enumerate(v0)if not(q>>i&1));raw|={m&A for m in raw}
 T={sum(1<<j for j in f)for f in fs};assert len(T)==32 and T<=raw
 for f,rf in enumerate(fs):
  w=[q(d[i]for j,d in enumerate(D)if j in rf)for i in range(6)];s=[sign(x)for x in w];assert 0 not in s
  for j,d in enumerate(D):assert q(sub(magn(x),mul((s[i],0),x))for i,x in enumerate(d))==mul(C,sl[f][j]);
 for j in range(30):
  q1=1<<j;T1=[e for e in T if e&q1 and e.bit_count()==3];P1=[e for e in T if e&q1 and e.bit_count()==5];assert len(T1)==len(P1)==2 and T1[0]&T1[1]==q1 and P1[0]&P1[1]==q1 and all((t&p).bit_count()==2 for t in T1 for p in P1)
 print('PASS true twelve-source crosspolytope outer: six antipodal zone pairs, each of the thirty retained real supports has precisely four signed coordinates; each of the 32 native P facets is an actual coordinate-face trace; every one of all 960 golden slack values is reconstructed. All thirty alternating incidence links accepted in the positive control.',flush=True)
if __name__=='__main__':go()
