"""Complete affine arrangement audit of putative underpriced full symmetric real orbit profiles.
Only r<=3 coefficient classes need work: r>=4 has orbit >=N(N-1)(N-2), above the gap cutoff.
There is no discretization of real coefficients; arrangements include generic points, lines and intersections.
"""
from itertools import product,combinations
from math import factorial as fact,comb,gcd,prod
from fractions import Fraction as F
from collections import defaultdict,Counter
from pathlib import Path
import sys,json
def canon(t):
 g=gcd(*t)
 if not g:return tuple(t)
 d=next(x for x in t if x);return tuple(x//g*(1 if d>0 else -1)for x in t)
def go(N):
 tmax=N//2;W=[0]+[N//2 if 2*t==N else N for t in range(1,tmax+1)];D=[0]+[t*(N-t)for t in range(1,tmax+1)];B=[comb(N,t)for t in range(tmax+1)];cut=(N-1)*sum(W);bad=[];stats=Counter()
 for r in (2,3):
  for m in ([ (N-i,i)for i in range(1,N//2+1)] if r==2 else [(N-i-j,i,j) for j in range(1,N//3+1)for i in range(j,(N-j)//2+1)]):
   M=fact(N)//prod(fact(i)for i in m)
   if M>=cut:continue
   stats['patterns']+=1;G={};base=[0]*(tmax+1);b=m[-1];U=[0]*(tmax+1)
   for V in product(*[range(x+1)for x in m]):
    s=sum(V)
    if not 1<=s<=tmax:continue
    h=prod(comb(i,j)for i,j in zip(m,V))
    A=tuple(b*z-V[-1]*i for z,i in zip(V[:-1],m[:-1]));c=b-2*V[-1]
    if not any(A):
     if c==0:base[s]+=h
    else:
     L=canon((*A,c));x=G.setdefault(L,defaultdict(int));x[s]+=h
   def test(a,items,typ):
    if a is not None:
     if len(set(a))!=r:return
     if all(v.denominator==1 and v<=1 for v in a):return
    stats['tested']+=1;Y=base[:]
    for item in items:
     for s,x in item.items():Y[s]+=x
    z=[0]+[M*Y[t]//B[t]for t in range(1,tmax+1)]
    assert all(M*Y[t]%B[t]==0 for t in range(1,tmax+1))
    charge=sum(W[t]*(-(-z[t]//D[t]))for t in range(1,tmax+1));margin=M-charge
    if margin<0:bad.append(dict(orbit=M,pattern=m,coef=None if a is None else [str(v)for v in a],coverage=z[1:],minus=margin,kind=typ))
   test(None,[],'generic')
   if r==2:
    for L,V in G.items():
     a=F(L[1],L[0]);test((a,(2-m[0]*a)/b),[V],'point')
    continue
   ex={canon((1,-1,0)),canon((m[0]+b,m[1],2)),canon((m[0],m[1]+b,2))};lines=list(G);V=list(G.values())
   for i,L in enumerate(lines):
    if L not in ex:test(None,[V[i]],'line')
   pts={}
   for i,(a,b1,e)in enumerate(lines):
    for j in range(i):
     c,d,f=lines[j];z=a*d-b1*c
     if z:
      X=e*d-b1*f;Y=a*f-e*c;g=gcd(X,Y,z)*(1 if z>0 else -1);P=(X//g,Y//g,z//g);pts[P]=pts.get(P,0)|(1<<i)|(1<<j)
   for (X,Y,Z),memb in pts.items():
    aa=F(X,Z);bb=F(Y,Z);cc=(2-m[0]*aa-m[1]*bb)/m[2];entries=[]
    while memb:
     k=memb&-memb;memb^=k;entries.append(V[k.bit_length()-1])
    test((aa,bb,cc),entries,'intersection')
 # remove coincident candidate orbit written with permuted equal-cardinality values
 compact={ (tuple(b['pattern']),tuple(b['coverage']),b['minus']):b for b in bad}
 return stats,list(compact.values())
if __name__=='__main__':
 tt={}
 for N in range(int(sys.argv[1]),int(sys.argv[2])+1):
  a,b=go(N);tt[N]=b;print('N',N,'patterns',a['patterns'],'tested',a['tested'],'bad',len(b),b[:2],flush=True)
 (Path(__file__).parent/'certificate_examples'/('sym_orbit_exceptions_%s_%s.json'%(sys.argv[1],sys.argv[2]))).write_text(json.dumps(tt,separators=(',',':'))+'\n')
