"""Exact upper certificates for the first fractional break at t=2 in listed dimensions. Recover native orbit-mixture weights exactly via rational linear algebra after a numerical support suggestion."""
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from math import comb
from itertools import product
import sys,numpy as np, json, time
import sympy as sy
from scipy.optimize import linprog
p=Path(__file__).resolve().parent
def parts(z,k,last):
 if not z:yield ();return
 if not k:return
 for i in range(min(z,last),0,-1):
  for q in parts(z-i,k-1,i):yield (i,)+q
def stat(B):
 T=[Counter()for i in range(len(B)+1)];T[0][0]=1
 for j,v in enumerate(B):
  for s in range(j+1,0,-1):
   for h,a in T[s-1].items():T[s][h+v]+=a
 return T
def one(b):
 n=b+1;Z={};classlist=[(0,j)for j in range(1,b)]+[(1,j)for j in range(b//2+1)]+[(2,0)];d=[comb(2,i)*comb(b,j)*(2 if i==2 else 1)for i,j in classlist]
 for u in range(b+1):
  for v in range(u,b-u+1):
   a,c=1-u,1-v
   if (a==1)+(c==1)!=int(a+c==1):continue
   for la in parts(b-u-v,b,b):
    cp=tuple(1-j for j in la)+(1,)*(b-len(la));
    if sum(j<0 for j in (a,c)+cp)>1:continue
    tv=stat(cp);col=tuple(tv[j][1]if i==0 else(tv[j][1-a]+tv[j][1-c]) if i==1 else int(a+c==1)for i,j in classlist);Z.setdefault(col,(a,c,cp))
 get=list(Z);A=np.array(get,dtype=float).T;D=np.array(d,dtype=float);z=linprog(np.ones(len(get)),A_eq=A/D[:,None],b_eq=np.ones(len(D)),bounds=(0,None),method='highs')
 if not z.success:
  print('NO floating (not yet exact dual)',n,len(Z),z.message,flush=True);return
 ix=list(np.where(z.x>1e-8)[0]);B=sy.Matrix([get[i]for i in ix]).T;sol=sy.linsolve((B,sy.Matrix(d)));ss=list(sol)[0];assert all(x.is_Rational and x>=0 for x in ss);assert list(B*sy.Matrix(ss))==d
 tar=sum((F(1,j)for j in range(1,n+1)),F(0))+F(1,n*(n-1));assert sum(F(int(x.p),int(x.q))for x in ss)==tar
 q={'n':n,'total':str(tar),'multiplicities':[[list(Z[get[i]][:2])+list(Z[get[i]][2]),str(x)]for i,x in zip(ix,ss)]};print('YES exact n',n,'mass',tar,'grouped genuine columns',len(Z),'active',len(ix),flush=True);return q
t={}
for n in range(int(sys.argv[1]),int(sys.argv[2])+1):
 q=one(n-1)
 if q:t[str(n)]=q
(p/f'one-star-{sys.argv[1]}-{sys.argv[2]}.json').write_text(json.dumps(t,separators=(',',':'))+'\n')
