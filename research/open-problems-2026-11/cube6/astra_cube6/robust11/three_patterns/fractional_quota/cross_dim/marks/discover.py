"""Candidate frontier with exact rational lower prices on the input set; these are NOT complete until their separate all-real check passes."""
from pathlib import Path
from itertools import combinations,combinations_with_replacement
from fractions import Fraction as F
from collections import Counter
from math import comb,lcm,gcd
import sys,json,numpy as np,sympy as sy
from scipy.optimize import linprog
p=Path(__file__).resolve().parent;n=int(sys.argv[1]);aN=int(sys.argv[2]);N=n+1;b=N-aN
def ky(a,u):return min(((a,u),(aN-a,b-u)),key=lambda z:(sum(z),*z))
V={}
for s in range(1,1<<n):
 a=(s&((1<<aN)-1)).bit_count();V.setdefault(ky(a,s.bit_count()-a),[]).append(s)
qq=ky(aN,0);K=sorted(set(V)-{qq})+[qq];M=[len(V[k])for k in K];H=[V[k]for k in K]
def part(x,m,top):
 if x==0:yield ();return
 if m:
  for k in range(min(x,top),0,-1):
   for q in part(x-k,m-1,k):yield q+(k,)
shapes={(1,tuple(sorted(tuple(1-i for i in v)+(1,)*(N-len(v)))))for v in part(n-1,N,n-1)}
for f in sys.argv[3:]:
 for l in Path(f).read_text().splitlines():
  a=list(map(int,l.split()));shapes.add((a[0],tuple(sorted(a[1:]))))
C={}
for d,z in sorted(shapes):
 for A in set(combinations(z,aN)):
  B=list(z)
  for k in A:B.remove(k)
  r=A+tuple(B);v=[0]*(1<<n)
  for s in range(1,1<<n):v[s]=v[s&(s-1)]+r[(s&-s).bit_length()-1]
  col=tuple(sum(v[i]==d for i in L)for L in H);C.setdefault(col,(d,r))
cols=list(C);B=np.array(cols,int).T;T={};I=set()
def value(y,t):return sum(a*b for a,b in zip(y[:-1],M[:-1]))+y[-1]*t
def one(t):
 if t in T:return T[t]
 D=M[:-1]+[t];rr=linprog(np.ones(len(cols)),A_ub=-B,b_ub=-np.asarray([float(v)for v in D]),bounds=(0,None));assert rr.success
 fr=lambda x:F(float(x)).limit_denominator(10000000);w=[fr(x)for x in -rr.ineqlin.marginals];u=[(i,fr(v))for i,v in enumerate(rr.x)if v>1e-8];m=sum(x for i,x in u)
 assert min(w)>=0 and all(sum(x*a for x,a in zip(w,c))<=1 for c in cols);assert all(sum(x*cols[i][j]for i,x in u)>=d for j,d in enumerate(D))and value(w,t)==m
 T[t]=(w,m,u);return T[t]
def go(s,t):
 a,v,x=one(s);b,y,u=one(t)
 if value(a,t)==y:I.add((s,t,tuple(a)));return
 if value(b,s)==v:I.add((s,t,tuple(b)));return
 z=(value(a,0)-value(b,0))/(b[-1]-a[-1]);assert s<z<t;go(s,z);go(z,t)
go(F(0),F(2**n));summary=[]
for s,t,w in sorted(I):
 k=(str(value(w,0)),str(w[-1]));
 if not(summary and summary[-1][0]==k):summary.append([k,str(s),str(t),w])
 else:summary[-1][2]=str(t)
ds=dict(classes=K,sizes=M,primal={str(t):[[C[cols[i]][0],C[cols[i]][1],str(x)]for i,x in u]for t,(w,m,u)in T.items()},lines=[[s,t,*k,list(map(str,w))]for k,s,t,w in summary]);(p/f'n{n}a{aN}.json').write_text(json.dumps(ds,separators=(',',':'))+'\n')
out=[]
for k,s,t,w in summary:
 d=lcm(*(x.denominator for x in w));out.append([d]+[int(d*x)for x in w])
(p/f'n{n}a{aN}.duals').write_text(str(len(K))+' '+str(len(out))+'\n'+' '.join(str(K.index(ky(a,j-a)))if (0<=j-a<=b and a<=aN and (a,j-a) not in ((0,0),(aN,b)))else '-1'for j in range(n+1)for a in range(aN+1))+'\n'+''.join(' '.join(map(str,A))+'\n'for A in out));print('n',n,'candidate',len(shapes),'unmarked shapes',len(C),'marked types');print(*[(s,t,k)for k,s,t,w in summary],sep='\n')
