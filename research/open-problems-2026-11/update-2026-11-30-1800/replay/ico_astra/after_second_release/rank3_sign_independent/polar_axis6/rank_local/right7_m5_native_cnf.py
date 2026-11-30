#!/usr/bin/env python3
import json, sys
from pathlib import Path
from itertools import combinations
from refined_cnf import mul,sub,sign,O
from polar_partial_gamma import info
args=sys.argv
obj=json.loads(Path(args[1]).read_text())[int(args[2])]
C=obj['C'];N=len(C);K=11
S,A,ZZ,I=info()
P=list(I); QJ=[j for j in range(32)if j not in I]
assert len(P)==12 and len(S)==30
ct=0;F=[]
def var():
 global ct
 ct+=1;return ct
one=var()
def add(*x):
 if one in x:return
 F.append(tuple(v for v in x if v!=-one))
F.append((one,))
def th(L,k):
 a=[one]+[-one]*k
 for v in L:
  b=[one]
  for i in range(1,k+1):
   x,y=a[i],a[i-1]
   if y==-one:w=-one
   elif x==-one and y==one:w=v
   else:
    w=var();add(-x,w);add(-v,-y,w);add(-w,x,v);add(-w,x,y)
   b.append(w)
  a=b
 return a[k]
def orf(L):
 if not L:return -one
 if len(L)==1:return L[0]
 u=var();add(-u,*L)
 for v in L:add(-v,u)
 return u
def am1(L):
 if len(L)<6:
  for i,j in combinations(L,2):add(-i,-j)
 else:add(-th(L,2))
Q=[[var()for _ in C]for j in range(32)]
U=[orf([Q[j][h]for j in range(32)])for h in range(N)]
for j in range(32):add(*Q[j]);am1(Q[j])
for h in range(N):am1([Q[j][h]for j in range(32)])

# Apply true right same-oriented-pair cap after the valid primitive choice.
D=obj['R']['D'];v=obj['R']['v'];off=0;cap=24
for j,x in enumerate(D):
 for a,b in combinations(range(x),2):
  if (a<v[j]) != (b<v[j]):continue
  mask=(1<<(off+a))|(1<<(off+b))
  add(th([U[i] for i,h in enumerate(C) if not h&mask],32-cap))
 off+=x

for h in range(N-31):
 # H3 is transitive within both physical vertex degree classes.
 add(-U[h],Q[P[0]][h],Q[QJ[0]][h],*U[:h])
B=[[orf([Q[j][h]for h,c in enumerate(C)if c>>k&1])for k in range(K)]for j in range(32)]

R=[[var()for k in range(K)]for i in range(30)]
for L in R:add(-th(L,6))
off=0; groups=[]; tw=[]
for g,x in enumerate(D):
 J=list(range(off,off+x));groups.append(J)
 for a,b in combinations(range(x),2):
  tw.append((off+a,off+b,(a<v[g])==(b<v[g])))
 off+=x
# Rank after deleting any actual repeated projective pair: preserved even
# for every true physical row subset (two-shore projective pair injectivity).
gu={}
def inside(m,i):
 k=m,i
 if k not in gu:gu[k]=-orf([x for a,x in enumerate(R[i])if not m>>a&1])
 return gu[k]
def shadow(m,k):add(-th([inside(m,i)for i in range(30)],k+1))
for a,b,_ in tw:
 K0=(1<<a)|(1<<b)
 shadow(K0,0);W=[k for k in range(11)if not K0>>k&1]
 for k in W:shadow(K0|(1<<k),1)
 for k,h in combinations(W,2):shadow(K0|(1<<k)|(1<<h),2)

for k in range(K):
 add(th([B[j][k]for j in range(32)],2))
 add(th([R[i][k]for i in range(30)],2))
short=[orf([Q[j][h]for h,c in enumerate(C)if c.bit_count()<=3])for j in P]
add(th(short,4))

from construct_ico import add as Fadd, neg as Fneg
from fractions import Fraction
def signedforms(t,u):
 a,b=A[t],A[u];d=[(b[i],Fneg(a[i]))for i in range(30)if a[i]!=O or b[i]!=O]
 e=list(d)+[((1,0),O),(O,(1,0))]
 for x,y in combinations(d,2):
  e.extend(((Fadd(x[0],y[0]),Fadd(x[1],y[1])),(sub(x[0],y[0]),sub(x[1],y[1]))))
 R=set()
 for c,f in e:
  s=tuple(sign(Fadd(mul(c,x),mul(f,y)))for x,y in zip(a,b))
  if not any(s):continue
  R.add(max(s,tuple(-z for z in s)))
 return sorted(R)
for sv,j in zip(short,P):
 G=[orf([B[j][k]for k in J])for J in groups]
 t,u=I[j]
 for form in signedforms(t,u):
  L=[i for i,x in enumerate(form)if x>0];H=[i for i,x in enumerate(form)if x<0];assert L and H
  pairs=[(orf([R[i][k]for i in L]),orf([R[i][k]for i in H]))for k in range(K)]
  for g,J in enumerate(groups):
   for k in J:
    p,n=pairs[k];add(sv,-p,n);add(sv,p,-n);add(-G[g],-p,n);add(-G[g],p,-n)
  for i,k,si in tw:
   x,y=pairs[i];p,n=pairs[k]
   if not si:p,n=n,p
   # Positive and negative are forced only when exactly one sign bank is active.
   # Both active carries no sign assertion. Both absent forces actual zero.
   add(-x,y,p,-n);add(x,-y,-p,n)
   add(x,y,-p,n);add(x,y,p,-n)
   add(p,n,-x,y);add(p,n,x,-y)

E=[];z=[];mv=[]
for i in range(30):
 for j in range(32):
  if S[i][j]==O:
   for k in range(K):add(-R[i][k],-B[j][k])
  else:
   L=[var()for _ in range(K)]
   for k,x in enumerate(L):add(-x,R[i][k]);add(-x,B[j][k]);add(-R[i][k],-B[j][k],x)
   add(*L);E.append((i,j));z.append(L)
   if len(args)>4:
    a=var();mv.append(a)
    for k,x in enumerate(L):add(-a,-x,*(y for y in L if y!=x))
if len(args)>4:
 for a,b in combinations(range(len(E)),2):
  i,j=E[a];g,h=E[b]
  if i==g or j==h or S[i][h]==O or S[g][j]==O:continue
  if sign(sub(mul(S[i][j],S[g][h]),mul(S[i][h],S[g][j])))<=0:continue
  for k in range(K):add(mv[a],mv[b],-z[a][k],-z[b][k])
with open(args[3],'w')as f:
 print('p cnf',ct,len(F),file=f)
 for r in F:print(*r,0,file=f)
print(len(C),ct,len(F))
