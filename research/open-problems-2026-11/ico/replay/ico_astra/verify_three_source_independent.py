"""Direct independent Cramer reconstruction of every anchored pair catalogue + physical matching. No exterior-pole lookup, step planner, finite prime or the optimization C++ is used."""
from pathlib import Path
from collections import defaultdict,Counter
from fractions import Fraction as Q
from math import gcd,lcm
from itertools import combinations,permutations
from functools import lru_cache
import json
from original16_direct_geometry import a,s,m,sg,D,cross,dot,Z,I
from original16_exact_finish import P as PP,E,group
h=Path(__file__).resolve().parent
O=(0,0,1);ONE=(1,0,1)
def frac(x,y):
 c=(y[0]+y[1],-y[1]);num=m(x,c);den=m(y,c);assert den[1]==0 and den[0];return norm(*num,den[0])
def norm(a,b,c=1):
 g=gcd(gcd(a,b),c)*(1 if c>0 else -1);return(a//g,b//g,c//g)
def ad(x,y):return norm(x[0]*y[2]+y[0]*x[2],x[1]*y[2]+y[1]*x[2],x[2]*y[2])
def su(x,y):return ad(x,(-y[0],-y[1],y[2]))
def mu(x,y):return norm(*m(x[:2],y[:2]),x[2]*y[2])
def di(x,y):return mu(x,frac((y[2],0),y[:2]))
def si(x):return sg(x[:2])
def cv(z):
 a,b=z;c=lcm(a.denominator,b.denominator);return norm(int(c*a),int(c*b),c)
X=[tuple((int(a),int(b))for a,b in V[:3])for V in PP];P=[tuple(norm(*v)for v in x)+(ONE,)for x in X]
from functools import reduce
S=[[reduce(ad,(mu(cv(l),q)for l,q in zip(f,p)),O)for p in P]for f in E];IC=[[i for i in range(32)if S[i][x]==O]for x in range(30)]
def project():
 C=defaultdict(dict);L=list(combinations(range(30),2))
 for x,y in L:
  for u,v in L:
   if len({x,y,u,v})!=4:continue
   A=D(X[y],X[v]);B=D(X[u],X[v]);b=D(X[x],X[v]);n=cross(A,B);assert n!=(Z,Z,Z)
   if dot(n,b)!=Z:continue
   k=next(k for k,z in enumerate(n)if z!=Z);t=frac(cross(b,B)[k],n[k]);f=frac(cross(A,b)[k],n[k]);g=su(ad(f,t),ONE)
   if si(t)<=0:continue
   assert si(f)==si(g) and si(f)!=0
   if si(f)<0:u,v=v,u;f,g=su(O,g),su(O,f)
   for a,b,tt,ii,jj,bb in[(x,y,t,u,v,f),(y,x,di(ONE,t),v,u,di(g,t))]:
    z=C[a,b].setdefault(tt,{});assert (ii,jj)not in z;z[ii,jj]=bb
 for (x,y),w in C.items():
  for t,L in w.items():L[x,y]=ONE
 assert sum(len(w)for w in C.values())==10110
 # Equality with the previous full catalogue of 27,990 literal pairs, not just its size.
 f=iter((h/'three_source_one_triple.dat').read_text().split());g=lambda: int(next(f));k=lambda:(g(),g(),g())
 for r in S:
  for q in r:assert k()==q
 n=g();assert n==10110
 for _ in range(n):
  x,y,t,w=g(),g(),k(),g();R={}
  for z in range(w):
   u,v=g(),g();R[u,v]=k()
  assert R==C[x,y][t]
 roots=[(g(),g(),g())for _ in range(g())];assert next(f,None)is None
 G=group();images={(g[x],g[y],g[z])for x,y,z in roots for g in G};images|={(x,z,y)for x,y,z in list(images)};assert len(images)==30*29*28
 print('PASS direct 2x2 cofactor ordinary original point pairs: all 10110 oriented multiple-chord ratios and 27990 endpoint/scale records literally identical; root images cover all 24360 ordered triples.',flush=True);return C,roots
@lru_cache(None)
def minratio(x,a,b,z):
 low=O;tt=su(ONE,b)
 for r in S:
  D=su(r[x],mu(b,r[a]))
  if r[z]==O:
   if si(D)>0:return None,tt
  else:
   v=di(D,r[z]);
   if si(su(v,low))>0:low=v
 return low,tt
def legal(x,a,b,z,u):
 low,tt=minratio(x,a,b,z)
 return low is not None and (u is None or si(su(u,low))>=0 and si(su(u,tt))>0)
def single(x,y,z,t,u):
 v=[tuple([r[x],mu(t,r[y]),mu(u,r[z])])for r in S];I=[]
 for f in v:
  m=0
  for a in range(3):
   if all(si(su(b,f[a]))>=0 for b in f):m|=1<<a
  I.append(m)
 return {i for i,l in enumerate(IC)if reduce(int.__and__,(I[f]for f in l),7)}
def paircols(A,x,z,u,r,C,root,exact=False):
 for (a,b),v in C.items():
  if not(exact)and (a in root or b in root):continue
  if legal(x,a,v,z,u):
   if not exact:A.add((min(a,b),max(a,b)))
   else:
    B=tuple(mu(r,su(mu(v,w),t))for w,t in zip(P[a],P[x]));A.setdefault(B,set()).update([a,b])
def go():
 C,roots=project();R=[]
 for l in (h/'original17_many_native/seeds3').read_text().splitlines()[2:]:
  a=list(map(int,l.split()));R.append(tuple(sorted(zip(a[::2],a[1::2]))))
 R=set(R);assert len(R)==104;AG=[0]*31
 for r in R:
  (x,X),(y,Y),(z,Z)=r
  J=[(t,L[X,Y])for t,L in C[x,y].items()if(X,Y)in L];H=[(u,L[X,Z])for u,L in C[x,z].items()if(X,Z)in L];assert len(J)==len(H)==1 and J[0][1]==H[0][1];t=J[0][0];u=H[0][0]
  A={};paircols(A,x,z,u,ONE,C[x,y][t],set(),True);paircols(A,x,y,t,ONE,C[x,z][u],set(),True);paircols(A,y,x,di(ONE,t),t,C[y,z][di(u,t)],set(),True);E={sum(1<<i for i in w)for w in A.values()};v=single(x,y,z,t,u);assert all(m.bit_count()in (2,3)for m in E)
  D=[(0,0)]
  for e in E:D +=[(a|e,k+1)for a,k in D]
  for a,k in D:
   for q in range(max(k,1),31):AG[q]=max(AG[q],min(len(v),a.bit_count()+q-k))
 assert AG[1:14]==[3,6,9,12,14,16,17,18,20,22,24,24,24];print('PASS independent two-triple case all104 bases, maximums',AG[1:],flush=True)
 def has11(E):
  E=sorted((1<<a)|(1<<b)for a,b in E)
  def visit(edge,used,take):
   if take==11:return True
   left=[e for e in E[edge:]if not e&used]
   if len(left)<11-take or reduce(int.__or__,left,0).bit_count()<2*(11-take):return False
   pos=next(i for i in range(edge,len(E))if E[i]==left[0]);return visit(pos+1,used|E[pos],take+1)or visit(pos+1,used,take)
  return visit(0,0,0)
 nf=0;ni=0;bl=0;cap=0
 for x,y0,z0 in roots:
  for y,z in[(y0,z0),(z0,y0)]:
   root={x,y,z}
   for t,L in C[x,y].items():
    A=set();paircols(A,x,z,None,ONE,L,root);nf+=1;cap=max(cap,len(A))
    if y!=y0:continue
    for u,R in C[x,z].items():
     A=set();paircols(A,x,z,u,ONE,L,root);paircols(A,x,y,t,ONE,R,root);paircols(A,y,x,di(ONE,t),t,C[y,z].get(di(u,t),{}),root);ni+=1
     if len(A)<=10:continue
     bl+=1;assert not has11(A)
 assert (nf,ni,cap)==(2618,15457,10)
 print('PASS independent pair eligibility via physical threshold max, literal include/exclude enumeration of 11-edge matchings when >10 candidate edges; exact numbers one repeated',nf,'two+ repeated',ni,'states with >10 raw candidate edges',bl,'no 12-column 25-contact state. Therefore sharp complete C(3,q) q=1..13: 3,6,9,12,14,16,17,18,20,22,24,24,26 (q=13 by C(16)=26 and 2x13).',flush=True)
if __name__=='__main__':go()
