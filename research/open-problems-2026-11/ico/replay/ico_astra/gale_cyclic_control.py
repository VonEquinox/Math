'''True 5-dimensional outer polytopes exercising 0,1,2 omitted positive circuits. Rational/integer geometry: no target lookup table is assumed.'''
from itertools import combinations, product
from collections import defaultdict,Counter
from pathlib import Path
from fractions import Fraction
from math import gcd
from functools import reduce
import sys

def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def cross(u,v):return (u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0])
def dot(u,v):return sum(x*y for x,y in zip(u,v))
def norm(x):
 g=reduce(gcd,x);x=tuple(v//(g or 1)for v in x);return x if next(v for v in x if v)>0 else tuple(-v for v in x)
def face_sets(W):
 faces=set();normals=defaultdict(set)
 for a,b,c in combinations(range(len(W)),3):
  r=cross(sub(W[b],W[a]),sub(W[c],W[a]));
  if r==(0,0,0):continue
  h=dot(W[a],r);y=[dot(w,r)-h for w in W];
  if min(y)<0<max(y):continue
  F=frozenset(i for i in range(len(W))if not y[i]);faces.add(F);normals[F].add(norm(r))
 assert all(len(ls)==1 for ls in normals.values());return faces,{F:next(iter(ls))for F,ls in normals.items()}

def make(k,A=None,B=None,extra=1):
 if A is not None and B is not None:pass
 elif k==0:A=[(i,i*i)for i in range(-2,3)];B=A
 else:
  A=[(i,i*i if not (0<=i<k) else 30-i*i)for i in range(-3,4)];B=[(-1,1),(0,0),(1,1)]
 assert len(A)+len(B)+extra==11;tag=str(k)if extra==1 else f'6d{k}'
 # b_A=(1,0), b_B=(0,1), b_C=(-1,-1): section barycentric coefficients are 1/3 for each of one A,B,C.
 # Scale the planar spatial coordinates by three before lifting to obtain the target W displayed below.
 W=[(x,y+v,z)for x,y in A for z,v in B];C=[(1<<i)|(1<<(len(A)+j))|(((1<<extra)-1)<<(len(A)+len(B)))for i in range(len(A))for j in range(len(B))];F,N=face_sets(W)
 ext=[]
 for v in range(len(W)):
  ns=[N[f]for f in F if v in f];
  if any(dot(cross(a,b),c)for a,b,c in combinations(ns,3)):ext.append(v)
 assert len(C)-len(ext)==k,(k,len(C),len(ext));P=[W[i]for i in ext];J=[C[i]for i in ext];n=len(P);F,ns=face_sets(P);Ed={tuple(sorted(f&g))for f,g in combinations(F,2)if len(f&g)==2};F=[f for f in F if len(f)<=5]+list(Ed);assert len(F)<100
 term=list(combinations(range(n),2));points={};table=[];quads=[]
 for a,b,c,d in combinations(range(n),4):
  if not dot(cross(sub(P[b],P[a]),sub(P[c],P[a])),sub(P[d],P[a])):quads.append((a,b,c,d))
 sq=set(quads)
 for l,(a,b)in enumerate(term):
  for m,(c,d)in enumerate(term[:l]):
   o=set((a,b))&set((c,d));inside=True
   if o:x=P[o.pop()]+(1,)
   elif tuple(sorted((a,b,c,d)))in sq:
    e=sub(P[b],P[a]);g=sub(P[d],P[c]);v=sub(P[c],P[a]);pq=next(((i,j,e[i]*g[j]-e[j]*g[i])for i,j in combinations(range(3),2)if e[i]*g[j]!=e[j]*g[i]),None)
    if pq is None:x=e+(0,);inside=False
    else:
     i,j,det=pq;t=Fraction(v[i]*g[j]-v[j]*g[i],det);s=Fraction(v[i]*e[j]-v[j]*e[i],det);assert (0<=s<=1)==(0<=t<=1);inside=(0<=t<=1);x=tuple(t.numerator*e[i]+t.denominator*P[a][i]for i in range(3))+(t.denominator,)
   else:continue
   x=norm(x);q=points.setdefault(x,len(points)+1);table.append((l,m,q if inside else -q))
 with open(f'/tmp/ico_chords{n}.dat','w')as f:
  print(n,len(term),len(table),file=f)
  for q in table:print(*q,file=f)
 header=[f'{n} {len(F)}',' '.join(str(sum(1<<i for i in f))for f in F),str(len(sq))]+[' '.join(map(str,v))for v in sorted(sq)]
 Path(f'/tmp/ico_control{tag}.dat').write_text('\n'.join(header+['1',f'true_synthetic_{k} {len(C)} '+' '.join(map(str,C))+' 0'])+'\n')
 Path(f'/tmp/ico_control_exp{tag}.dat').write_text('\n'.join(header+['1',f'true_synthetic_{k} '+' '.join(map(str,J))])+'\n')
 print('true '+str(4+extra)+'D section:',len(C),'circuits,',n,'vertices,',len(sq),'coplanar quartets,',len(F),'coordinate face/edge requirements, omitted',k,'circuit(s).',flush=True);return P,C,J
if __name__=='__main__':
 for k in range(3):make(k)
