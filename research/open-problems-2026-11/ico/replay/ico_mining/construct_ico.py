"""Icosidodecahedron exact vertices, facets, and incidence. Pairs stand for a+bφ."""
from itertools import product, combinations
from math import sqrt
import json
from pathlib import Path

O=(0,0); U=(1,0); PHI=(0,1)
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def neg(x):return (-x[0],-x[1])
def sub(x,y):return add(x,neg(y))
def mul(x,y):
 a,b=x;c,d=y
 return (a*c+b*d,a*d+b*c+b*d)
def sign(x):
 a,b=x
 u,v=2*a+b,b
 if u==0 or v==0 or (u>0)==(v>0):return ((u+v)>0)-((u+v)<0)
 if u>0:return (u*u>5*v*v)-(u*u<5*v*v)
 return (5*v*v>u*u)-(5*v*v<u*u)
def dot(x,y):
 z=O
 for a,b in zip(x,y):z=add(z,mul(a,b))
 return z
def cross(x,y):return tuple(sub(mul(x[(i+1)%3],y[(i+2)%3]),mul(x[(i+2)%3],y[(i+1)%3])) for i in range(3))
def diff(x,y):return tuple(sub(a,b) for a,b in zip(x,y))
def fl(x):return x[0]+x[1]*(1+sqrt(5))/2
def build():
 vs=[]
 for i,sgn in product(range(3),(-2,2)):
  v=[O]*3
  v[i]=(0,sgn);vs.append(tuple(v))
 for s in product((-1,1),repeat=3):
  v=((s[0],0),(0,s[1]),(s[2],s[2]))
  vs.extend(v[i:]+v[:i] for i in range(3))
 fs={}
 for a,b,c in combinations(range(30),3):
  n=cross(diff(vs[b],vs[a]),diff(vs[c],vs[a]))
  if all(x==O for x in n):continue
  h=dot(n,vs[a])
  sts=[sub(h,dot(n,x)) for x in vs]
  sgn={sign(x) for x in sts}
  if sgn=={0,1} or sgn=={0,-1}:
   if -1 in sgn:sts=[neg(x) for x in sts];n=tuple(neg(x) for x in n);h=neg(h)
   support=tuple(i for i,v in enumerate(sts) if v==O)
   fs.setdefault(support,(n,h,sts))
 assert len(vs)==len(set(vs))==30
 assert len(fs)==32
 assert sorted(map(len,fs.keys()))==[3]*20+[5]*12
 return vs,fs
if __name__=='__main__':
 vs,fs=build()
 # Regenerate rather than trust a rounded floating-point slack table.
 Path(__file__).with_name('ico_exact.json').write_text(json.dumps({'vertices':vs,'facets':list(fs),'S':[v[2] for v in fs.values()]})+'\n')
