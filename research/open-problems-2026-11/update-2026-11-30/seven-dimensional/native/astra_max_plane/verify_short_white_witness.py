"""Rebuild the 109-term S5 certificate in the four ORIGINAL sign coordinates.
Independent of split-ring equations and rank code. Python integers; all jets, all corners."""
from itertools import combinations
from functools import lru_cache
from collections import defaultdict
from math import comb
from pathlib import Path
import json,time
def m(a,b):return tuple(x+y for x,y in zip(a,b))
Z=(0,)*4;ONE={Z:1}
def add(a,b,s=1):
 out=a.copy()
 for x,v in b.items():out[x]=out.get(x,0)+s*v
 return {x:v for x,v in out.items()if v}
def mul(a,b):
 out=defaultdict(int)
 for x,v in a.items():
  for y,w in b.items():out[m(x,y)]+=v*w
 return {x:v for x,v in out.items()if v}
def run():
 t=time.monotonic();d=json.loads((Path(__file__).parent/'certificate_examples/centered_four_k20_D39.json').read_text())
 k=d['k'];D=d['D'];L=k-1;cap=(D-5)//2
 y=[{Z[:i]+(1,)+Z[i+1:]:1}for i in range(4)];yy={}
 for e in y:yy=add(yy,e)
 # t=(5y_i-Σy)/(5-4Σy); multiply the final ordinary 4d equation by 5^cap.
 v=[add(add({},e,5),yy,-1)for e in y]+[add({},yy,-1)]
 E=[ONE]+[{}for _ in range(5)]
 for a in v:
  for i in reversed(range(1,6)):E[i]=add(E[i],mul(a,E[i-1]))
 assert not E[1]
 B=add({Z:5},yy,-4);base=[ONE]
 for j in range(cap):base.append(mul(base[-1],B))
 @lru_cache(None)
 def product(a):
  if a==Z:return ONE
  i=next(i for i,v in enumerate(a)if v)
  b=list(a);b[i]-=1;return mul(E[i+2],product(tuple(b)))
 P={}
 for a,z in d['centered_squared_jet']:
  w=sum((i+2)*t for i,t in enumerate(a));P=add(P,mul(product(tuple(a)),base[cap-w]),z)
 assert P[Z]==5**cap*d['normalization']
 # Build f_S=P ∏_{i not in S}√(1−4y_i), then substitute all 16 true sign germs.
 cat=[comb(2*i,i)//(i+1)for i in range(k)];sqrt=[1]+[-2*c for c in cat[:-1]]
 def times(f,i):
  out=defaultdict(int)
  for a,z in f.items():
   b=list(a);d0=sum(a)
   for j in range(k-d0):
    b[i]=a[i]+j;out[tuple(b)]+=z*sqrt[j]
  return {a:z for a,z in out.items()if z}
 layers={0:P}
 for s in range(1,16):
  bit=s&-s;layers[s]=times(layers[s^bit],bit.bit_length()-1)
 peak=max((15^s).bit_count()+2*sum(a)for s,f in layers.items()for a in f);assert peak==D
 traces=[]
 for s in range(16):
  f=layers[15^s]
  for i in reversed(range(4)):
   if s>>i&1:f=times(f,i)
  traces.append(f)
 for eps in range(16):
  f=defaultdict(int)
  for s,tr in enumerate(traces):
   sign=(-1)**((s&eps).bit_count())
   for a,z in tr.items():f[a]+=sign*z
  if eps==0:assert f[Z]==16*5**cap*d['normalization']
  else:assert not any(f.values())
 print('PASS short 109-source certificate: actual four-dimensional degree',peak,'number of full k-jet positions at every original corner',comb(k+3,4),'all 15 red vanish; white',16*5**cap*d['normalization'],'integer scale 5^'+str(cap),'elapsed',round(time.monotonic()-t,2))
if __name__=='__main__':run()
