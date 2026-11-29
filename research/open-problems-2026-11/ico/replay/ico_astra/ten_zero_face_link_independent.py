"""Actual 30-target bijection necessary test. Faces are literal finite sets. Keep a candidate face only when, at each of its own vertices, both same-type partners meeting there and both cross-type partners meeting on an entire two-vertex edge can be chosen. Iterate to the first missing physical local link."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import sys
h=Path(__file__).resolve().parent;D=h/'ten_zero'
def eliminate(c):
 n=len(c);assert n==30;faces=set()
 for allowed in range(2048):
  F=frozenset(i for i,z in enumerate(c)if z&~allowed==0)
  if len(F)in(3,5):faces.add(F)
 for repeat in range(1,90):
  K={f:set()for f in faces}
  for p in range(30):
   t=[f for f in faces if len(f)==3 and p in f];v=[f for f in faces if len(f)==5 and p in f];ok=False
   for l,m in combinations(t,2):
    if len(l&m)!=1:continue
    options=[a for a in v if len(a&l)==len(a&m)==2]
    for a,b in combinations(options,2):
     if len(a&b)!=1:continue
     for f in(a,b,l,m):K[f].add(p)
     ok=True
   if not ok:return repeat
  trim={f for f,w in K.items()if len(w)==len(f)}
  if trim==faces:return 0
  faces=trim
 raise AssertionError
def main():
 name=sys.argv[1]if len(sys.argv)>1 else'circuits.dat';C=Counter();U={}
 for l in(D/name).open():
  x=l.split();q=tuple(sorted(map(int,x[6:])));assert len(set(q))==len(q)==30
  if q not in U:U[q]=eliminate(q)
  t=U[q];assert t>0;(C.update([t]))
 print('PASS independent literal face intersections and local four-face-link consistency, all rows',sum(C.values()),'unique exactly labeled circuit masks',len(U),'first impossible rounds',dict(sorted(C.items())),flush=True)
if __name__=='__main__':main()
