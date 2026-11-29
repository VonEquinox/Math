"""Exact sentinel sign capacity: independent finite checks, no prospective numerical filter."""
from fractions import Fraction as F
from itertools import combinations_with_replacement as mm,permutations
from math import factorial,comb
from pathlib import Path
import gzip
D=Path(__file__).resolve().parent
def aud(c,d,w):
 a=sum(x>=d for x in c);q=sum(x<0 for x in c);p=sum(x>0 for x in c)
 assert (2*w-1)*(q+1)<=max(0,a-1),(c,d,w,a,q)
 if all(x%d==0 for x in c):
  assert w*(q+1)<=p-1,(c,d,w,p,q)
  if all(x>=0 or x==-d for x in c):assert w*(q+1)==p-1,(c,d,w,p,q)
  pos=[x//d for x in c if x>0];neg=[-x//d for x in c if x<0]
  if p>q+2:e=all(x==1 for x in pos)
  elif p==1:e=True
  elif p==2:e=(1 in pos) or (bool(neg) and len(set(neg))==1 and (pos[0]-1)%neg[0]==0)
  else:e=all(x==1 for x in neg)
  assert (w==min(F(1),F(p-1,q+1)))==e,(c,d,w,p,q,e)
N=O=0
for n in range(1,7):
 for c in mm((-3,-2,-1,1,2,3,4),n):
  # direct distinct labelled permutations when identifying equal labels by symmetry
  words=set(permutations(c));h={}
  for v in words:
   s=0
   for x in v:
    s+=x
    if s>0:
     h[x,s]=h.get((x,s),0)+1;break
  p=sum(x<0 for x in c)
  for (x,s),m in h.items():assert m*(p+1)<=len(words)*c.count(x),(c,s,x,m)
  N+=1;O+=len(words)
print('coefficient multisets',N,'distinct orderings',O,flush=True)
N=0
for n in range(2,8):
 for c in mm(range(-4,6),n):
  sm=[0]*(1<<n);hits=[0]*(n+1)
  for j in range(1,1<<n):
   k=j&-j;sm[j]=sm[j^k]+c[k.bit_length()-1]
   if sm[j]==2:hits[j.bit_count()]+=1
  w=sum(F(v,k*comb(n,k)) for k,v in enumerate(hits) if v)
  aud(c+(4-sum(c),),2,w);N+=1
print('exact original half-integral cube weights',N,flush=True)
f=D.parent/'astra_clifton4/n8_signed_orbits.tsv.gz';N=I=E=0
if f.exists():
 for line in gzip.open(f,'rt'):
  v=list(map(int,line.split()));d=v[0];c=v[1:10];l=v[10:];w=F(105*l[0]+15*l[1]+5*l[2]+3*l[3],840);aud(c,d,w);N+=1
  if d==1:
   I+=1
   if all(x>=0 or x==-1 for x in c):E+=1
 print('all eight-dimensional full-rank augmented orbits',N,'integral',I,'all negatives -1',E,flush=True)
