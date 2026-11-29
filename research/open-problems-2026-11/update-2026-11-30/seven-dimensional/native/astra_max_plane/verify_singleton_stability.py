#!/usr/bin/env python3
"""Original vertex counts, exact ladder identity by permutations, published-geometry catalogue crosschecks."""
from itertools import combinations_with_replacement as multisets,permutations
from math import factorial
from fractions import Fraction as F
from collections import Counter
import csv,gzip,sys,pathlib
D=pathlib.Path(__file__).resolve().parent
def formula(c,d):
 n=len(c);w=0;z=[0]*(1<<n)
 for m in range(1,1<<n):
  bit=m&-m;z[m]=z[m^bit]+c[bit.bit_length()-1]
  if z[m]==d:
   k=m.bit_count();w+=factorial(k-1)*factorial(n-k)
 return F(w,factorial(n))
def check(w,c,d):
 p=c.count(d);b=sum(v>=2*d and not v%d for v in c);fr=sum(bool(v%d) for v in c)
 assert (w==1)==(b==0 and not fr),(c,d,w)
 if w==1:return
 bnd=max(F(1,2),F(p,p+1));assert w<=bnd,(c,d,w,bnd)
 if p<=1:
  v=[x for x in c if x and x!=d]
  half=all((2*x)%d==0 and 2*x<=d for x in v)
  exact=half if p==0 else half or len(v)==2 or set(v)=={2*d,-d}
  assert (w==F(1,2))==exact,(c,d,w,p,v,exact)
  return
 rest=[v for v in c if v!=d and v]
 exact=(not fr and b==1 and (max(rest)==2*d or len(rest)==2)) or (fr==2 and len(rest)==2)
 assert (w==bnd)==exact,(c,d,w,p,rest,exact)
ct=0
for n in range(2,8):
 for c in multisets((-5,-4,-3,-2,-1,0,1,2,3,4,5),n):
  d=2;w=formula(c,d);check(w,list(c)+[2*d-sum(c)],d);ct+=1
print('original vertex enumerations (real half-integers):',ct,flush=True)
cp=0;orders=0
for n in range(1,7):
 for c in multisets((-3,-2,-1,0,1,3,4),n):
  # all visible entries in units 1/2, none equals 1
  good=joint=zero=0
  for o in set(permutations(c)):
   s=0;u=0
   for x in o:
    s+=x
    if s>0:u=s;break
   s=0;v=0
   for x in reversed(o):
    s+=x
    if s<0:v=s;break
   good+=(u==2);joint+=(u>0 and v<0 and u+v==2);orders+=1
  assert good==joint,(c,good,joint);cp+=1
print('two-ladder exact identity:',cp,'multisets,',orders,'distinct orders',flush=True)
N=0
for row in list(csv.reader(open(D/'orbits_n6.csv')))[1:]:
 d=int(row[1]);c=list(map(int,row[2].split()));check(F(int(row[4]),int(row[5])),c+[2*d-sum(c)],d);N+=1
for row in list(csv.reader(open(D/'seven_augmented_orbits.tsv'),delimiter='\t'))[1:]:
 d=int(row[0]);c=list(map(int,row[1].split()));check(F(int(row[3]),5040),c,d);N+=1
print('dimensions 6/7: exact precomputed full rank orbit checks',N,flush=True)
D8=D.parent/'astra_clifton4/n8_signed_orbits.tsv.gz'
if D8.exists():
 ct8=0
 for line in gzip.open(D8,'rt'):
  a=list(map(int,line.split()));d=a[0];c=a[1:10];q=a[10:];w=F(105*q[0]+15*q[1]+5*q[2]+3*q[3],840);check(w,c,d);ct8+=1
 print('dimension 8 full rank orbit checks:',ct8)
