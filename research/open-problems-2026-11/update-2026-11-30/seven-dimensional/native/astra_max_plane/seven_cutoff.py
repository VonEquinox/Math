"""Arithmetic sharp coverage period using actual 7D primitive witnesses, allowing only no-carry composition.
Where binary symmetric anchor witnesses are claimed, every multiplicity is computed by finite differences.
"""
from math import comb
from fractions import Fraction as F
from pathlib import Path
import json
r=Path(__file__).parent/'certificate_examples'
def abc(k):
 h=[0]+[-(-k//t)for t in range(1,8)];x={t:sum((-1)**i*comb(t-1,i)*h[7-t+1+i]for i in range(t))for t in range(1,8)}
 if min(x.values())<0:return None
 m=sum(comb(7,t)*v for t,v in x.items());assert m==sum(h)
 return m
def go():
 C={0:(0,'zero'),1:(393,'393')};B={}
 def add(k,m,label):
  j=140*m-363*k
  if 0<=j<140 and (j not in C or k<C[j][0]):C[j]=(k,label)
 for k in range(1,2201):
  m=abc(k)
  if m:add(k,m,'binary')
 add(7*51,51+7*125,'six51')
 for f in r.glob('seven_round_*.json'):
  j=json.loads(f.read_text());add(j['k'],j['m'],f.name)
 for f in r.glob('seven_singledefect_*.json'):
  j=json.loads(f.read_text());add(j['k'],j['m'],f.name)
 for f in r.glob('one_tight_raw_n7.json'):
  j=json.loads(f.read_text());add(j['k'],j['size'],f.name)
 for j in range(1,140):
  for x in range(1,j):
   if x in C and j-x in C:
    a,b=C[x][0],C[j-x][0]
    if j not in C or a+b<C[j][0]:C[j]=(a+b,('sum',x,j-x))
 top=sorted(((k,j,why)for j,(k,why)in C.items()),reverse=True)
 print('uniform guaranteed k >=',top[0][0]-139,'top',top[:5],'base useful',[(j,k)for j,(k,v)in C.items()if not isinstance(v,tuple)])
 return C
if __name__=='__main__':go()
