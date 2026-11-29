#!/usr/bin/env python3
"""Independent seven-cube proof verifier: JSON in, integer dot products at all 127 distinct raw points out.
No numerical solver, transform, semigroup theorem, or other witness files are needed for the upper bounds.
"""
from pathlib import Path
from collections import Counter
import json
def check(fn):
 D=json.loads(Path(fn).read_text());N=D['normals'];assert D['dimension']==7 and len(N)==len({tuple(a)for a in N}) and all(len(a)==7 and all(type(b)is int for b in a)and max(a)<=1 and sum(a)>=1 for a in N)
 hits=[[s for s in range(1,128)if sum(a[i]for i in range(7)if s>>i&1)==1]for a in N]
 def raw(P):
  Y=[0]*128;m=0;seen=set()
  for i,x in P:
   assert type(i)is int and 0<=i<len(N)and i not in seen and type(x)is int and x>0;seen.add(i);m+=x
   for s in hits[i]:Y[s]+=x
  return m,Y
 m,y=raw(D['period']);assert m==363 and y==[0]+[140]*127
 cert={};lev={};res=set();leaves=0
 for v in D['cases']:
  j,k=v['j'],v['k'];assert type(k)is int and k>=0 and len(cert)==j and 0<=j<140 and k%140 not in res;res.add(k%140)
  if 'weights'in v:
   m,y=raw(v['weights']);leaves+=1
  else:
   a,b=v['add'];assert a in cert and b in cert and a+b==j and k==lev[a]+lev[b];m=cert[a][0]+cert[b][0];y=[u+w for u,w in zip(cert[a][1],cert[b][1])]
  assert y[0]==0 and min(y[1:])>=k and 140*m-363*k==j and (363*k+139)//140==m
  cert[j]=(m,y);lev[j]=k
 assert res==set(range(140));T=max(lev.values())-139;assert T==D['threshold']
 print('period=140,363; %d native positive leaves, %d no-carry sums: all 140 residue classes checked on 127 original nonzero points; for every k >= %d, f(7,k)=ceil(363k/140).'%(leaves,140-leaves,T))
 print('max representative:',max((k,j)for j,k in lev.items()),'number of definite harmonic equalities for 0<k<threshold:',sum(k>=lev[(-363*k)%140]for k in range(1,T)))
 return T
if __name__=='__main__':
 import sys
 check(sys.argv[1]if len(sys.argv)>1 else Path(__file__).parent/'certificate_examples/seven_eventual_raw_certificate.json')
