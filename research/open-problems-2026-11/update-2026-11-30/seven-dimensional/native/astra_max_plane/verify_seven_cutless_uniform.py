"""Independent 7D native verifier, exactly optimal fractional no-cut facet counts and primitive positive period."""
import json,sys
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from math import lcm
R=Path(__file__).parent
w=(660,5,184,243);q=(8,28,56,35);cap=8820
rep=[(1,(-2,-2,1,1,1,1,1,1)),(1,(-1,-1,-1,1,1,1,1,1)),(1,(-1,0,0,0,0,1,1,1)),(2,(0,0,0,0,1,1,1,1))]
s=[(6,0,0,20),(5,0,30,0),(3,12,21,12),(0,6,24,18)];bs=[28,56,280,70];N=[1455,834,19220,2720]
def main(f):
 assert sum(x*y for x,y in zip(q,w))==24229 and F(24229,8820).denominator==8820
 assert all(sum(x*y for x,y in zip(v,w))==cap for v in s)
 assert all(sum(n*v[t]for n,v in zip(N,s))==8820*q[t]for t in range(4))and sum(N)==24229
 assert lcm(*[F(n,8820*c).denominator for n,c in zip(N,bs)])==246960
 J=json.loads(Path(f).read_text());seen=set();H=[0]*128;D=Counter()
 for v in J['planes']:
  u=tuple(v['normal']);d=v['den'];n=v['mult'];assert len(u)==7 and type(n)is int and n>0 and (d,u)not in seen;seen.add((d,u));a=u+(2*d-sum(u),);j=rep.index((d,tuple(sorted(a))));D[j]+=n
  for S in range(128):
   if sum(x for i,x in enumerate(u)if S>>i&1)==d:H[S]+=n
 assert J['k']==8820 and J['m']==24229 and H==[0]+[8820]*127 and [D[j]for j in range(4)]==N
 print('native levels {0:1,8820:127}, maximal-noncut types',dict(sorted(D.items())),'total',sum(D.values()),'actual first unrestricted 8820, S8 246960')
if __name__=='__main__': main(sys.argv[1]if len(sys.argv)>1 else R/'certificate_examples/cutless7_first_q01_c5c3.json')
