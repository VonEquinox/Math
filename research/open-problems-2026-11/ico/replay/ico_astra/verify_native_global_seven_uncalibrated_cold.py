"""Cold reconstruction directly from independent zonotope geometry, without
using the primitive positive-coordinate matrix from the forward DD to check
the seven-ray minors or canonical ratio variability. Compare ALL true ray
supports against the reverse-order DD and check the calibrated capacity
counts by meet-in-the-middle. An explicit positive factor scaling is harmless."""
from verify_native_universal_balanced_upper12 import u,v,M
from original_eleven_cone_game import A,B,h
from itertools import combinations
from collections import Counter
from math import comb
from pathlib import Path
import subprocess
p=251;phi=134
def red(x):return int(x.numerator)*pow(int(x.denominator),-1,p)%p
def val(x):return (red(x[0])+phi*red(x[1]))%p
rows=[[val(x)for x in r]for r in u];R=[sum(1<<i for i,x in enumerate(r)if x!=(0,0))for r in u];H=[sum(1<<j for j,x in enumerate(r)if x!=(0,0))for r in v];assert len(set(R))==len(set(H))==12
q=subprocess.run(['/tmp/ico_gam_dd_rank'],text=True,input=' '.join(map(str,[len(A),*(x for a in A for x in a)]))+'\n',capture_output=True,check=True);n,a,b,*w=map(int,q.stdout.split());assert n==54 and set(o for o in w if any(not(o&b)for b in B))==set(R)
S=[sum(1<<i for i,c in enumerate(H)if c>>j&1)for j in range(30)];assert all(s.bit_count()==4 for s in S)
def rank(Is):
 Q=[rows[i][:]for i in Is];pivs=[]
 for a in Q:
  for b,k in pivs:
   d=a[k];a=[(x-d*y)%p for x,y in zip(a,b)]
  if all(x==0 for x in a):continue
  k=next(i for i,x in enumerate(a)if x);g=pow(a[k],-1,p);pivs.append(([(x*g)%p for x in a],k))
 return len(pivs)
assert all(rank([i for i in range(12)if s>>i&1])==4 for s in S);assert Counter(rank(I)for I in combinations(range(12),7))=={5:120,6:480,7:192}
c=[]
for a in range(1,1<<12):
 C=sum(1<<j for j,s in enumerate(S)if s&a==a);area=C.bit_count()*a.bit_count();assert area<=10
 if C.bit_count()>=2:c.append((a,C))
 if area==10 and a.bit_count()>1:
  I=[i for i in range(12)if a>>i&1];assert len(I)==2;i,k=I
  rr={val(v[i][j])*pow(val(v[k][j]),-1,p)%p for j in range(30)if C>>j&1};assert len(rr)==3
assert len(c)==62;f=h/'nativeGraph/globalBalanceColdGeometry.dat';f.write_text(str(len(c))+'\n'+' '.join(map(str,S))+'\n'+'\n'.join(f'{a} {b}'for a,b in c)+'\n');subprocess.run(['/tmp/ico9sixpure/globalBalancedCapB',str(f)],check=True)
print('PASS independent explicit zonotope plus reverse rank-DD: all 30 true column bases, 120 forced cells, all 4095 tile areas and nonlinear tiles, 792 native 7-ray ranks, all 61,474,519 six-source subsets. In combination with the independent 8-vertex topology and planar type census, t>=7 and >=26 columns need >=2 uncalibrated sources.')
