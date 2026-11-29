"""Portable exact run of signed real primitive theta-height circuits."""
from q16_theta_ray_lift import actual,R
from real_rays import *
from math import lcm
from collections import Counter
import json,tempfile,subprocess
from fractions import Fraction
R0=actual()[0]
Q=[tuple(sumq(mul(a,b)for a,b in zip(x,y))for x in zip(*R0))for _,y in R]
a=ref(list(Q))[0];assert len(a)==6
B=[]
for q in Q:
 z=[q[i]for i in a]
 d=lcm(*(Fraction(t).denominator for v in z for t in v))
 B.append([int(t*d)for v in z for t in v])
I=[q for i in range(6)for j in range(16)for q in B[j][2*i:2*i+2]]
with tempfile.TemporaryDirectory(prefix='ico_q16c_')as t:
 e=Path(t)/'go';subprocess.run(['g++','-O3','-march=native',P/'q16_raw_circuits.cpp','-o',e],check=True)
 r=subprocess.run([e],input=' '.join(map(str,I))+'\n',text=True,capture_output=True,check=True)
 print(r.stderr.strip(),flush=True)
 O=[list(map(int,line.split()))for line in r.stdout.splitlines()]
 assert all((x&y)==0 for x,y in O)and len(O)==len({x|y for x,y in O})
 # Independently recheck each SIGNED circuit using literal raw 6 rows
 # over fractions in Q(phi). Charge only a onesided hit witnessed.
 for a,b in O:
  ix=[i for i in range(16)if(a|b)>>i&1]
  K=ker([[(B[j][2*k],B[j][2*k+1])for j in ix]for k in range(6)])
  assert len(K)==1
  m=sum(1<<i for i,z in zip(ix,K[0])if sign(z)>0)
  n=sum(1<<i for i,z in zip(ix,K[0])if sign(z)<0)
  assert (m,n)in [(a,b),(b,a)]
 (P/'q16_raw_theta_circuits.json').write_text(json.dumps(O,separators=(',',':'))+'\n')
 print('PASS all literal raw signed dependencies',len(O),flush=True)
