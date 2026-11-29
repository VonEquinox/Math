"""Pure exact J(2)..J(7) audit, from row averaging and a separately implemented direct dual check over all sorted primitive candidates (incl redundant ones)."""
from pathlib import Path
from fractions import Fraction as F
from math import comb,lcm
from tempfile import TemporaryDirectory
from itertools import combinations
import subprocess,json
p=Path(__file__).resolve().parent;q=json.loads((p/'through_2_7.json').read_text());assert set(map(int,q))==set(range(2,8))
with TemporaryDirectory()as tmp:
 exe=Path(tmp)/'raw';subprocess.run(['g++','-O3','-std=c++17',p/'through_dual_direct.cpp','-o',exe],check=True)
 for sb,cert in q.items():
  b=int(sb);val=F(cert['value']);dual=[F(x)for x in cert['dual_class_prices']];assert len(dual)==b-1 and min(dual)>=0 and sum(dual)==val
  per=[y/comb(b,j)for j,y in enumerate(dual,1)];den=lcm(*(v.denominator for v in per));arg=[int(v*den)for v in per]
  cover=[F(0)for j in per];ss=F(0)
  for a,x in cert['primal']:
   x=F(x);d=sum(a);assert len(a)==b and d>0 and x>0;ss+=x
   for j in range(1,b):cover[j-1]+=x*sum(sum(z)==d for z in combinations(a,j))/comb(b,j)
  assert min(cover)>=1 and ss==val;print('b',b,'exact primal',val,'raw orbit means',','.join(map(str,cover)),flush=True);subprocess.run([exe,str(b),str(den),*map(str,arg)],check=True)
print('PASS fixed-full-point minimal mass and terminal thresholds for n=3,...,8, independently of scipy and of the signature-generating discovery code.')
