"""Complete second cold audit of the last genuine rank-one calibration-defect configurations. Load only individually certified integer cell weights. First file's two alternative-quadratic-cone ray and symmetry replay is a prerequisite; it rechecks the maximal-by-closure rectangles in the two input families. No signed-column requirement is needed for these bins."""
from pathlib import Path
from fractions import Fraction
from itertools import product
import sys,json
from residual_screen import *
p=Path(__file__).resolve().parent;t=p/'nativeGraph';out=t/'cal1';G=json.load((t/'forced233699955_1.json').open());P=json.load((t/'K5rank4_poly.json').open());S=[[tuple(q)for q in r]for r in G['S']];fx=[i for i in P['Xrows']if i not in {v[0]for v in P['hinge_rows']}];h=P['axes'];sup=[sum(1<<j for j,z in enumerate(r)if z!=O)for r in S];hs=[(sum(1<<i for i,u in enumerate(sup)if not sup[k]&~u),sup[k])for k in h];Ns=0
for E in [5,6]:
 J=[fx[j]for j in range(10)if E>>j&1];masks=[1<<i for i in J];assert len(J)==2;allv=json.load((out/f'{E}.cone.json').open());F=list(map(tuple,allv['c']));U=list(map(tuple,allv['u']));B=[[]for j in range(4)]
 for r in F:B[sum((1<<i)for i,x in enumerate(masks)if r[0]&x)].append(r)
 occ=[v for v in product(range(5),repeat=4)if sum(v)==4 and v[1]+v[3]>=2 and v[2]+v[3]>=2];assert len(occ)==14
 for sec in occ:
  fp=out/(f'{E}_'+''.join(map(str,sec))+'.bins.json');
  if not fp.exists():print('OPEN',E,sec,flush=True);continue
  A=json.load(fp.open());assert tuple(A['sec'])==sec and A['E']==E;groups=[g for u,g in zip(sec,B)if u]+[U];nds=[u for u in sec if u]+[5];assert list(map(len,groups))==A['counts'];weights={r:0 for g in groups for r in g};dem=0
  for w,need,v in A['w']:
   assert w>0
   if len(v)==4:
    i,j,k,l=v;assert sign(sub(mul(S[i][j],S[k][l]),mul(S[i][l],S[k][j])))>0;func=lambda a,b:bool((a>>i&b>>j&1)or(a>>k&b>>l&1));dn=2-sum(func(*r)for r in hs)
   elif v[0]<0:
    _,i=v;assert i in fx;func=lambda a,b:a>>i&1;dn=2;assert not any(func(*r)for r in hs)
   else:
    i,j=v;assert S[i][j]!=O;func=lambda a,b:a>>i&b>>j&1;dn=1-sum(func(*r)for r in hs)
   assert need==dn>0;dem+=w*dn
   for r in weights:weights[r]+=w*func(*r)
  caps=[max(weights[r]for r in g)for g in groups];assert caps==A['limits']and dem==A['demand']and dem>sum(i*j for i,j in zip(caps,nds));Ns+=1;print('PASS exact occupancy E',E,sec,'strict gap',dem-sum(i*j for i,j in zip(caps,nds)),flush=True)
if Ns==28:print('PASS ALL right-profile interpolation defect cannot have rank one on ANY real K5 five-node branch, because every complete true E orbit, m, and four-bin integer occupancy has now been excluded. Hence rank(CV)>=2. Original xc 11/12 unresolved.');
else:print('INCOMPLETE',Ns,'of 28 retained bins')
