"""Exploratory exact necessary 16 physical private-head capacity for the
rank8/N19 true q16 continuous slope, short shapes (9,4), long six.
Only attacks 4 or 3 pure small columns (all same true calibrated plane)."""
from real_rays import *
from original_eleven_cone_game import A
from itertools import combinations
from collections import Counter
import json
from t11_rank2_rank7_n21_921_mid import dom,ii,inter
S,_=data0();SR=[sum(1<<i for i,z in enumerate(v)if z!=O)for v in zip(*S)]
D=json.loads((P/'q16_theta_ray_lift.json').read_text());Q=json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text())
J=sorted(j for i,j,t in D['marks']);assert len(J)==len(set(J))==16
F4=[int(x)for x in (P/'t11_q16_four_anchor_budget_19_survivors.dat').read_text().split()]
S1=set(Q['3']);S2=set(Q['4']);assert len(F4)==38 and set(F4)<=S2
PP=[sum(1<<i for i,x in enumerate(r)if x>0)for r in A];NN=[sum(1<<i for i,x in enumerate(r)if x<0)for r in A]
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
N6=[sum(1<<k for k in x)for x in K]
def touch(h):return sum(1<<j for j in range(30)if (PP[j]|NN[j])&h)
def trim(h,d):
 z=0
 while z!=h:
  z=h;N=0
  for j in ii(d):
   if not h&PP[j]:N|=NN[j]
   if not h&NN[j]:N|=PP[j]
  h&=~N
 return h
C=Counter();live=[]
for size,F in ((4,F4),(3,sorted(S1))):
 for f in F:
  # At size3 the fourth small form is either unused or an additional
  # native shape lying in the SAME span, since 3 independent columns fix it.
  PP0=list(zip(*S));p=ref(PP0)[0];a=[tuple(r[i]for i in p)for r in PP0];k=ker([a[j]for j in ii(f)]);assert len(k)==1
  possible=[-1]if size==4 else [-1,*[j for j in range(30)if not(f>>j&1) and sumq(mul(x,y)for x,y in zip(a[j],k[0]))==O]]
  for b in possible:
   D0=f|(1<<b if b>=0 else 0)
   Hh=[j for j in J if not (D0>>j&1)];c=len(Hh)
   if c>15:continue
   C[size,'anchors']=C[size,'anchors']+1
   forced=[j for j in Hh if not dom(SR[j],f)]
   opt=[j for j in Hh if j not in forced]
   if len(forced)>6:continue
   for p0 in range(max(0,c-9-len(forced)),min(len(opt),6-len(forced))+1):
    for L in combinations(opt,p0):
     L=tuple(sorted((*L,*forced)));n=sum(1<<j for j in L);h=trim(inter(SR[j]for j in L),n);F=touch(h)&~(n|f);
     C[size,'head assignment']+=1
     if touch(h)&f!=f or F.bit_count()<11-size:continue
     C[size,'touch']+=1
     z=0
     for j in ii(f|F):z|=N6[j]
     if z!=63:continue
     live.append((size,f,b,n,h,F));C[size,'good']+=1
print('q16 raw singleton/private heads necessary',dict(C),len(live),flush=True)
(P/'t11_rank2_rank8_n19_q16_heads_candidates.json').write_text(json.dumps(live,separators=(',',':'))+'\n')
