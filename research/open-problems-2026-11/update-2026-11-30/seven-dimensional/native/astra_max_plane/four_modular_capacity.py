"""Sharp weighted cost for any real unpunctured-at-nonzero k-cover in dimension four; recompute finite native Fourier residues and verify constructive periods on all 15 points."""
from four_truecuts import *
import json
def audit():
 from itertools import combinations_with_replacement as cw
 penalty=(0,5,4,3,2,3);stats={}
 for k,lb in enumerate(penalty):
  for u in range(k%2,lb,2):
   # At low slack u<=3, if a noncut is small its cardinality is 3 or 4; at most one such paid row.
   options=[()] + [(h,)for h in D if h not in cut and h.bit_count()<6 and 6-h.bit_count()<=u]
   n=0;surv=0
   for S in options:
    v=u-sum(6-h.bit_count()for h in S);x=sum((np.array(wt[h])for h in S),start=np.zeros(5,dtype=int))+k
    if v:
     ix=np.array(list(cw(range(15),v)),dtype=int);cover=np.array([sg[h]for h in pts])[ix].sum(axis=1);n+=len(cover);surv+=int(np.all((cover-x)%6==0,axis=1).sum())
    else:n+=1;surv+=int(not np.any(x%6))
   assert not surv,(k,u,surv);stats[k,u]=n
 print('finite forbidden target resources by k mod6 and slack',stats)
 js=json.loads((P/'certificate_examples/four_weighted_cost_period.json').read_text())
 for k,rows in js.items():
  k=int(k);cov=[0]*16;c=m=0
  for r in rows:
   den,a,b=r['den'],r['a'],r['mult'];hit=[s for s in pts if sum(a[i]for i in range(4)if s>>i&1)==den];h=sum(1<<s for s in hit);assert h in D and den and b>0;c+=int(h in cut)*b;m+=b
   for s in hit:cov[s]+=b
  delta=(9 if k==1 else penalty[k%6]);assert min(cov[1:])>=k and 6*m+2*c==15*k+delta;print('exact base',k,m,c,delta)
 assert set(map(int,js))==set(range(1,8));print('PASS full periodic upper and sharp all-k modular resource')
if __name__=='__main__':audit()
