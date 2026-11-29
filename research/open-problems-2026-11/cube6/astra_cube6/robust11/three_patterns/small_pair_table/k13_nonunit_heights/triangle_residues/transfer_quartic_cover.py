"""Produce a stand-alone certificate of *which* true quartic inequalities suffice after the sparse true high graph and local sign costs, and check integer numerators. The claimed set is sufficient; optimal cardinality only if also exhaustively proved."""
from pathlib import Path
import sys
p=Path(__file__).resolve().parent
s=(p/'transfer_refined_rows.py').read_text().rsplit("if __name__=='__main__':",1)[0];s=s.replace('def run(h,rad,mode):','def run(h,rad,mode):\n global prices,scope\n scope=(h,rad);prices=set()')
s=s.replace('if any(z>yy for z,yy in zip(v,sufs[len(es)-at])):return',"vv=tuple(z-yy for z,yy in zip(v,sufs[len(es)-at]));assert all(t%16==0 for t in vv);ww=tuple(t//16 for t in vv)\n     if max(ww)>0:prices.add(ww);return")
exec(s)
import numpy as np
import scipy.optimize as so
from itertools import combinations
from math import lcm
import warnings
warnings.filterwarnings('ignore')
def price(h,rad):
 run(h,rad,'all');a=np.array(sorted(prices),dtype=np.int16)
 L=so.linprog(np.ones(35),A_ub=-a,b_ub=-np.ones(len(a)),bounds=(0,None),method='highs',options={'threads':1})
 if L.x is not None:
  for den in [1,2,3,4,5,6,10,15,30,100,1000,1000000]:
   w=np.rint(L.x*den).astype(np.int64);v=a.astype(np.int64)@w
   if w.min()>=0 and v.min()>0:print('PASS single aggregate true integer price nonzero',[(Q[i],int(n))for i,n in enumerate(w)if n],'minimum margin units16',v.min(),flush=True);break
 masks=sorted({sum(1<<i for i,t in enumerate(xx)if t>0)for xx in prices},key=int.bit_count);simple=[]
 for m in masks:
  if not any(t&m==t for t in simple):simple.append(m)
 assert simple and all(m>0 for m in simple);sm=np.array([[bool((m>>i)&1)for i in range(35)]for m in simple]);res=so.milp(np.ones(35),integrality=np.ones(35),bounds=so.Bounds(0,1),constraints=so.LinearConstraint(sm,1,np.inf),options={'threads':1,'time_limit':10})
 if res.x is None:fix=list(range(35))
 else:fix=np.flatnonzero(res.x>.5).tolist()
 assert all((a[:,fix]>0).any(axis=1));um=0
 for i in fix:um|=1<<i
 forced=[t.bit_length()-1 for t in simple if t.bit_count()==1]
 print('PASS only these quartets suffice',h,rad,'nodes distinct integral price profiles',len(a),'distinct violation masks',len(masks),'minimal-by-containment',len(simple),'in every coordinate cover forced',[(i,Q[i])for i in forced],'valid cover',[(i,Q[i])for i in fix],flush=True)
 json.dump({'h':h,'radius':rad,'all_minimal_containment_masks':simple,'sufficient_coordinates':fix,'nonzero_profiles':len(a)},(p/f'h5-transfer-quartic-prices-h{h}-r{rad}.json').open('w'),separators=(',',':'))
for z in sys.argv[1].split(','):h,r=map(int,z.split(':'));price(h,r)
