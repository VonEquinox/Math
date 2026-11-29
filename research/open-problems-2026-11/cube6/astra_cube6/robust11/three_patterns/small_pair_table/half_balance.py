"""Divide a near-even integer sheet multiset. Presence/absence of a positive is not a global infeasibility claim. The only reported mathematical positives are directly rechecked affine equations."""
from pathlib import Path
from itertools import combinations_with_replacement as cw
from collections import Counter
import sys,json,numpy as np,random,warnings
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore');p=Path(__file__).resolve().parent;r=p.parent;out=r/'positive_real_spectrum';phys=r.parents[1]/'pair_small_exact/q26_audit';rng=random.Random(42001)
def load(f):
 z=json.loads(f.read_text());return Counter((d,tuple(c))for d,c in(z['planes']if'planes'in z else[(1,c)for c in z['rows']]))
Q=[s for s in range(1,64)if s!=3];U=[(1,tuple(1-z.count(i)for i in range(7)))for z in cw(range(7),5)]
def msk(c,d):return sum(1<<s for s in Q if sum(c[j]for j in range(6)if s>>j&1)==d)
def f(k,m,R):
 y=[sum(sum(c[j]for j in range(6)if s>>j&1)==d for d,c in R)for s in range(64)];assert len(R)==m and min(y[j]for j in Q)>=k and y[0]==0
 fn=out/f'{"strict"if y[3]==0 else"free"}-k{k}-m{m}.json';z=dict(k=k,m=m,planes=R,hits=y,actual_h=y[3],group='balanced subdeck')
 if not fn.exists():fn.write_text(json.dumps(z,separators=(',',':')))
 print('NATIVE',fn.name,y[3],Counter(y[v]for v in Q),flush=True);return y[3]
def test(base,k,m,sym,bend,extra,ts):
 C=list(base);V=np.array([[( (msk(c,d)>>j)&1 )for d,c in C]for j in Q],int);b=np.array(list(base.values()),int);floor=b//2;od=b%2
 if extra:C.append(extra);ve=np.array([(msk(extra[1],extra[0])>>j)&1 for j in Q]);V=np.column_stack((V,ve));b=np.r_[b,1];od=np.r_[od,1];floor=np.r_[floor,0]
 inds=np.flatnonzero(od)if not bend else np.arange(len(C));l=np.maximum(0,floor-bend);u=np.minimum(b,floor+od+bend);s0=floor.copy();T=V[:,inds];lo=(k-V@s0);hi=(V@b-k-V@s0)if sym else np.full(62,100);cc=np.vstack((T,np.ones(len(inds))));z0=m-int(s0.sum())
 if (lo>hi).any():return False
 zz=milp([rng.uniform(.00001,.00002)for t in inds],integrality=np.ones(len(inds)),bounds=Bounds((l-s0)[inds],(u-s0)[inds]),constraints=LinearConstraint(cc,np.r_[lo,z0],np.r_[hi,z0]),options={'threads':1,'time_limit':ts,'mip_rel_gap':0.0})
 if zz.x is None:return False
 x=s0.copy();x[inds]+=np.rint(zz.x).astype(int)
 if not((V@x>=k).all() and sum(x)==m and (x>=0).all()):return False
 R=[a for j,a in zip(x,C)for _ in range(j)];return f(k,m,R)>=0
for k,m,files in [(13,32,list(phys.glob('FREE*json'))+[out/'strict-k26-m64.json']),(8,20,[out/'strict-k16-m40.json',out/'free-k16-m39.json']),(5,13,[out/'strict-k10-m25.json'])]:
 for fn in files:
  if (out/f'strict-k{k}-m{m}.json').exists():break
  B=load(fn);fromS=sum(b for a,b in B.items()if sum(a[1][:2])==a[0])==0
  if not fromS and(out/f'free-k{k}-m{m}.json').exists():continue
  print('begin',k,fn.name,flush=True)
  for e in range(1+(sum(B.values())<2*m)):
   candidates=[None]
   if e:
    candidates=[x for x in U if not fromS or sum(x[1][:2])!=x[0]];rng.shuffle(candidates)
   for sym,bd,tm in [(True,0,3),(False,0,4),(True,1,5),(False,1,5)]:
    for ix,extra in enumerate(candidates[:100]if not e else candidates[:18]):
     if sym and not e and sum(B.values())<2*m:continue
     if test(B,k,m,sym,bd,extra,tm):break
    else:continue
    break
   else:continue
   break
  print('end',fn.name,flush=True)
