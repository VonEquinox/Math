"""Exact nonnegative prices on individual genuine five-dimensional boolean sections of the 10 surviving double-star cases. Discovery LP is disposable; certify with integer scalar products over ALL 2629 true maximal five-dimensional traces."""
from itertools import permutations
from pathlib import Path
import json,sys,numpy as np
from scipy.optimize import linprog
from seven19_backbone_local import parts
P=Path(__file__).resolve().parent
def catalog():
 a=np.array([[s>>i&1 for i in range(5)]for s in range(1,32)],dtype=np.int16);v=set()
 for ln in (P.parent/'astra_clifton4/real_orbits5.tsv').read_text().splitlines():
  d,*ww,b=map(int,ln.split())
  for w in set(permutations(ww)):
   z=a@w==d;v.add(tuple(z))
 y=np.array(sorted(v),dtype=np.int8);assert len(y)==2629;return y
def cfg():
 R=np.array([[min((z:=sum(p[i]for i in range(5)if m>>i&1)),255^z)-1 for m in range(1,32)]for p in parts(6)]);assert len(R)==266;return R
def calc(dir,g=178388992):
 p=Path(dir);x=np.fromfile(p/f'{g}.need',dtype=np.int8).reshape(-1,127);ind=np.fromfile(p/f'{g}.keep',dtype='<i4');F=catalog().astype('i4');sl=cfg();price={};open=[];hs=[0,12,3,2,3,12];harm=np.array([hs[j.bit_count()]for j in range(1,32)]);B=np.ones(len(F));G=F.astype(float)
 for k in ind:
  r=x[k][sl].astype('i4');found=False
  for j in np.argsort(-(r@harm)):
   z=r[j];res=linprog(-z,A_ub=G,b_ub=B,bounds=(0,None),method='highs-ds');assert res.success
   if res.fun>=-6.00000001:continue
   for scale in [60,1200,100000]:
    y=np.maximum(0,np.rint(res.x*scale)).astype('i4');margin=z@y-6*(F@y).max()
    if margin>0:price[str(k)]=[int(j),y.tolist(),int(margin)];found=True;break
   if found:break
  if not found:open.append(int(k))
  print('5-dimensional integer source capacities',int(k),'closed',found,'remaining processed',open,flush=True)
 (p/f'{g}.five.json').write_text(json.dumps(price,separators=(',',':')));print('actual five-dimensional native strict separation',len(price),len(ind),'open',open,flush=True)
if __name__=='__main__':calc(*sys.argv[1:])
