"""Attach real rank-six calibrating hyperplanes and the possibility of
a true small 2x2 four-corner array to each physical five-column group.
Counts are after using necessary primitive signs, not existence."""
from real_rays import *
from q16_beta_forms import actual
from t10_last8_exact_pencil import shape,inc
from native_global_balance_joint_exact import S as SS,Gp
from collections import Counter
from functools import lru_cache
from itertools import combinations
import json
V=json.loads((P/'rank5_all_real_graph_zeros.json').read_text());L=json.loads((P/'t10_small5_atlas_cases.json').read_text());Q=actual()[-1]
U0=(1<<32)-1
R,C,_,_=actual()
A=[sum(1<<i for i,x in enumerate(r)if x!=O)for r in R]
@lru_cache(None)
def typ(z):
 K=[s for s,i in zip(SS,inc)if i&z==i];assert K
 x=[]
 for m in range(1,4096):
  if not all(m&s==m for s in K):continue
  u=0
  for i,a in enumerate(A):
   if m>>i&1:u|=a
  if u==U0^z:x.append(m)
 assert len(x)==1;return x[0]
def sig(q,m):
 w={x for i,x in enumerate(q)if m>>i&1};return w=={0} or {-1,1}<=w
def dim(K):return len(ker(K))
def main():
 F=Counter();C=[]
 for d,i,b,sel,m,orders in L:
  E,Z,meta=V[i];j=next(j for j in range(30)if(d^m)>>j&1)
  assert (d^m).bit_count()==1
  R=[Z[k]for k in sel];tty=list(map(typ,R))
  for idx,(q,f,act)in enumerate(Q):
   if any(not sig(q,m)for m in tty):continue
   K=[f]
   for x in R:K.extend(shape(x)[1])
   J=ker(K)
   if not J:continue
   flag=(set(E[j])&set(sel))!=set()
   F[meta[0][-1],len(J),int(flag)]+=1
   C.append((d,i,b,sel,m,orders,idx,len(J),flag))
 print('physical five-vertex smaller group plus all real q16 rank-six kernels',len(C),dict(F),flush=True)
 (P/'t10_small5_q16_candidates.json').write_text(json.dumps(C,separators=(',',':'))+'\n')
if __name__=='__main__':main()
