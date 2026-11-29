"""For each joint true tree-height face tuple, the six off-plane labels are actually zero on D and may cover only Γ_D rectangles. Use integer original-cell weights on remaining cells, proposing weights by LP and checking every rectangle exactly."""
from polar_dd_audit import dd,S,here
from refined_cnf import O
from scipy.sparse import csr_matrix
from scipy.optimize import linprog
from pathlib import Path
from itertools import combinations
from collections import Counter
import numpy as np,json,sys
def run(D,n_only=None):
 cap=11-(n_only or 5);key='_'.join(map(str,D));X=json.loads((here/f'polar_four_tree_{key}.json').read_text());E=[(i,j)for i in range(30)for j in range(32)if S[i][j]!=O and j not in D];m=len(E);full=(1<<m)-1;YD,N=dd(D,'/tmp/ico_polar_dd');Y=set();rr=[];cc=[]
 def mask(r,c):return sum(1<<k for k,(i,j)in enumerate(E)if r>>i&c>>j&1)
 rrid={}
 for r,c in YD:
  z=mask(r,c)
  if z in Y or not z:continue
  h=len(Y);rrid[z]=h;Y.add(z);w=z
  while w:
   b=w&-w;rr.append(h);cc.append(b.bit_length()-1);w-=b
 A=csr_matrix((np.ones(len(rr),dtype=np.int8),(rr,cc)),shape=(len(Y),m));tr=[];ids=[];mp={}
 for p in X['profiles']:
  if not p['possible'] or (n_only is not None and p['s']!=n_only):continue
  for j,(ray,rect)in enumerate(p['face_tuples']):
   a=0
   for r,c in rect:a|=mask(r,c)
   if a not in mp:mp[a]=(p['p'],j)
   tr.append(a);ids.append((p['p'],j))
 worst=[]
 for a in sorted(set(tr),key=int.bit_count,reverse=True):
  if not any(not(a&~b)for b in worst):worst.append(a)
 indices=lambda a: [k for k in range(m)if a>>k&1];ee=[indices(full^a)for a in worst];q=len(worst);un=set(range(q));weak=[];proof=[]
 while un:
  j=min(un);e=ee[j];sub=A[:,e];z=linprog(-np.ones(len(e)),A_ub=sub,b_ub=np.ones(sub.shape[0]),bounds=(0,None),method='highs');assert z.success
  w=np.zeros(m,dtype=np.int64);w[e]=np.rint(z.x*10**7).astype(np.int64);mx=int(np.max(A@w));assert mx>0
  passed=[k for k in un if int(w[ee[k]].sum())>cap*mx]
  if j not in passed:weak.append(j);un.remove(j)
  un.difference_update(passed);proof.append((w.tolist(),mx,passed))
  print('D',D,'tuple',j,'of',len(worst),'LP ratio',-z.fun,'exact additional excluded',len(passed),'weak',len(weak),'remaining',len(un),flush=True)
 x={'D':D,'cells':E,'worst':[str(a)for a in worst],'who':[mp[a]for a in worst],'proofs':proof,'weak':weak,'all':len(tr),'cap':cap,'per':dict(Counter(p for p,j in ids))};(here/('polar_four_tree_coverage_'+key+(f'_s{n_only}' if n_only else '')+'.json')).write_text(json.dumps(x,separators=(',',':'))+'\n')
 print('FINAL',D,'possible joint tuples',len(tr),'maximal allowed marked traces',q,'ordinary exact fractional closures',q-len(weak),'weak remaining',len(weak),'projected original facet rectangles',len(Y),flush=True)
if __name__=='__main__':run(tuple(map(int,sys.argv[1:])))
