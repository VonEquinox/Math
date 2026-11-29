"""Balanced 4D section/real lift rank <=5, one projected pencil direction. Work in P^4(Fp) only to obtain a finite guaranteed superset of all real common face patterns. Projected-zero heights are exactly positive multiples of an original target S_j, hence direct singletons."""
from polar_balanced_plucker import *
from polar_dd_audit import dd
from polar_rankone_direction_sieve import product
from scipy.optimize import linprog
from functools import lru_cache
from pathlib import Path
import numpy as np
def main(p=5,ph=3):
 _,_,ms,V=pre([]);opp={i:vs.index(tuple(neg(x)for x in v))for i,v in enumerate(vs)};ps=[(i,j)for i,j in opp.items()if i<j];fix=[add(S[i][0],S[j][0])for i,j in ps]
 def proj(v):
  x=[add(v[i],v[j])for i,j in ps];return tuple(sub(mul(z,fix[0]),mul(x[0],y))for z,y in zip(x[1:],fix[1:]))
 W=list(map(proj,V));ix=ref(W)[0];assert len(ix)==5;W=[tuple(r[i]for i in ix)for r in W];F,_=dd([],'/tmp/ico_polar_dd');direct={1<<j for j in range(32)};record=[]
 dr=[(0,)*i+(1,)+a for i in range(5)for a in product(range(p),repeat=4-i)];fp=np.array(dr,dtype=np.int64)
 @lru_cache(None)
 def bits(anns):
  if not anns:return (1<<len(dr))-1
  cs=[]
  for r in anns:
   den=lcm(*(a.denominator for x in r for a in x));pack=[int(den*a)for x in r for a in x];g=gcd(*pack);cs.append([((pack[2*i]//g)+(pack[2*i+1]//g)*ph)%p for i in range(5)])
  a=np.all((fp@np.array(cs,dtype=np.int64).T)%p==0,axis=1);return int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little')
 for r,c in F:
  if c.bit_count()<2:continue
  P=[v for m,v in zip(ms,W)if not(m&~r)and any(x!=O for x in v)]
  if not P:continue
  G=tuple(tuple(v)for v in ker(P));mask=bits(G)
  if mask:record.append((c,mask))
 import os
 if os.environ.get('ICO_ONLY_SLOPES')=='1':
  lists=[[] for _ in dr]
  for k,(c,v) in enumerate(record):
   while v:
    u=v&-v;lists[u.bit_length()-1].append(k);v-=u
  Path(f'polar_balanced_4d_slopes_p{p}r{ph}.json').write_text(json.dumps({'prime':p,'phi':ph,'slopes':dr,'masks':[c for c,w in record],'allowed':lists},separators=(',',':'))+'\n');print('PASS raw homogeneous finite-field safe catalogues',p,ph,len(dr),'multi-target face masks',len(record),flush=True);return
 # Include ALL minimal true positives: each non-direct target needs >=2 true touching labels; direct labels give two credits, not an artificial second charged label.
 allf=[]
 for i in range(len(dr)):
  F0=sorted({c for c,m in record if m>>i&1},key=int.bit_count,reverse=True);f=[]
  for c in F0:
   if all(c&~z for z in f):f.append(c)
  allf.append(tuple(sorted(f)))
 Path(f'polar_balanced_4d_slopes_p{p}r{ph}.json').write_text(json.dumps({'prime':p,'phi':ph,'slopes':dr,'masks':[c for c,w in record],'allowed':[[j for j,(c,w)in enumerate(record)if w>>i&1]for i in range(len(dr))]},separators=(',',':'))+'\n')
 unique=sorted(set(allf),key=lambda f:-sum((1<<c.bit_count())for c in f));maximal=[]
 for f in unique:
  if not any(all(any(not(c&~h)for h in z)for c in f)for z in maximal):maximal.append(f)
 print('common projective height slope F',p,ph,'slopes',len(dr),'distinct maximal multi-target faces in each',len(unique),'globally maximal',len(maximal),'face count range',min(map(len,maximal)),max(map(len,maximal)),flush=True)
 out=[];lb=None;Hs=Counter()
 for i,F in enumerate(maximal):
  A=np.array([[int(c>>j&1)for j in range(32)]for c in F]+[[2*int(k==j)for j in range(32)]for k in range(32)],dtype=np.int64);lp=linprog(-2*np.ones(32),A_ub=A,b_ub=np.ones(len(A)),bounds=(0,None),method='highs');assert lp.success
  w=np.rint(lp.x*10**7).astype(np.int64);h=int((A@w).max());d=int(w.sum())*2;rat=d/h;lb=min(rat,lb)if lb else rat;Hs[round(rat,2)]+=1;out.append([list(F),w.tolist(),d,h])
 print('exact certified slope minimum 2-cover requirement',lb,'ratios',dict(sorted(Hs.items())[:12]),flush=True);Path(f'polar_balanced_4d_sieve_p{p}r{ph}.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':main(*map(int,sys.argv[1:]))
