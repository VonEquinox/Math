"""Certified midpoint rank lower bounds on a support from private rows/columns and missing antipodal pairs."""
from adaptive_full import get_components
from even_rank_one import *
from near_symmetric_support import E
from functools import lru_cache
def chains(miss,present,n):
 # unknown remains unknown; no assertion of positivity for nonprivate allowed entries.
 r=len(miss);z={0:((1<<n)-1,None)};kbest=0
 for mask in range(1<<r):
  if mask not in z:continue
  allowed,_=z[mask]
  if allowed and mask.bit_count()>kbest.bit_count():kbest=mask
  for l in range(r):
   if mask>>l&1 or not (allowed&present[l]):continue
   q=mask|1<<l
   if q not in z:z[q]=(allowed&miss[l],(l,(allowed&present[l]&-(allowed&present[l])).bit_length()-1))
 large=kbest;seq=[]
 while large:
  l,i=z[large][1];seq.append((i,l));large^=1<<l
 s=(z[kbest][0]&-z[kbest][0]).bit_length()-1;assert all((miss[l]>>s)&1 for i,l in seq)
 for h,(i,l) in enumerate(seq):
  assert (present[l]>>i)&1 and all((miss[b]>>i)&1 for j,b in seq[h+1:])
 return len(seq)+1,(s,seq)

def checks(r):
 S=load(False);R=[sum(1<<i for i,ss in enumerate(S)if all(v!=O for j,v in enumerate(ss)if b>>j&1))for b in r];CA=[sum(1<<l for l,(a,b)in enumerate(zip(R,r))if a>>i&1 and b>>j&1)for i,j in E];assert all(CA);C=[];wides=[]
 for side,P in enumerate([road,vc]):
  vv=r if side else R;mis=[sum(1<<q for q,(i,h)in enumerate(P)if not (a>>i&1 or a>>h&1))for a in vv];D={v:i for i,p in enumerate(P)for v in p};pos=[0]*len(r)
  for p,z in zip(E,CA):
   if not z&(z-1):pos[z.bit_length()-1]|=1<<D[p[side]]
  rank,wit=chains(mis,pos,len(P));C.append(rank);wides.append(wit)
 return tuple(C),wides

def run(path):
 from collections import Counter
 sols=get_components(path,800);C=Counter();example={}
 for r in sols:
  (a,b),w=checks(r);C[a,b]+=1
  if (a,b)not in example:example[a,b]={'column_masks':r,'chains':w}
 print(path.name,'states',len(sols),'certified rank lower pairs',sorted(C.items()),'ruled out by sum>9',sum(v for (a,b),v in C.items()if a+b>9),flush=True)
 (here/(path.stem+'_midrank_chains.json')).write_text(json.dumps([{'lb':[a,b],'count':C[a,b],**x}for (a,b),x in example.items()])+'\n')
if __name__=='__main__':
 for p in sys.argv[1:]:run(Path(p))
