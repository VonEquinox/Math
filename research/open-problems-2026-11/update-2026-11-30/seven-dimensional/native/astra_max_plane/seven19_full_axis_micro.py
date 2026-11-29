"""Exact relaxation of seven residual original sheets conditional on known 6-cut responders. Include all genuine high-cardinality original maximal directions, every exact physical one/two-fold responder (even nonmaximal), and bound omitted small-cardinality rows by per-layer independent incidence; no spectral assumptions from five-cut proofs. Strict integer prices certified on ALL of this safe envelope."""
from pathlib import Path
import sys,numpy as np,json,os
from functools import lru_cache
from itertools import permutations
from seven19_joint_twofold_original import physical,Sep,groups
import seven19_joint_twofold_original as oracle
from seven19_layers import signatures
from seven19_twofold_sources import CUT,E,cut
@lru_cache(None)
def high(nn):
 out=set()
 for s,rr in signatures().items():
  if sum(s)<nn:continue
  for d,*a in rr:
   for b in set(permutations(a)):
    v=[0]
    for x in b[:7]:v +=[t+x for t in v]
    out.add(sum(1<<i for i,u in enumerate(v)if u==d))
 return out
@lru_cache(None)
def low(nn):
 a=np.array([v for v in signatures()if sum(v)<nn],dtype='i4');return np.array([c for c in a if not np.any(np.all(a>=c,axis=1)&np.any(a>c,axis=1))],dtype='i4')
def go(root,k,output,nn):
 root=Path(root);out=Path(output);out.mkdir(exist_ok=True,parents=True);K=int(k);n=int(nn);Hpool=high(n);oracle.shapes=lambda:low(n)
 print('all real high-cardinality 7D physical masks',len(Hpool),'omitted smaller-cardinality dominated profiles',len(low(n)),flush=True)
 for d in sorted(root.glob(f'*-{K}')):
  if not(d/'x.keep').exists():continue
  g=int(d.name.split('-')[0]);lines=(d/'input').read_text().splitlines();N=int(lines[0].split()[2]);H=[int(v[0])+(int(v[1])<<64)for l in lines[2:2+N]for v in[l.split()]];ids=np.fromfile(d/'x.keep','<i4');a=np.fromfile(d/'x.key','<i4').reshape(-1,K)
  for i in ids:
   s=out/f'{g}-{i}.json'
   if s.exists():continue
   extra=[H[j]for j in a[i]];X,D,L,b=physical(g,extra,pool=Hpool);m=Sep(X,D,L);v,st=m.run(X,D,L);s.write_text(json.dumps(dict(g=g,i=int(i),n=n,nn=len(X),steps=st,proof=v),separators=(',',':')));print(g,i,len(X),st,('GAP '+str(v[-1])if v is not None else'OPEN'),flush=True)
if __name__=='__main__':go(*sys.argv[1:])
