"""Independent actual budgets: enumerate all donor subsets and numerical-uniform payment test on specified entries, explicitly plant each hole, physically count the nine-square child, compare native every physical prefix of distinct signed supports."""
from pathlib import Path
import json,subprocess as sp,random,gzip
from itertools import combinations
from qa_rect_cone_minor43 import tr,O,test as old
from weighted_private_payers import paying_sets
rng=random.Random(29181845);W=Path('.')
def direct(R,Z,n):
 X,E=(R,Z)if len(R)==10 else(tr(R,n),tr(Z,n))
 for t in range(10):
  tar=[k for k in range(9)if(X[t]>>k)&1]
  if not E[t]:return True
  dd=[k for k in range(10)if k!=t];M=[[(E[v]>>j)&1 if X[v]>>j&1 else None for v in dd]for j in tar];P,Z0=paying_sets(M,[(E[t]>>j)&1 for j in tar])
  for h in range(1,len(Z0)+1):
   for J in combinations(Z0,h):
    if any(not any(c>>j&1 for _,_,c in J)for j in range(len(tar))if P>>j&1):continue
    c=sum(z for _,z,_ in J)
    if c<len(tar):return True
    if c>len(tar):continue
    A=X.copy()
    for j,_,_ in J:A[dd[j]]|=X[t]
    A.pop(t);B=tr(A,9);word=(tuple(sorted(map(int.bit_count,A),reverse=True)),tuple(sorted(map(int.bit_count,B),reverse=True)))
    if word not in O:return True
 return False
def run():
 OX=json.loads(gzip.decompress((W/'ordered43_unseen_1354_physical.json.gz').read_bytes()));pool=[tr(q,10)for v in OX.values()if v['p']==10 for q in v['heldout'][:9]];X=[]
 for i in range(1100):
  if i%5==3:
   # Genuine restrictions where all positive common cells block old obligatory-holes rule but can be pooled if private. Others obstruct by having no spare charged holes.
   rows=[{0}for _ in range(10)]
   for t,j in rng.sample([(t,j)for t in range(10)for j in range(1,9)],33):rows[t].add(j)
   R=[sum(1<<j for j in w)for w in rows];Z=[(w&rng.getrandbits(9))|1 for w in R]
  else:R=rng.choice(pool)[:];rng.shuffle(R);Z=[(w&rng.getrandbits(9))if i%7 else w for w in R]
  n=9
  if i%2:R=tr(R,n);Z=tr(Z,n);n=10
  assert sum(w.bit_count()for w in R)==43;X.append((R,Z,n))
 # Non-redundancy controls: every donor that can repay a target would need to fill more charges than available or lacks a private/common slot. Fully known generic positive data also obstruct. Do not claim outside true 43 bank based on these controls.
 X.extend([([(1<<q)-1]*p,[(1<<q)-1]*p,q)for p,q in [(9,10),(10,9)]])
 dst=Path('/tmp/euler_nmf_work/qa_chargedcover43');src=dst.with_suffix('.cpp');src.write_text((W/'qa_rect_cone_minor43.cpp').read_text().replace('"rect_cone_minor43.hpp"','"charged_donor_cover43.hpp"').replace('rectcone43::check','charged43::check'));sp.run(['g++','-O2','-std=c++17','-I.',src,'-o',dst],check=True)
 data=''.join(f'{len(r)} {q} '+' '.join(map(str,r+z))+'\n'for r,z,q in X);out=list(map(int,sp.run([dst],input=data,capture_output=True,text=True,check=True).stdout.split()));assert len(out)==len(X)
 c0=c1=u=mid=0
 for n,(r,z,q)in zip(out,X):
  nv=direct(r,z,q);ov=old(r,z,q);assert not ov or nv;assert nv==bool(n>>len(r)&1),(n,r,z,q,nv);assert nv or not n
  c0+=ov;c1+=nv and not ov;u+=not nv;mid+=bool(n&((1<<len(r))-1))
 assert c1 and u;print('PASS',len(out),'true physical support/relabel/control snapshots tested with every prefix. Old pair/hole-only charged criterion',c0,'new extra',c1,'full non-detections',u,'preterminal',mid,flush=True)
if __name__=='__main__':run()
