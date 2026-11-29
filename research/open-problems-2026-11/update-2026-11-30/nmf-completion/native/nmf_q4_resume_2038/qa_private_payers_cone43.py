"""Independent exact complete-signed criterion: really pick all donors avoiding positives at target zeros; test universal private-payer per target. Includes a deliberately weaker prior test for the same actual signed snapshots."""
from pathlib import Path
from random import Random
from fractions import Fraction as F
import json,gzip,subprocess as sp
from universal_private_donor_cone import test as universal
W=Path('.');r=Random(29181831)
def tr(R,q):return [sum(1<<i for i,w in enumerate(R)if w>>j&1)for j in range(q)]
def direct(R,Z,q):
 lost=weak=False
 for rr,zz,n in [(R,Z,q),(tr(R,q),tr(Z,q),len(R))]:
  if len(rr)!=9:continue
  for t in range(9):
   co=[j for j in range(n)if rr[t]>>j&1];tar=[zz[t]>>j&1 for j in co]
   if not any(tar):lost=weak=True;continue
   D=[k for k in range(9)if k!=t and not (zz[k]&(rr[t]^zz[t]))]
   if not D:continue
   V=[[(zz[k]>>j&1)if(rr[k]>>j&1)else None for k in D]for j in co]
   a=universal(V,tar)[0];b=all(not u or None in row for u,row in zip(tar,V));lost|=a;weak|=b
 return lost,weak
def main():
 source=json.loads(gzip.decompress((W/'ordered43_unseen_1354_physical.json.gz').read_bytes()));A=[]
 for block in source.values():
  p=block['p']
  for v in block['heldout'][:12]:A.append((p,tr(v,p)))
 Q=[]
 for h in range(1300):
  p,R=A[h%len(A)];R=R[:];r.shuffle(R);n=9
  if h%6<5:Z=[v&r.getrandbits(n)for v in R]
  else:Z=R[:]
  if h%2:R=tr(R,n);Z=tr(Z,n);n=p
  Q.append((R,Z,n))
 for p,q in [(9,9),(9,10),(10,9)]:
  E=[(1<<q)-1]*p;Q.append((E,E[:],q));Q.append((E,[(1<<i)if i<q else 1 for i in range(p)],q))
 from true_private_payer_family import family,arrays
 n,m=family(8);a,b=arrays(n,m);Q.append((a,b,n));Q.append((tr(a,9),tr(b,9),n))
 inp=''.join(f'{len(R)} {q} '+' '.join(map(str,R+Z))+'\n'for R,Z,q in Q);src=(W/'qa_rect_cone_minor43.cpp').read_text().replace('"rect_cone_minor43.hpp"','"private_payers_cone43.hpp"').replace('rectcone43::check','privpayer43::check')
 dst=Path('/tmp/euler_nmf_work/qa_private_payers43');cc=dst.with_suffix('.cpp');cc.write_text(src);sp.run(['g++','-O2','-std=c++17','-I.',cc,'-o',dst],check=True);o=sp.run([dst],input=inp,text=True,capture_output=True,check=True);results=list(map(int,o.stdout.split()));assert len(results)==len(Q);w=n=before=alive=0
 for (R,Z,q),flags in zip(Q,results):
  full,old=direct(R,Z,q);assert bool(flags>>len(R)&1)==full,(R,Z,q,flags,full,old)
  if not full:assert not flags;alive+=1
  else:before+=bool(flags&((1<<len(R))-1));w+=old;n+=not old
 assert alive>0 and n>0
 print('PASS exact signed criterion vs native UF relaxation under fully specified signs, all physical prefixes',len(Q),'old-only sufficient filter',w,'newly eliminated',n,'remaining',alive,'ever detected prior to terminal',before)
if __name__=='__main__':main()
