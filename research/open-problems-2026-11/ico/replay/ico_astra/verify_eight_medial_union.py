"""Read-only exact snapshot from the canonical universe. --no-live omits partial shards; never count incomplete entries, candidate, or solver cap as a refutation. Rebuild proof programs separately rather than treating counts as proofs."""
from collections import Counter
from pathlib import Path
import sys
h=Path(__file__).resolve().parent
def go():
 n={int(v[0]):int(v[4])for l in(h/'eight_reduced_30.dat').read_text().splitlines()if(v:=l.split())};assert set(n)==set(range(151197))
 analytic=set();geo=set();med=set();stage={}
 for l in(h/'eight_intrinsic_quad_status.dat').read_text().splitlines():
  i,status,dead,pairs=map(int,l.split());assert i in n
  if status:analytic.add(i)
 assert len(analytic)==24915
 for f in [*h.glob('eight_geometry_*.log'),*h.glob('eight_short_geometry_*.log')]:
  for l in f.read_text().splitlines(keepends=True):
   w=l.split()
   if l.endswith('\n')and w and w[0].startswith('eightr_')and w[-1]=='NONE':
    i=int(w[0].split('_')[1]);assert i in n;geo.add(i)
 for N,prefix,mod in [(30,'final',2),(31,'final',2),(31,'bit',3),(32,'final',3),(33,'final',3)]:
  done=set();seen=set();dis=Counter()
  for j in range(mod):
   f=h/f'eight_medial_{prefix}{N}_{j}.dat';log=f.with_suffix('.log');expect={i for i,v in n.items()if v==N and i%mod==j}
   if not f.exists():continue
   final=log.exists()and'PASS'in log.read_text()
   if not final and '--no-live'in sys.argv:continue
   curr=set()
   for l in f.read_text().splitlines(keepends=True):
    if not l.endswith('\n'):continue
    w=list(map(int,l.split()));assert len(w)in(5,6);i,s=w[:2];assert i in expect and i not in curr and s in(0,1,2);curr.add(i);dis[s]+=1
    if s==0:done.add(i)
   if final:assert curr==expect
   seen.update(curr)
  if seen:
   print(f'N={N} {prefix} audited, 0=closed,1=feasible necessary relaxation,2=OPEN',len(seen),dict(dis),'of',sum(v==N for v in n.values()))
   med.update(done);stage[N]=stage.get(N,set())|done
 U=analytic|geo|med
 print('PASS frozen canonical eight-direction universe',len(n),'analytic',len(analytic),'additional pre-medial geometry',len(geo-analytic),'additional medial',len(med-analytic-geo),'total distinct excluded',len(U),'left unresolved',len(n.keys()-U))
 print('remaining by number of positive circuits',sorted(Counter(n[i]for i in n.keys()-U).items()));return U
if __name__=='__main__':go()
