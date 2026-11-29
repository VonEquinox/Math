"""Five-dimensional 17/7: classify fixed distinct augmented cut support. Each multiplicity <=2 by f(4,7)=15. Six-edge supports with native six-cut template already known feasible; the six missing isotypes are tested with any repetitions. Binary duplicate subsets are taken up to exact stabilizer. All graph-invalid exits have explicit diagonal deaths."""
from itertools import combinations,permutations
from pathlib import Path
from collections import Counter
import json,sys,os,subprocess
from five17_cycle_support_runner import P
F=list(combinations(range(6),2))
def recs(g):
 E=[e for j,e in enumerate(F)if g>>j&1];G=[p for p in permutations(range(6))if {tuple(sorted((p[i],p[j])))for i,j in E}==set(E)];R=set()
 for q in range(len(E)+1):
  if len(E)+q<=6:continue
  for s in combinations(E,q):R.add(min(tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in s))for p in G))
 return E,sorted(R,key=lambda z:(len(z),z))
def diagonal(cg):
 blk=[1]
 def rec(j):
  if j==6:
   dim=len(blk)-1;m=17-sum(any(a>>i&1 and a>>j&1 for a in blk)for i,j in cg)
   return dim in(1,2,3,4)and m<(0,7,11,13,15)[dim]
  for k in range(len(blk)):
   blk[k]|=1<<j;z=rec(j+1);blk[k]^=1<<j
   if z:return True
  blk.append(1<<j);z=rec(j+1);blk.pop();return z
 return rec(1)
if __name__=='__main__':
 dr=Path(sys.argv[1]);dr.mkdir(exist_ok=True,parents=True);gs=list(map(int,sys.argv[2].split(',')));sec=float(sys.argv[3]);
 for g in gs:
  E,R=recs(g);folder=dr/str(g);folder.mkdir(exist_ok=True);print('support',g,'subclasses',len(R),flush=True)
  for j,s in enumerate(R):
   cg=E+list(s);dd=folder/f'r{j}';dd.mkdir(exist_ok=True);log=dd/'run.log'
   if diagonal(cg):(dd/'diagonal.txt').write_text('x');continue
   inp=','.join(''.join(map(str,e))for e in cg)
   # use general fixed multiset as direct argument; see typed driver --direct:
   q=subprocess.run([sys.executable,P/'five17_cycle_typed.py','G'+inp,dd,str(sec)],stdout=log.open('a'),stderr=subprocess.STDOUT)
   if q.returncode:print(g,j,'error',q.returncode,flush=True);continue
   st=Counter(json.loads(p.read_text())['st']for p in dd.glob('case*.json'));print(g,j,inp,dict(st),flush=True)
   if st['yes']:break
