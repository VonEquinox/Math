"""Among all 5D17/7 real covers with exactly five *different* cut edges, only a spanning five-star is possible; it needs at least 9 actual cuts. Recompute all 15 simple graphs, exact disjunctions for duplicates and every 31-point negative price. The one affirmative star example is in five17_distinct_min.py."""
from five17_distinct_min import P,F,diagonal,recs,allc
from five17_cycle_typed import make
from seven19_orbit_proof import test
from itertools import combinations,permutations
from pathlib import Path
import sys,json,gzip
D=P/'certificate_examples'/'five17_five_support_prices.json.gz'
def reps():
 t={sum(1<<j for j in s)for s in combinations(range(15),5)};G=[]
 while t:
  g=min(t);E=[q for j,q in enumerate(F)if g>>j&1];G.append(g);t-={sum(1<<F.index(tuple(sorted((p[i],p[j]))))for i,j in E)for p in permutations(range(6))}
 assert len(G)==15;return G
def run(src=None):
 L=reps()
 if src:
  src=Path(src);U={}
  for g in L:
   E,R=recs(g);U[str(g)]=[]
   for j,s in enumerate(R):
    if g==31 and len(s)>=4:break
    if diagonal(E+list(s)):U[str(g)].append(None);continue
    dr=src/str(g)/f'r{j}';J=json.load(open(dr/'geometry.json'));z=[json.load(open(dr/f'case{k:04d}.json'))for k in range(len(J['profiles']))];assert all(t['st']=='NO'for t in z),(g,j);U[str(g)].append([t['tree']for t in z])
  with gzip.open(D,'wt',compresslevel=9)as f:json.dump(U,f,separators=(',',':'))
 U=json.load(gzip.open(D,'rt'));tot=[0,0,0,0]
 for g in L:
  E,R=recs(g);p=U[str(g)];n=0
  for j,s in enumerate(R):
   if g==31 and len(s)>=4:break
   n+=1;tr=p[j];cg=E+list(s);c=len(cg)
   if diagonal(cg):assert tr is None;tot[0]+=1;continue
   J,*_=make(cg);tb=json.load(open(P.parent/f'astra_cube6/small/sig5-7-17-{c}.json'))['types'];assert {tuple(sorted((tuple(tb[i]),m)for i,m in z))for e,z in J['profiles']}==allc(c);assert len(J['profiles'])==len(tr);tot[1]+=1;tot[2]+=len(tr);tot[3]+=sum(test(J,k,y)for k,y in enumerate(tr))
  assert n==len(p);print(g,n,tot,flush=True)
 print('PASS 15 graph classes: only 5-star feasible; at least nine total copies',tot,flush=True)
if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else None)
