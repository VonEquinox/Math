"""Fresh combinatorial multiplicity audit, exact actual triple-slope K2,4 geometry through width21 (no overuse of cost20 contact rigidity), and full intrinsic cone demand for two actual native true-eleven obstructions."""
from original_eleven_cone_game import faces,E
from ten_nine_rich_transport import run,D0
from fractions import Fraction as F
from collections import Counter
from itertools import permutations,product,combinations
from pathlib import Path
import json
def main():
 # q,r are positive rich triples/all through A; s,p are positive ordinary triples/all through A. Enumerating loose bounds can only add cases.
 cases={(q,r,s,p)for q in range(3)for r in range(q+1)for s in range(6)for p in range(min(s,3)+1)if q+r+s+p>=11}
 assert cases=={(2,2,4,3),(2,2,5,2),(2,2,5,3),(2,1,5,3)};print('A on rich line, all high multiplicity tuples',sorted(cases),flush=True)
 for V,K in [([(2,1),(1,1),(1,1),(1,1)],18),([(2,1),(1,1),(1,1),(1,0),(1,0)],21)]:
  ns=set()
  for p in set(permutations(V)):
   for g in product([0,1],repeat=len(p)):
    v=[b[::-1]if s else b for b,s in zip(p,g)];ns.add(2+sum(a*b for a,b in v)+sum(v[i][0]*v[j][1]*v[k][0]+v[i][1]*v[j][0]*v[k][1]for i,j,k in combinations(range(len(v)),3)))
  assert max(ns)==K;print('projected actual 4-section source cap',V,'maximum',K,'spectrum',sorted(ns),flush=True)
 run();m=json.load((D0/'rich_gamma11.json').open());assert set(m)=={'27535573','1586119'}
 for v in m:
  v=int(v);Y,n=faces(v,True);D=[i for i in range(30)if v>>i&1]
  if v==1586119:
   w=json.load((D0.parent/'eleven_native/cellcaps/1586119.json').open())['binary']['w'];W=[(*E[i],F(z))for i,z in w]
  else:
   f=D0.parent/'ten_seven_gamma/gamma11_dd_certificates'/('_'.join(map(str,D))+'.json');W=[(*E[i],F(z))for i,z in json.load(f.open())['w']]
  assert min(z for i,j,z in W)>0;mx=max(sum(z for i,j,z in W if r>>i&1 and c>>j&1)for r,c in Y);q=sum(z for i,j,z in W)/mx;assert q==12;print('PASS no Hall filtering needed: full ordinary native gamma masks',v,'rays',n,'faces',len(Y),'positive cell weights',len(W),'strict charged demand',q,flush=True)
 print('PASS ten directions/nine total geometric triples has NO four-direction line. All nine are simple; this only rules out the rich subfamily, not the full nine-triple stratum.',flush=True)
if __name__=='__main__':main()
