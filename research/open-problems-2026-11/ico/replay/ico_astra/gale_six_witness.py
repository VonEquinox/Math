'''An alternating six-cycle necessary even when no four-cycle/concurrency check is available. Find and recheck a strictly separated actual-coordinate counterexample to weaker local tests.'''
from gale_joint_witness import explain,load,sign,O
from reflection_search import vs
from itertools import combinations,permutations
import json
from pathlib import Path

def main():
 n=30;S=load(False);F=[{i for i,x in enumerate(r)if x==O}for r in S];FF=F+[a&b for a,b in combinations(F,2)if len(a&b)==2]
 # Source quotient uses k=0, three a-rays, three b-rays, so edge l is the indicated positive triple.
 E=[(1,4),(2,4),(2,5),(3,5),(3,6),(1,6)];C=[1|1<<i|1<<j for i,j in E];assert all((a|b|c|d).bit_count()>5 for a,b,c,d in combinations(C,4))
 Vp=[i for i,p in enumerate(vs)if sign(p[0])>0];Vm=[i for i,p in enumerate(vs)if sign(p[0])<0];best=None;cnt=0
 cached=Path(__file__).parent/'gale_six_cycle_example.json'
 if cached.is_file():items=[tuple(json.loads(cached.read_text())['cyclic_targets'])]
 else:items=(sum(zip(px,mx),()) for a in combinations(Vp,3) for b in combinations(Vm,3) for px in [a] for mx in permutations(b))
 for v in items:
  A=dict(zip(v,C));ok=True
  for f in FF:
   m=0
   for j,c in A.items():
    if j in f:m|=c
   if any(j not in f and c&m==c for j,c in A.items()):ok=False;break
  if not ok:continue
  cnt+=1;q=explain(n,A,False)
  if q is None or q[0]or q[1]:continue
  best=v;break
 assert best,(cnt,len(Vp),len(Vm));print('six selected true positive circuits',C,'target vertices',best,'x coordinates',[vs[i][0]for i in best]);print('all assigned face-subset tests pass, no four-circuit union with <=5 slots, no incompatible private pairs or (strict-subunit) joint quota, but alternating triples are strictly separated by x=0.');explain(n,dict(zip(best,C)));cached.write_text(json.dumps({'cyclic_targets':list(best),'true_codes':C,'strict_separator':'x=0'})+'\n')
if __name__=='__main__':main()
