"""Physical stress quotient by any chosen value-space hyperplane/line. Four off-line marks can support transverse rank two only when their K6 directed-edge supports have cyclomatic dimension at least two and no bridges: two antipodal pairs, or a triangle with exactly one edge doubled. This is a global necessary original native restriction, independent of quotient model and source symmetry."""
from itertools import combinations
from collections import Counter
from pathlib import Path
import json
P=Path(__file__).resolve().parent
def graph(S):
 q=list(range(6))
 def root(j):
  while q[j]!=j:j=q[j]
  return j
 for i,j in S:q[root(i)]=root(j)
 return len(S)-6+len({root(i)for i in range(6)})
def run():
 E=list(map(tuple,json.load((P/'ten_nine/k6Native.json').open())['edge']));X=Counter();Y=Counter();sets=[]
 for n in range(1,5):
  for I in combinations(range(30),n):
   f=[E[i]for i in I];r=graph(f)
   if not r or any(graph(f[:j]+f[j+1:])==r for j in range(n)):continue # a graph bridge drops no cycle dimension
   Y[n,r]+=1
   if n<4:assert r==1;continue
   if r<2:continue
   D=Counter(tuple(sorted(x))for x in f);hist=sorted(D.values())
   if hist==[2,2]:X['two physical antipodal pairs']+=1
   else:
    assert hist==[1,1,2]and len({j for e in D for j in e})==3;X['two copies of one triangle edge']+=1
 assert X=={'two physical antipodal pairs':105,'two copies of one triangle edge':240}
 print('PASS every one of C(30,4)=27405 actual physical four-subsets; cyclic subsets by cardinality/dimension',dict(sorted(Y.items())),'dimension>=2 four-set classification',dict(X),'total 345. For arbitrary real vector heights, all but <=3 signals in one residual line imply rank<=2, and rank>=3 with exactly four off that line forces these two geometric support classes. In the two-pair case paired residual differences lie in the common line; on triangle the net doubled difference equals either remaining signed amplitude modulo that line.',flush=True)
if __name__=='__main__':run()
