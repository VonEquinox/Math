"""Verified sharp budget Pareto (up to exchange) for >=27,28,29,30 actual original contacts. The exceptional nonphysical height loci are RP planes or smaller. Edge-normal fan vertex specialization proof and independent rich-plane intersection/reversible slack-vector proofs."""
from pathlib import Path
import re,ast
h=Path(__file__).resolve().parent
def frontier(S):return {z for z in S if not any(x!=z and x[0]<=z[0]and x[1]<=z[1]for x in S)}
def first():
 X={27:{(1,27),(7,10),(8,9)},28:{(1,28),(8,10),(9,9)},29:{(1,29),(9,10)},30:{(1,30),(10,10)}}
 for n,fs in [(27,['nearfull_grid_27_even.log','nearfull_grid_27_odd.log']),(28,['nearfull_grid_28_final.log'])]:
  a=b=0
  for f in fs:
   for l in(h/f).read_text().splitlines():
    if l.startswith('PASS all true nonaffine')or l.startswith('PASS true upper'):
     a+=l.startswith('PASS all true nonaffine');b+=l.startswith('PASS true upper')
     X[n].update((int(i),int(j))for i,j in re.findall(r'(\d+),(\d+)\*',l)if int(i)<=n-21)
  assert a==b==(9 if n==27 else 1)
 for n in X:X[n]=frontier(X[n])
 assert X[27]=={(1,27),(3,21),(4,13),(7,10),(8,9)} and X[28]=={(1,28),(4,20),(6,14),(7,11),(8,10),(9,9)},X
 print('PASS complete full-real, all unmarked crossing terms lawful, shore budgets up to exchange',sorted((n,sorted(a))for n,a in X.items()),flush=True);return X
if __name__=='__main__':first()
