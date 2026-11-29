"""Enumerate only scalar coordinate degrees and Walsh congruences, a superset of actual surplus hypergraphs. Includes exact double-anchor degree bound."""
from itertools import product
from collections import defaultdict
from pathlib import Path
from fractions import Fraction
import json
p=Path(__file__).resolve().parent
for h in range(3):
 allowed=[]
 for K in range(5):
  seen=0
  for B in range((5-2*h)//2+1):
   C=5-2*h-2*B
   for a in range(3*h//4+1):
    for center in (range(7)if a else[-1]):
     opts=[[v for v in range(-B,C+1)if (2*(v+int(i==center))-(h if i<2 else 2*K-h)+B-C+4*a)%5==0]for i in range(7)]
     for u in product(*opts):
      if sum(u)!=3*C-2*B:continue
      # t_a+t_b<=C+T_A, p_i>=0, T_A<=3h-4a. Hence this weaker test is always necessary.
      if u[0]+u[1]>C+3*h-4*a:continue
      seen+=1
  if seen:allowed.append(K)
 assert set(allowed)<=({0,2,3}if h==0 else{0}if h==1 else set());print('PASS h',h,'possible k mod5 after scalar necessary tests',allowed)
for k,r in [(19,47),(31,76),(51,124)]:
 f=p/f'pair-free-k{k}-m{r}.json'
 if not f.exists():continue
 d=json.loads(f.read_text());rows=d['rows'];y=[sum(sum(c[i]for i in range(6)if s>>i&1)==1 for c in rows)for s in range(64)];assert len(rows)==r and y==d['hits'] and all(sum(c)==2 for c in rows) and y[0]==0 and all(y[s]>=k for s in range(1,64)if s!=3);print('PASS native',k,'fold,',r,'sheets, pair actual',y[3])
