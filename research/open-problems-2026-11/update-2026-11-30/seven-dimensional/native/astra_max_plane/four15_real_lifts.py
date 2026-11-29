from four15_real_templates import run,P,C,E,V
from pathlib import Path
from collections import Counter
import json
U=run();L=json.loads((P/'certificate_examples/four15_extreme_real_five_lifts.json').read_text());assert {(i,m)for i,m,x in L}=={(i,m)for i in range(18)for m in range(5)}and len(L)==90
for i,m,B in L:
 # 5D folded coordinates 0,1,2,3 = unmarked source labels, 4,5 = newly split ones; summing last pair gives 4D trace on the ORIGINAL five labels.
 cs=[]
 for d,a in B:
  assert len(a)==6 and sum(a)==2*d;z=iter(a[:4]);y=[a[4]+a[5]if j==m else next(z)for j in range(5)];cs.append(sum(1<<s for s in range(1,16)if sum(y[j]for j in range(5)if s>>j&1)==d))
 assert Counter(cs)==Counter([*C,C[0],*U[i]]);FULL=[(1,[0,0,0,0,1,1])]*2+B;assert all(sum(sum(a[j]for j in range(6)if s>>j&1)==d for d,a in FULL)>=7 for s in range(1,32))
print('PASS 90 genuine five-dimensional sevenfold lifts, each from its specified complete four-dimensional primitive template and split label')
