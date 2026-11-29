"""Lift incident-six-plane representatives; constructive only."""
from seven_split_lift import run,P
from collections import Counter
from pathlib import Path
import sys,json
pa=P.parent/'astra_cube6/robust11/three_patterns/small_pair_table/lift7_support/six6_16_inequiv.json';J=json.loads(pa.read_text())
a,b=map(int,sys.argv[1:3])
for j in range(a,len(J),b):
 C=Counter()
 for d,x in J[j]:assert d==1 and sum(x)==2;C[tuple(x)]+=1
 for i in range(7):
  r=run(C,i,6,1,4)
  if r:
   Y,h=r;N=dict(n=7,k=6,m=17,base=j,split=i,planes=[dict(den=1,normal=a[:7],mult=v)for a,v in Y.items()if v]);(P/'certificate_examples'/'small7_k6_m17_lift.json').write_text(json.dumps(N,separators=(',',':'))+'\n');print('YES',j,i,sorted(h.items()),flush=True);sys.exit()
 print('none',j,flush=True)
