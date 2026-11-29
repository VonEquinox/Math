from pathlib import Path
import sys,json
from collections import Counter
p=Path(__file__).resolve().parent.parent/'positive_real_spectrum'
for f in sys.argv[1:]:
 t=json.loads((p/f).read_text());r=t['m'];k=t['k'];Q=t['planes'];assert len(Q)==r and all(type(d)==int and type(c)==list and all(type(x)==int for x in c) and d>0 and len(c)==7 and sum(c)==2*d for d,c in Q)
 y=[]
 for v in range(64):
  bits=[i for i in range(6)if v>>i&1];y.append(sum(sum(c[i]for i in bits)==d for d,c in Q))
 assert y==t['hits'] and y[0]==y[3]==0 and min(y[s]for s in range(1,64)if s!=3)>=k
 for j in range(7):
  for s in range(128):
   if s>>j&1:continue
   assert sum(sum(w*(1-2*int(s>>i&1))for i,w in enumerate(c))==0 for d,c in Q)==y[min(s,127^s)]
 print('strict raw + seven coordinates',k,r,dict(sorted(Counter(y[v]for v in range(1,64)if v!=3).items())))
