"""Native-only five-dimensional 25-sheet deficiency-two controls; no libraries required."""
from pathlib import Path
from collections import Counter
import json
p=Path(__file__).resolve().parent
for R in json.loads((p/'five-signed-25.json').read_text()):
 b=R['b']; assert len(b)==25 and all(len(q)==6 and sum(q)==4 for q in b)
 T=[sum(sum((1-q[i])*((s>>i)&1)for i in range(5))==1 for q in b)for s in range(32)]
 assert T[0]==0 and sum(max(0,11-v)for v in T[1:])==2
 assert [s for s in range(1,32)if T[s]<11]==R['marked'] and all(T[s]==10 for s in R['marked'])
 print('native all 32 verified:',R['marked'],sorted(Counter(T[1:]).items()))
