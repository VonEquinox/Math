"""Check exact original 0/1 coordinates, not an orbit table or a solver result. Stops at 64 original points."""
from pathlib import Path
from collections import Counter
import json
p=Path(__file__).resolve().parent
def check(rows):
 assert len(rows)==28 and all(len(c)==7 and all(isinstance(v,int)for v in c)and sum(c)==2 for c in rows)
 return [sum(sum(c[i]for i in range(6)if x>>i&1)==1 for c in rows)for x in range(64)]
if __name__=='__main__':
 for z in sorted((p/'actual28').glob('cover28-h*.json'),key=lambda x:int(x.stem.split('-h')[1])):
  d=json.loads(z.read_text());y=check(d['rows']);assert y==d['hits'] and y[0]==0 and y[3]==d['actual_h'] and min(y[i]for i in range(64)if i not in [0,3])>=11;print('PASS h',y[3],sorted(Counter(y[i]for i in range(64)if i not in(0,3)).items()))
