"""Only refined necessary charts; the full exactly-three branch remains."""
from pathlib import Path
from collections import Counter
import json
P=Path(__file__).resolve().parent
Q=json.loads((P/'t10_s3_three_direction_budgets.json').read_text())
T=Counter();R=[]
for a,B,X,U in Q:
 if max(map(sum,a))>=4:
  T['same large axis pair shapes cannot jointly supply six']+=1;continue
 UU=[min(3,x)if t==3 else x for t,x in zip(X,U)]
 if sum(UU)<11:
  T['4 pure columns cannot come from a physical endpoint square']+=1;continue
 if any(u<=2 and p==[1,2]for u,p in zip(UU,a)):
  T['shared triple-mixed plus 3rd antipodal pure pair']+=1;continue
 T['left']+=1;R.append((a,B,X,UU))
print('refined exactly-three direction overcover',dict(T),flush=True)
(P/'t10_s3_three_direction_refined.json').write_text(json.dumps(R,separators=(',',':'))+'\n')
