from pathlib import Path
from collections import Counter
import json
p=Path(__file__).resolve().parent
X=json.loads((p/'t10_generic_two_dense_two_pair_remaining_abstract.json').read_text())
assert not json.loads((p/'t10_generic_2dense_2pair_total8_survivors.json').read_text())
assert not json.loads((p/'t10_generic_two_dense_six_budget_survivors.json').read_text())
C=Counter()
Y=[]
for n,a,c,b,h in X:
    a8=sum(bool(q)for q in b)+1==8
    d6=sum(bool(q&3)for q in b)+1==6
    if a8:assert n==19 and h==[3,3,2,2] and not d6
    if d6:assert n in (19,21) and (n==19 or h==[3,3,2,2])
    C[n,a8,d6]+=1
    if not a8 and not d6:Y.append((n,a,c,b,h))
D=Counter(n for n,*_ in Y)
assert D=={19:88,20:11,21:8}
print('canonical sample rays after disjoint-short theorem',len(X),'saturation counts',dict(sorted(C.items())),'remaining',dict(sorted(D.items())))
(p/'t10_generic_2dense_2pair_after_saturation.json').write_text(json.dumps(Y,separators=(',',':'))+'\n')
