from itertools import combinations
from collections import Counter
from pathlib import Path
p=Path(__file__).resolve().parent;I=tuple(range(7));q=(0,1);E=list(combinations(I,2));S=list(combinations(I,3));H=[tuple(map(int,l.split()[1:]))for l in(p.parent.parent/'height_spectrum/h5.txt').read_text().splitlines()[1:]];val=lambda x:sum(sum(r[i]for i in x)==1 for r in H);bas=[val(e)-13 for e in S];assert len(H)==32 and all(val((i,))==13 for i in I)and val(q)==5 and all(x>=0 for x in bas);pe=[0 if e==q else val(e)-13 for e in E];assert sum(pe)==3
pd=[sum(v for e,v in zip(E,pe)if i in e)for i in I];td=[sum(v for t,v in zip(S,bas)if i in t)for i in I];pool=[j for j in range(35)for _ in range(bas[j])]
for h in range(9,13):
 shapes=[]
 for a in range(6):
  for b in range(14):
   for c in range(6):
    for e in range(8):
     if 6*a+2*b+7*c+4*e!=30-h:continue
     y0=27-4*a-3*(b+c)-2*e;z0=32-a-b-c-e-y0
     if not any(min(y0-2*d,z0+d)>=0 for d in range(33)):continue
     C=130-a-5*c-6*e-3*y0-6*z0;shapes.append((a,b,c,e,C))
 cases=set(combinations(pool,2*(h-5)));dp=Counter();out=[]
 for ch in cases:
  t=td.copy()
  for j in ch:
   for i in S[j]:t[i]-=1
  for a,b,c,e,C in shapes:
   V=[pd[i]-t[i]-(13-h)*(i in q)-C for i in I];A=[v%5 for v in V];assert a<=4
   if sum(A)!=a:continue
   dp['five-residue']+=1;U=[(x-z)//5 for x,z in zip(V,A)]
   if sum(max(0,-s)for s in U)>c:continue
   dp['neg-budget']+=1
   if any(s>b+2*e+c for s in U):continue
   dp['pos-budget']+=1
   if sum(max(0,(s+c)//2)for s in U)<e:continue
   dp['not-excluded']+=1;out.append([list(ch),a,b,c,e,A,U])
 print('NATIVE monotone',h,'source labelled triple arrays',len(cases),'raw high types',len(shapes),'counts',dict(dp),'unclosed',dp['not-excluded'],flush=True)
 import json;print(h,Counter(tuple(j[1:5])for j in out),flush=True);(p/f'monotone-standalone-h{h}.json').write_text(json.dumps(out,separators=(',',':')))

