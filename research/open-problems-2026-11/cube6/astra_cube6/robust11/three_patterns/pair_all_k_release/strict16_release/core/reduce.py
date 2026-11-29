"""Independent thin upper-profile generator for no nonunit exact residual budget<=10. Do not use for larger R."""
from pathlib import Path
from itertools import permutations,combinations_with_replacement as cw,product
from collections import Counter
import json,sys
p=Path(__file__).resolve().parent;k,r=map(int,sys.argv[1:3]);R=60*r-145*k;assert R==20 and k==16;X=p/f'k{k}m{r}';X.mkdir(exist_ok=True)
G=tuple(a+b for a in permutations(range(2))for b in permutations(range(2,7)));V=[s for s in range(128)if 1<=s.bit_count()<=3];T=[];counts=Counter()
for h in range(R//2+1):
 for S in range((R-2*h)//10+1):
  seen=set()
  for ss in cw(range(7),S):
   if ss in seen:continue
   B=[tuple(sorted(g.index(i)for i in ss))for g in G];st=[g for g,b in zip(G,B)if b==ss];seen.update(B);assert len(set(B))*len(st)==240;si=''.join(map(str,ss))or'none';L=7*k-2*r+S;U=12*r-27*k-h-S;rem=R-2*h-10*S;fee=3*h+sum(i>=2 for i in ss)
   fx=[sum(1-2*(((s>>i)&1)!=0)for i in ss)for s in range(128)];data=X/f'cfg-h{h}-{si}.dat';data.write_text(' '.join(map(str,[h,0,S,rem,L,U,h,fee,len(st)]))+'\n'+' '.join(map(str,fx))+'\n'+' '.join('0'for i in range(128))+'\n'+'\n'.join(' '.join(map(str,g))for g in st)+'\n')
   for a in range(1+min(fee//4,L//4,U//6)):
    for b in range(1+min((fee-4*a)//3,(L-4*a)//3,(U-6*a)//2)):
     for c in range(1+min((L-4*a-3*b)//3,(U-6*a-2*b)//7)):
      for e in range(1+min((L-4*a-3*b-3*c)//2,(U-6*a-2*b-7*c)//4)):
       P=U-6*a-2*b-7*c-4*e;Z=rem-2*P
       if Z<0 or L-4*a-3*b-3*c-2*e>2*(r-a-b-c-e):continue
       T.append([data.name,a,b,c,e,P,Z,h,len(st)]);counts[h]+=1
(X/'jobs.json').write_text(json.dumps(T));print(k,r,R,'unit-only enumerator, nonunits separate; outer profile rows',len(T),'by h',dict(counts),flush=True)
