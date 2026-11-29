"""Integer canopy for fixed p: singleton, pair, triple totals fix the signed B,C exactly. No symmetry is assumed for the unknown rows."""
from pathlib import Path
from collections import Counter
import sys
p=int(sys.argv[1]);q=27-p;out=Path(sys.argv[2]).open('w');rows=[];cens=Counter()
for x,y in [(1,1),(1,2),(1,3),(1,6),(1,7),(1,14)]:
 for splus in (range(2)if y.bit_count()==1 else range(1)):
  single=([2 if y==1 else 4] if splus else[]);K=77-1-(y.bit_count()==1)+splus
  for a in range(q+1):
   for b in range(q-a+1):
    for c in range(q-a-b+1):
     for d in range(q-a-b-c+1):
      e=K-(81-p+3*a+2*b+2*c+d);h=q-a-b-c-d-e
      if min(e,h)<0:continue
      bp=243+p-9*a-4*b-9*c-d-5*e-231+(y.bit_count()==2);cp=324+8*p-12*a-12*b-2*c-8*d-385+(y.bit_count()==3)
      if min(bp,cp)<0 or(y.bit_count()!=1 and bp>=6)or(y.bit_count()==1 and not splus and bp>=9):continue
      assert 2*bp+cp==3+10+(10,2,1)[y.bit_count()-1]-10*splus
      rows.append((bp,cp,x,y,single,(a,b,c,d,e,h,p)));cens[a,b,c,d,e,h]+=1
for i,(bp,cp,x,y,ss,f)in enumerate(sorted(rows,key=lambda r:(min(r[:2]),max(r[:2]),r[0]))):print(i,x,y,bp,len(ss),*ss,*([0]*8),*f,file=out)
print('cut p',p,'signed/profile queries',len(rows),'actual multiplicity profiles',len(cens),'two-variable counts',Counter((r[0],r[1])for r in rows),'max number of 311',max((r[-1][3]for r in rows),default=0))
