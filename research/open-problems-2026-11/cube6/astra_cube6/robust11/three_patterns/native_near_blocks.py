from itertools import combinations_with_replacement as cw
from pathlib import Path
import json
p=Path(__file__).resolve().parent
C=sorted(c for z in cw(range(7),5)if(c:=tuple(1-z.count(i)for i in range(7)))and((sum(c[:2])==0 and min(c[:2])>=-1)or(sum(c[:2])==2 and min(c[2:])>=-1)))
assert len(C)==156
for f in p.glob('near-spec-*.pos'):
 if not f.stat().st_size:continue
 a=list(map(int,f.read_text().split()));k,l=a[:2];E=a[2:2+l];x=a[2+l:];r=(29*k+11)//12;assert len(x)==156 and min(x)>=0 and sum(x)==r;R=[c for c,m in zip(C,x)for _ in range(m)];h=[sum(sum(c[i]for i in range(6)if s>>i&1)==1 for c in R)for s in range(64)];assert h[0]==h[3]==0 and all(h[s]==k+E.count(s)for s in range(1,64)if s!=3)
 t=p/'positive_spectrum'/f'k{k}-m{r}.json'
 if not t.exists():t.write_text(json.dumps(dict(k=k,m=r,group='genuine integer trades',actual_h=0,rows=R,hits=h),separators=(',',':')));print('PASS native',k,r,'marks',l)
