"""Search local deletions+reinsertion in genuine strict witnesses. Only verification of a found cover is evidence."""
from pathlib import Path
from itertools import combinations,combinations_with_replacement as cw
from collections import Counter
import sys,json
p=Path(__file__).resolve().parent;target=int(sys.argv[1]);mm=int(sys.argv[2]);source=sys.argv[3];base=json.loads((p/source).read_text());R=base.get('planes')or[(1,c)for c in base['rows']];assert all(len(c)==7 for l,c in R);V=[s for s in range(1,64)if s!=3];mask=lambda dn,c:sum(1<<s for s in V if sum(c[j]for j in range(6)if s>>j&1)==dn)
B=[mask(l,c)for l,c in R];h=base['hits'];assert min(h[s]for s in V)>=target;tb=[sum(1<<s for s in V if h[s]-target==j)for j in range(10)]; gap=len(R)-mm
C=[(1,c)for z in cw(range(7),5)if(c:=tuple(1-z.count(i)for i in range(7)))and sum(c[:2])!=1];Q=[mask(l,c)for l,c in C];inde={x:i for i,x in enumerate(Q)}
def out(ids,add):
 Z=[r for i,r in enumerate(R)if i not in ids]+[C[j]for j in add];hh=[sum(sum(c[j]for j in range(6)if s>>j&1)==l for l,c in Z)for s in range(64)];assert len(Z)==mm and hh[0]==hh[3]==0 and min(hh[s]for s in V)>=target
 f=p/'positive_real_spectrum'/f'strict-k{target}-m{mm}.json'
 if not f.exists():f.write_text(json.dumps(dict(k=target,m=mm,actual_h=0,group='drop and repair',planes=Z,hits=hh),separators=(',',':')))
 print('PASS',f,sorted(Counter(hh[s]for s in V).items()),flush=True);sys.exit()
U=(1<<64)-1
for napp in range(2):
 L=gap+napp
 if L<0 or L>5:continue
 for ids in combinations(range(len(B)),L):
  n=[U]+[0]*L
  for i in ids:
   for j in range(L,0,-1):n[j]|=n[j-1]&B[i]
  need=0;bad=0
  for j in range(L):
   need|=tb[j]&n[j+1]
   if j+2<=L:bad|=tb[j]&n[j+2]
  if not need:
   out(ids,[0]*napp)
  if napp==1 and not bad:
   for i,qq in enumerate(Q):
    if need&~qq==0:out(ids,[i])
 print('tried drops',L,'adds',napp,'from',source,flush=True)
