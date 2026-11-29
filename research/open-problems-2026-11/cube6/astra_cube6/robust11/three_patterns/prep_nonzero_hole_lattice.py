from pathlib import Path
from itertools import permutations,combinations_with_replacement as cw
from collections import Counter,defaultdict
import json
p=Path(__file__).resolve().parent
c=sorted(tuple(1-z.count(i)for i in range(7))for z in cw(range(7),5));V=[s for s in range(1,64)if s!=3];H=lambda y,s:int(sum(y[i]for i in range(7)if s>>i&1)==1)
I={v:i for i,v in enumerate(c)};G=[a+b for a in permutations(range(2))for b in permutations(range(2,7))];act=[[I[tuple(u[j]for j in g)]for u in c]for g in G];gg=[sum(H(u,3|1<<j)-H(u,1<<j)for j in range(2,7))for u in c];hit=[H(u,3)for u in c];non=[];seen=set()
for x,u in enumerate(c):
 if not hit[x]:continue
 if gg[x]<0:continue
 A=[()]+[(i,)for i in range(len(c))if not hit[i] and gg[i]<0 and gg[i]+gg[x]>=0]
 for oth in A:
  al=(x,*oth)
  if al in seen:continue
  orb={tuple(g[i]for i in al)for g in act};seen.update(orb);non.append(al)
with(p/'signed-exceptions-h1.dat').open('w')as f:
 for i,rows in enumerate(non):
  z=[int(sum(H(c[j],s)for j in rows))for s in V];print(i,len(rows),*z,file=f)
(p/'signed-exceptions-h1.json').write_text(json.dumps([[c[j]for j in rr]for rr in non]));print(len(non),len(seen))
