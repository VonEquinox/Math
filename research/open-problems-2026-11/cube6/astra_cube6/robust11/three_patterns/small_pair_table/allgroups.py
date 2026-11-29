"""All conjugacy classes of subgroups of the point-pair stabilizer S2 x S5; seeking an upper bound this does not assert a solution has symmetry."""
from itertools import permutations
from collections import Counter
import json
from pathlib import Path
p=Path(__file__).resolve().parent;G=list(a+b for a in permutations(range(2))for b in permutations(range(2,7)));I={v:i for i,v in enumerate(G)};mul=[[I[tuple(g[j] for j in h)]for h in G]for g in G];inv=[r.index(0)for r in mul];conj=[[mul[mul[a][b]][inv[a]]for b in range(240)]for a in range(240)]
known=set();queue=[((0,),())];reps=[]
for H,gen in queue:
 H=tuple(H)
 if H in known:continue
 orb={tuple(sorted(z[b]for b in H))for z in conj};known.update(orb);GS=[i for i,z in enumerate(conj)if tuple(sorted(z[b]for b in H))==H];assert len(orb)*len(GS)==240
 reps.append((H,gen));todo=set(range(1,240))-set(H)
 while todo:
  x=min(todo);EQ=set()
  for i in GS:
   u=conj[i][x];EQ.update(mul[u][t]for t in H);EQ.update(mul[t][u]for t in H)
  todo-=EQ;ss=set(H);q=list(H);rr=gen+(x,)
  for z in q:
   for j in rr:
    u=mul[z][j]
    if u not in ss:ss.add(u);q.append(u)
  new=tuple(sorted(ss))
  if new not in known:queue.append((new,rr))
reps.sort(key=lambda s:(-len(s[0]),s))
(p/'marked-groups.json').write_text(json.dumps([[list(G[i])for i in H]for H,gg in reps],separators=(',',':')))
print('all subgroups actual',len(known),'conjugacy classes',len(reps),Counter(len(h)for h,g in reps),flush=True)
