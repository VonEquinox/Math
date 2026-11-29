from native_graph_k5_two_exclusive import data
from residual_screen import div
from itertools import combinations
from pathlib import Path
from collections import Counter
import json
p=Path(__file__).resolve().parent;t=p/'nativeGraph';X=json.load((t/'forced233699955_1.json').open());Y=[[tuple(x)for x in r]for r in X['S']];m=X['m'];G=[list(map(int,l.split()))for l in(p/'eleven_native/H3target.dat').open()];C=X['columns'];norm=lambda r:tuple(div(q,next(z for z in r if z!=(0,0)))for q in r);Yn=list(map(norm,Y));V,ri=data();A=sorted(i for i,(u,v)in enumerate(V)if u!=v);assert len(A)==12
stab=[];proj=lambda g,s:sum(1<<g[j]for j in range(30)if s>>j&1)
for g in G:
 if proj(g,m)!=m:continue
 q=[C.index(g[j])for j in C];rp=[Yn.index(norm([r[j]for j in q]))for r in Y];assert set(rp)==set(range(24));s=[A.index(ri.index(rp[ri[i]]))for i in A];assert len(set(s))==12;stab.append(s)
assert len(stab)==20;U=set(range(1<<12));orp=[]
while U:
 r=min(U);o=sorted({sum(1<<g[i]for i in range(12)if r>>i&1)for g in stab});assert set(o)<=U;U-=set(o);orp.append([r,o])
(t/'K5capOrbits.json').write_text(json.dumps({'rows':A,'maps':stab,'orbits':orp},separators=(',',':')));print('PASS physical K5-stabilizer maps all actual cap rows under actual nonnegative full matrix automorphisms. All 4096 cap/noncap cases orbit classes',len(orp),'sizes',Counter(len(x)for _,x in orp),flush=True)
