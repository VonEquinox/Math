from pathlib import Path
import sys,json
from itertools import combinations
from refined_cnf import best_fooling,encode
from residual_screen import div
p=Path(__file__).resolve().parent;t=p/'nativeGraph';x=json.load((t/'forced233699955_1.json').open());Y=[[tuple(v)for v in r]for r in x['S']];I=json.load((t/'K5res10rows.json').open())['r'];S=[Y[i]for i in I];C=x['columns'];m=x['m'];G=[list(map(int,l.split()))for l in(p/'eleven_native/H3target.dat').open()];norm=lambda r:tuple(div(q,next(t for t in r if t!=(0,0)))for q in r);W=[norm(r)for r in S];gp=[]
for g in G:
 if sum(1<<g[i]for i in range(30)if m>>i&1)!=m:continue
 j=[C.index(g[v])for v in C];pr=[W.index(norm([r[k]for k in j]))for r in S];gp.append(pr)
assert {u[0]for u in gp}==set(range(10));Z=S[1:];A=best_fooling(Z,1);print('all ten omitted fixed rows congruent under physical K5 target stabilizer; try width 7',flush=True);encode(Z,7,sys.argv[1],A,True,True,False)
