from pathlib import Path
from refined_cnf import encode,best_fooling
from residual_screen import matrix_rank,sign,mul,div
import json,sys
p=Path(__file__).resolve().parent;t=p/'nativeGraph';x=json.load((t/'forced233699955_1.json').open());Y=[[tuple(v)for v in r]for r in x['S']];g=[{j for j,v in enumerate(row)if v!=(0,0)}for row in Y];ab=[i for i,s in enumerate(g)if len(s)==10];assert len(ab)==2;J=sorted(set(range(30))-g[ab[0]]-g[ab[1]]);S=[];src=[]
for i,r in enumerate(Y):
 v=[r[j]for j in J]
 if not any(a!=(0,0)for a in v):continue
 z=next(a for a in v if a!=(0,0));q=tuple(div(a,z)for a in v)
 if q not in S:S.append(q);src.append(i)
A=best_fooling(S,1);print('actual equatorial 10-column set, distinct projective rows',len(S),'rank',matrix_rank(S),'native indices',J,src,'fool',A,flush=True);encode(S,int(sys.argv[1]),sys.argv[2],A[:int(sys.argv[1])],True,True,False);(t/'K5_equator.json').write_text(json.dumps({'j':J,'i':src,'a':A},separators=(',',':')))
