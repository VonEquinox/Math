from pathlib import Path
import json,sys
from refined_cnf import best_fooling,encode
from residual_screen import matrix_rank
p=Path(__file__).resolve().parent;t=p/'nativeGraph';X=json.load((t/'forced233699955_1.json').open());Y=[[tuple(z)for z in r]for r in X['S']];sup=[{j for j,z in enumerate(r)if z!=(0,0)}for r in Y];a,b=[i for i,s in enumerate(sup)if len(s)==10];qs=[k for k,s in enumerate(sup)if not sup[a]<=s and not sup[b]<=s];assert len(qs)==10;S=[Y[i]for i in qs];A=best_fooling(S,2);print('both exclusive sole factors cannot reach',qs,'rank',matrix_rank(S),'fool',A,flush=True);encode(S,int(sys.argv[2])if len(sys.argv)>2 else 9,sys.argv[1],A,True,True,False);(t/'K5res10rows.json').write_text(json.dumps({'r':qs,'A':A}))
