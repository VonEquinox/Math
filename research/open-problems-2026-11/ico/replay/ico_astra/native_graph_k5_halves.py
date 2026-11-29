from pathlib import Path
import json,sys
from itertools import combinations
from refined_cnf import encode,best_fooling
from residual_screen import matrix_rank
h=Path(__file__).resolve().parent;t=h/'nativeGraph';Y=[[tuple(q)for q in row]for row in json.load((t/'forced233699955_1.json').open())['S']];g=[[j for j,v in enumerate(row)if v!=(0,0)]for row in Y];small=[i for i,s in enumerate(g)if len(s)==10];assert len(small)==2 and not(set(g[small[0]])&set(g[small[1]]));k=int(sys.argv[1]);j=int(sys.argv[2]);H=[l for l in range(30)if l not in g[small[j]]];S=[[row[v]for v in H]for row in Y];S=[r for r in S if any(v!=(0,0)for v in r)];A=best_fooling(S,1.5);print('two disjoint ten-support row labels',small,'target omissions',g[small[j]],'submatrix',len(S),len(H),'ordinary',matrix_rank(S),'fool',len(A),flush=True);f=Path(sys.argv[3]);encode(S,k,f,A[:k],True,True,False)
