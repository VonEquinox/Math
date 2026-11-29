from pathlib import Path
from refined_cnf import encode,best_fooling
from residual_screen import matrix_rank
import json,sys
p=Path(__file__).resolve().parent;t=p/'nativeGraph';k,side,rev=map(int,sys.argv[1:4]);out=Path(sys.argv[4]);P=json.load((t/'K5rank4_poly.json').open());X=json.load((t/'forced233699955_1.json').open());S=[[tuple(z)for z in r]for r in X['S']];ex=[i for i in P['Xrows']if i not in {q[0]for q in P['hinge_rows']}];f=ex[0];H=P['axes'];J=list(range(30))if side==2 else[j for j in range(30)if S[H[side]][j]==(0,0)];I=[i for i,r in enumerate(S)if i!=f and any(r[j]!=(0,0)for j in J)];Z=[[S[i][j]for j in J]for i in I]
if rev:Z=list(map(list,zip(*Z[::-1])))
A=best_fooling(Z,1);print('native full X minus fixed row',f,'shore',side,'dimensions',len(Z),len(Z[0]),'true fool',A,'normalrank',matrix_rank(Z),flush=True);encode(Z,k,out,A,True,True,False)
