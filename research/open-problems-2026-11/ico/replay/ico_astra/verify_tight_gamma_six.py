"""Width 11 + exact dual demand 11 makes every positive-weight cell private. All factor support rectangles must be capacity-tight and cannot contain a private minor with strictly wrong determinant. Exact no-SAT exclusion."""
from positive_orbits import G
from refined_cnf import here,load,O,mul,sub,sign
from verify_deformation_rectangles import verify
from itertools import combinations
from fractions import Fraction as Q
import sys,json
def go(D,generate=False):
 verify(30,D,not generate);S=load(False);E=[(i,j)for i,h in enumerate(S)for j,x in enumerate(h)if x!=O];X=json.loads((here/('partial_gamma_cones_'+'_'.join(map(str,D))+'_1.json')).read_text());W=list(map(Q,X['weights']));assert len(W)==len(E)+30 and not any(W[len(E):]);P=dict(zip(E,W));St=[g for g in G if {g[32+j]for j in D}==set(D)];Ew=[(e,sum(P[g[e[0]],g[32+e[1]]]for g in St)/len(St))for e in E];assert all(w>=0 for e,w in Ew)and sum(w for e,w in Ew)==11;Ew=[(e,w)for e,w in Ew if w];T=[];Z=[]
 for r,c in X['positive']:
  a=[(p,w)for p,w in Ew if r>>p[0]&c>>p[1]&1];b=sum(w for p,w in a);assert b<=1
  if b<1:continue
  T.append((r,c))
  if not any(sign(sub(mul(S[i][j],S[f][h]),mul(S[i][h],S[f][j])))>0 for ((i,j),w),((f,h),u)in combinations(a,2)):Z.append((r,c))
 missing=[(i,j)for i,j in E if not any(r>>i&c>>j&1 for r,c in Z)];assert missing
 print(f'PASS six omitted P balances {D}, exact cost 11, {len(Ew)} positive-weight original cells must all be private; {len(T)} tight rectangles, {len(Z)} survive mandatory pair determinants, {len(missing)} original positive cells uncovered, e.g. {missing[0]}. All width-11 cases in this stress orbit impossible.',flush=True)
if __name__=='__main__':go([int(a)for a in sys.argv[1:]if a!='generate'],'generate'in sys.argv)
