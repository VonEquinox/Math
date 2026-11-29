from native_graph_ray_lift import *
from refined_cnf import best_fooling
from residual_screen import sign,matrix_rank
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
def exact_matrix(m):
 R,P,Q,N,se,geom=build(m);Y=[[(int(P[j][i]),int(Q[j][i]))for j in se]for i in range(R.cols)]
 assert all(z[0]==P[j][i]and z[1]==Q[j][i]for i,row in enumerate(Y)for j,z in zip(se,row)) # only when integral
 return R,se,Y
def bool_rect(S):
 n=len(S);m=len(S[0]);rr=[sum(1<<j for j,q in enumerate(s)if q!=(0,0))for s in S];pos=[(i,j)for i,r in enumerate(S)for j,q in enumerate(r)if q!=(0,0)];fc={(1<<m)-1}
 for r in rr:fc|={a&r for a in fc}
 Y=sorted({(sum(1<<i for i,r in enumerate(rr)if c&~r==0),c)for c in fc-{0}}-{(0,(1<<m)-1)})
 return pos,Y
def calc(m):
 R,se,S=exact_matrix(m);print('nonzero rows',[(i,sum(map(lambda a:a!=(0,0),v)))for i,v in enumerate(S)],'rank',matrix_rank(S),flush=True);Y0=[r for r in S if any(x!=(0,0)for x in r)];J,rs=bool_rect(Y0)
 A0=np.array([[int(r>>i&1 and c>>j&1)for i,j in J]for r,c in rs]);res=linprog(-np.ones(len(J)),A_ub=csc_matrix(A0),b_ub=np.ones(len(rs)),bounds=(0,1),method='highs');print('lift dims',len(Y0),len(se),'max rectangles',len(rs),'binary dual',-res.fun,'fooling',best_fooling(Y0,0.8),flush=True);(T/f'fixed{m}.json').write_text(json.dumps({'m':m,'cols':se,'S':S},separators=(',',':')))
if __name__=='__main__':calc(int(sys.argv[1]))
