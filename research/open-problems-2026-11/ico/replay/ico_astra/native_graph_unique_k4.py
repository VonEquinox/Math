"""Derive the entire forced ray-coefficient lift over Q(phi) from original S, physical native bad-support D and the established rank+>=11 after deleting any one column. No assumption on factor or stress symmetry; excluding one nonnegative ray uses all targets jointly, not a ray's presence in a maximal rectangle."""
from native_graph_lift_rectangle import *
from fractions import Fraction as Q
import argparse
from itertools import combinations
from residual_screen import matrix_rank,sign
from refined_cnf import encode
def exact():
 m=32076336;R,P,V,N,se,geom=build(m);miss=[i for i in range(30)if i not in se];assert len(miss)==len(N)==2 and all(geom[j][1]==1 for j in miss);nr=R.cols
 # A ray zero in every unambiguous column and on every other ambiguous column has support at most a single physical column, hence cannot occur in any true width-eleven shape.
 dead={i for i in range(nr)if all(P[j][i]==V[j][i]==0 for j in se)and sum(bool(P[j][i]or V[j][i]or N[k][i])for k,j in enumerate(miss))<=1};assert dead=={11,19}
 for k,j in enumerate(miss):
  c=next(i for i in dead if N[k][i]);a=-P[j][c]/N[k][c];b=-V[j][c]/N[k][c];P[j]=[x+a*z for x,z in zip(P[j],N[k])];V[j]=[x+b*z for x,z in zip(V[j],N[k])];assert all(P[j][i]==V[j][i]==0 for i in dead)
 S=[[(int(P[j][i]),int(V[j][i]))for j in range(30)]for i in range(nr)];assert all((P[j][i],V[j][i])==z and sign(z)>=0 for i,r in enumerate(S)for j,z in enumerate(r))
 S0=load(False);Aa=R*Matrix(P).T;Bb=R*Matrix(V).T;assert all(Aa[i,j]==S0[i][j][0]and Bb[i,j]==S0[i][j][1]for i in range(32)for j in range(30))
 Y=[r for r in S if any(x!=(0,0)for x in r)];n=len(Y);J,rs=bool_rect(Y);A0=np.array([[int(r>>i&1 and c>>j&1)for i,j in J]for r,c in rs]);res=linprog(-np.ones(len(J)),A_ub=csc_matrix(A0),b_ub=np.ones(len(rs)),bounds=(0,1),method='highs');uf=best_fooling(Y,3)
 print('PASS all physical ray coefficients completely forced, with actual Q(phi) 32x30 factorization reconstructing S; exact 18x30 matrix has rank',matrix_rank(Y),'positive',len(J),'max rects',len(rs),'bool LP',-res.fun,'fool',len(uf),uf,flush=True);(T/'K4forced18.json').write_text(json.dumps({'D':m,'dead':sorted(dead),'S':Y,'sel':[i for i in range(nr)if i not in dead],'A':uf},separators=(',',':')))
 return Y,uf
if __name__=='__main__':
 Y,A0=exact()
 if len(sys.argv)>1:encode(Y,11,sys.argv[1],A0,True,True,False,False)
