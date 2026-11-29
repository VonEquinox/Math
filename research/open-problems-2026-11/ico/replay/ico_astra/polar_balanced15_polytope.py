"""Facet census and exact rectangle lower probes for the newly identified BALANCED fifteen-point four-dimensional polytope itself. If this target has nonnegative rank >11, an exactly-15 middle section of an eleven-vertex six-dimensional outer is impossible."""
from polar_rankone_five_bands import S as SS,O,add,mul,neg,div,sign,sumq,keyq
from gale_full_vertex_space import ker,ref
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from scipy.sparse import csr_matrix
from scipy.optimize import linprog
import numpy as np,sys,subprocess,json
h=Path(__file__).resolve().parent
def target(pos='012'):
 X=json.loads((h/f'polar_balanced15_{pos}.json').read_text());U=[[tuple(map(Q,v))for v in row]for row in X['U']];Z=list(zip(*U));iv=ref(Z)[0];assert len(iv)==5;P=[[v[i]for i in iv]for v in Z];F={}
 def dot(a,b):return sumq(mul(x,y)for x,y in zip(a,b))
 for idx in combinations(range(15),4):
  K=ker([P[i]for i in idx]);assert len(K)>=1
  if len(K)!=1:continue
  v=K[0];z=[dot(q,v)for q in P];ss={sign(x)for x in z};assert 0 in ss
  if 1 in ss and -1 in ss:continue
  if -1 in ss:z=[neg(y)for y in z]
  m=sum(1<<i for i,x in enumerate(z)if x==O);scale=next(x for x in z if x!=O);row=[div(x,scale)for x in z];assert m not in F or F[m]==row;F[m]=row
 return P,[F[m]for m in sorted(F)]
def menus(s):
 n=len(s);rm=[sum(1<<i for i,v in enumerate(r)if v!=O)for r in s];Z={}
 for c in range(1,1<<15):
  r=sum(1<<i for i,a in enumerate(rm)if not(c&~a))
  if not r or r in Z:continue
  cc=(1<<15)-1
  for i,v in enumerate(rm):
   if r>>i&1:cc&=v
  Z[r]=cc
 return list(Z.items())
def main():
 P,S=target();Y=menus(S);E=[(i,j)for i,r in enumerate(S)for j,v in enumerate(r)if v!=O];print('balanced extremal 15-outer itself: exact homogeneous dim',len(P[0]),'facets',len(S),'vertices',len(P),'nonzero slack entries',len(E),'maximal rectangles',len(Y),flush=True)
 B=sorted({tuple(i for i,(r,c)in enumerate(E)if u>>r&v>>c&1)for u,v in Y});rr=[];cc=[]
 for i,z in enumerate(B):rr.extend([i]*len(z));cc.extend(z)
 A=csr_matrix((np.ones(len(rr),dtype=np.int64),(rr,cc)),shape=(len(B),len(E)));op=linprog(-np.ones(len(E)),A_ub=A,b_ub=np.ones(len(B)),bounds=(0,None),method='highs');w=np.rint(op.x*10**7).astype(np.int64);de=int(w.sum());cap=int(np.max(A@w));print('all-ordinary-rectangles strict certificate',de,cap,de/cap,'over11',de>11*cap,flush=True)
 ff=h/'polar_balanced15_target_slack.json';sout=[[[str(v[0]),str(v[1])]for v in row]for row in S];ff.write_text(json.dumps({'S':sout,'ordinary_numerator':de,'ordinary_cap':cap,'weights':w.tolist()},separators=(',',':'))+'\n')
 if len(E)<=840:
  ed=[[b for b,(f,k)in enumerate(E[:n])if S[f][j]==O or S[i][k]==O]for n,(i,j)in enumerate(E)];st=str(len(E))+'\n'+'\n'.join(' '.join(map(str,[i,len(z),*z]))for i,z in enumerate(ed));o=subprocess.run(['/tmp/ico_gfool2','12','50000000'],input=st,text=True,capture_output=True,check=True).stdout.split();print('exact ordinary zero-cross fooling set',o[:3],[E[int(i)]for i in o[3:]],flush=True)
if __name__=='__main__':main()
