"""A metric-free, codimension-aware lower certificate for unrestricted source orientations. A genuine target vertex of a six-dimensional outer over P has a representative with <=4 active source labels. If its native transverse rhombic stress is nonzero, the labels lie in its normal plane, hence <=3 (and stronger local rank can reduce further). Fractions below relax true labels; fee p_j is paid once per actually active source per column. No extra count is imposed on an enlarged rectangle."""
from gamma_dd_census import E,B,A,catalog,here,F,np,linprog
from itertools import chain
from scipy.sparse import coo_matrix
from collections import Counter
import json,sys
def covering(Y,b,w0=None):
 nr=len(Y);ni={q:i for i,q in enumerate(E)};n=len(E)
 if w0 is None:
  ab=[];ix=[];jy=[];vv=[]
  for a,(r,c) in enumerate(Y):
   r0=[i for i in range(32)if r>>i&1]
   for j in range(30):
    if not(c>>j&1):continue
    i0=len(ab);t=nr+i0;ab.append((a,j));u=n+30+i0
    for i in r0:ix.append(ni[i,j]);jy.append(t);vv.append(-1.)
    ix.extend([n+j,u,u]);jy.extend([t,t,a]);vv.extend([1.,1.,-1.])
  nx=nr+len(ab);nz=n+30+len(ab);M=coo_matrix((vv,(ix,jy)),shape=(nz,nx)).tocsr();z=linprog(np.r_[np.ones(nr),np.zeros(len(ab))],A_ub=M,b_ub=np.r_[np.full(n,-1.),b,np.zeros(len(ab))],bounds=(0,None),method='highs');assert z.success;w=np.maximum(0,np.rint(-1.e7*z.ineqlin.marginals[:n])).astype('int64').tolist();p=np.maximum(0,np.rint(-1.e7*z.ineqlin.marginals[n:n+30])).astype('int64').tolist()
 else:w,p=w0
 assert len(w)==n and len(p)==30 and min(w)>=0 and min(p)>=0
 # A single true source may choose any subcollection of its candidate columns. Its profit is at most the sum of positive per-column contributions; choices need not coexist for the upper bound.
 W=[[0]*30 for i in range(32)]
 for (i,j),x in zip(E,w):W[i][j]=x
 tot=sum(w)-sum(x*y for x,y in zip(b,p));cap=max(sum(max(0,sum(W[i][j]for i in range(32)if r>>i&1)-p[j])for j in range(30)if c>>j&1)for r,c in Y)
 return tot,cap,w,p
def go(d,rep=False):
 Y,n,m=catalog(d,'/tmp/ico_gam_dd'if not rep else'/tmp/ico_gam_dd_rank');b=[3 if j in d else 4 for j in range(30)];path=here/'true_circuit_budget_certificates';path.mkdir(exist_ok=True);f=path/('_'.join(map(str,d))+'.json');old=json.loads(f.read_text())if f.exists()else None
 a,c,w,p=covering(Y,b,(old['w'],old['p'])if old else None);assert c>0
 if old:assert old['ac']==[a,c]and old['nr']==len(Y)
 else:f.write_text(json.dumps(dict(w=w,p=p,ac=[a,c],nr=len(Y)),separators=(',',':'))+'\n')
 print('real sparse-column cover',d,'net-demand/one-source quota',a,c,float(F(a,c)),'source fees',[(j,p[j])for j in range(30)if p[j]],'STRICT'if a>11*c else'open',flush=True);return a>11*c
if __name__=='__main__':
 if sys.argv[1]=='baseline':go((),False)
 else:go(tuple(map(int,sys.argv[1].split('_'))),'--replay'in sys.argv)
