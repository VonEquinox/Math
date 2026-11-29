'''Find intrinsic nonnegative cone face closure for every linear zero-block; use only as numerical candidate pending exact positive dependence replay.'''
from partial_gamma_scout import *
import scipy.sparse as sp
from scipy.optimize import milp,Bounds,LinearConstraint
def solve(drop,mi=False):
 n=30;S,B,A,C=info();m=len(S);W=list(zip(*ker([r for j,r in enumerate(A)if j not in drop])));D=len(W[0]);H=np.array([[float(fl(y))for y in x]for x in W]);key='_'.join(map(str,drop));stab=[g for g in G if set(g[32+j]for j in drop)==set(drop)];X=json.loads((here/f'partial_gamma_{key}_1.json').read_text());ls=X['all'];seen={};Z=[];Y=set();allm=(1<<32)-1;cuts=Counter()
 def im(r,g):return sum(1<<g[i] for i in range(m)if r>>i&1)
 for raw,c in ls:
  if raw not in seen:
   I=[i for i in range(m)if not(raw>>i&1)];q,s,t=np.linalg.svd(H[I],full_matrices=True);K=t[sum(s>1.e-8):].T;V=H@K;d=K.shape[1]
   P0=dict(c=np.r_[np.zeros(d),-np.ones(m)],A_ub=np.c_[-V,np.eye(m)],b_ub=np.zeros(m),bounds=[(None,None)]*d+[(0,1)]*m)
   ans=linprog(**P0,method='highs')
   if not ans.success:ans=linprog(**P0,method='highs-ipm',options={'presolve':False})
   r=raw # Full unconstrained linear support is always a safe relaxation, even under an undetermined LP.
   if ans.success:
    tt=ans.x[d:]
    if np.maximum(-tt,tt-1).max()<1.e-6 and np.minimum(tt,1-tt).max()<1.e-6:
     proposed=sum(1<<i for i,x in enumerate(tt)if x>0.5)
     if not (proposed&~raw):r=proposed
   if not ans.success:print('uncertain numerical cone, conservatively retained raw mask',raw,flush=True)
   for g in stab:seen[im(raw,g)]=im(r,g)
  r=seen[raw];cpos=sum(1<<j for j,x in enumerate(B)if not(x&r));assert not(c&~cpos)
  if r:Y.add((r,cpos))
  Z.append((raw,c,r,cpos));cuts[(r!=raw,r==0)]+=1
 Y=sorted(Y);e=[(i,j)for i in range(m)for j in range(n)if S[i][j]!=O];M=np.array([[int(r>>i&c>>j&1)for r,c in Y]for i,j in e]+[[int(c>>j&1)for r,c in Y]for j in range(n)]);print('drop',drop,'dim',D,'old',len(ls),'true feasible closure types',len(Y),'change',cuts,flush=True)
 for sz0 in (1,3,4):
  bb=[1]*len(e)+[sz0 if j not in drop else 1 for j in range(n)];d=linprog(np.ones(len(Y)),A_ub=-M,b_ub=-np.array(bb),bounds=(0,None),method='highs');assert d.success
  print('drop',drop,'full size',sz0,'true cone fractional',d.fun,flush=True)
  wd=[str(Fraction(float(v)).limit_denominator(1000000))for v in -d.ineqlin.marginals];(here/f'partial_gamma_cones_{key}_{sz0}.json').write_text(json.dumps({'weights':wd,'all':Z,'positive':Y},separators=(',',':'))+'\n')
 if mi:
  d=milp(np.ones(len(Y)),integrality=np.ones(len(Y)),bounds=Bounds(0,1),constraints=LinearConstraint(sp.csc_array(M[:len(e)]),1,np.inf),options={'time_limit':120,'mip_rel_gap':0});print('ordinary integral MIP',d.status,d.fun,d.mip_dual_bound,flush=True)
if __name__=='__main__':solve([int(q)for q in sys.argv[1:]if q!='mip'],'mip'in sys.argv)
