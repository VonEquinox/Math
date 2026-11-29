from gale_full_vertex_space import *
from positive_orbits import orbs,G
from collections import defaultdict
from fractions import Fraction as Q
def go(n):
 S,B,H=prep(n);m=len(H);X=json.loads((here/f'full_vertex_space{n}.json').read_text())['rect'];R0=[(r,c)for r,c in X];W=np.array([[float(fl(x))for x in w]for w in H]);N=(1<<m)-1;Y=[]
 for r,c in R0:
  J=[i for i in range(m)if not (r>>i&1)];q,s,t=np.linalg.svd(W[J],full_matrices=True);K=t[sum(s>1.e-8):].T; Z=W@K
  v=linprog(-sum(Z),A_ub=-Z,b_ub=np.zeros(m),bounds=[(-1,1)]*K.shape[1],method='highs');assert v.success
  if v.fun< -1e-6:Y.append((r,c))
 print('real cone-feasible blocks (floating scout)',len(Y),Counter(c.bit_count()for r,c in Y))
 e=[(i,j)for i in range(m)for j in range(n)if S[i][j]!=O];V=[(0,j)for j in range(n)]
 for desc,ls in [('span',R0),('positive',Y)]:
  A=np.array([[int(r>>i&c>>j&1)for r,c in ls]for i,j in e]+[[int(c>>j&1)for r,c in ls]for i,j in V]);b=np.r_[np.ones(len(e)),np.ones(n)];nv=len(ls)
  for size in (3,4):
   b[-n:]=size;d=linprog(np.ones(nv),A_ub=-A,b_ub=-b,bounds=(0,None),method='highs');print('n',n,desc,'slot size',size,'simultaneous occupancy+cover LP',d.success,d.fun if d.success else d.message,flush=True)
   if not d.success:continue
   wt=-d.ineqlin.marginals; z=[str(Q(float(x)).limit_denominator(100000))for x in wt];(here/f'full_vertex_dual{n}_{size}_{desc}.json').write_text(json.dumps(z,separators=(',',':'))+'\n')
if __name__=='__main__':go(int(sys.argv[1]))
