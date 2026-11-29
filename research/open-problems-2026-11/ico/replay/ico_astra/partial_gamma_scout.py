'''Metadata for a given set of nonfull target vertices. SVD/LP for discovery only.'''
from gale_partial_deformation import *
from scipy.optimize import linprog
from collections import Counter
from positive_orbits import G,orbs
def scout2(drop):
 n=30;S,B,A,K=info();H=list(zip(*ker([a for j,a in enumerate(A)if j not in drop])));m=len(H);D=len(H[0]);h=np.array([[float(fl(x))for x in r]for r in H]);nf=(1<<m)-1;cache={}
 def close(mask):
  if mask not in cache:
   k=[i for i in range(m)if mask>>i&1];V=h[k];q,s,t=np.linalg.svd(V,full_matrices=True);r=sum(s>1.e-7);E=t[r:];cache[mask]=nf if not len(E)else sum(1<<i for i,d in enumerate(np.max(abs(h@E.T),axis=1))if d<1.e-7)
  return cache[mask]
 seen={0};stack=[0];Z=[]
 while stack:
  a=stack.pop();C=sum(1<<j for j,p in enumerate(B)if p&~a==0)
  if a:Z.append((nf^a,C))
  for b in B:
   if not b&~a:continue
   c=close(a|b)
   if c!=nf and c not in seen:seen.add(c);stack.append(c)
 if '--raw' in sys.argv:
  key='_'.join(map(str,drop));(here/f'partial_gamma_{key}_1.json').write_text(json.dumps({'all':Z},separators=(',',':'))+'\n');return
 Y=[];status={};stab=[g for g in G if {g[32+j]for j in drop}==set(drop)]
 def im(r,g):return sum(1<<g[i] for i in range(32)if r>>i&1)
 for r,c in Z:
  if r not in status:
   U=[i for i in range(m)if not r>>i&1];q,s,t=np.linalg.svd(h[U],full_matrices=True);K=t[sum(s>1.e-8):].T;V=h@K[:,:];v=linprog(-sum(V),A_ub=-V,b_ub=np.zeros(m),bounds=[(-1,1)]*K.shape[1],method='highs');assert v.success
   for g in stab:status[im(r,g)]=v.fun<-1e-6
  if status[r]:Y.append((r,c))
 e=[(i,j)for i in range(m)for j in range(n)if S[i][j]!=O];M=np.array([[int(r>>i&c>>j&1)for r,c in Y]for i,j in e]+[[int(c>>j&1)for r,c in Y]for j in range(n)])
 for sz0 in (1,3,4):
  bb=[1]*len(e)+[sz0 if j not in drop else 1 for j in range(n)];d=linprog(np.ones(len(Y)),A_ub=-M,b_ub=-np.array(bb),bounds=(0,None),method='highs');assert d.success
  print('drop',drop,'dim',D,'blocks',len(Z),'positive allowed',len(Y),'full size',sz0,'lower',d.fun,flush=True)
  wd=[str(Fraction(float(v)).limit_denominator(1000000))for v in -d.ineqlin.marginals];(here/('partial_gamma_'+'_'.join(map(str,drop))+f'_{sz0}.json')).write_text(json.dumps({'weights':wd,'all':Z,'positive':Y},separators=(',',':'))+'\n')
if __name__=='__main__':scout2([int(x)for x in sys.argv[1:] if x!='--raw'])
