"""Fast exact post-certified common-direction capacities on true-width-seven K5 cases. Single/row LP only; a failure to find a strict integer separator is OPEN. Actual rays and physical orbit relabels shared with independent full atlas. We include no private numerical pair unless it really occurs in the verified certificate."""
from native_graph_k5_cal2_support_atlas import *
from native_graph_k5_cal2_generalweights import getgroups
from scipy.sparse import csc_matrix,csr_matrix,bmat
from scipy.optimize import linprog
from functools import lru_cache
from collections import Counter
import sys
out=z/'allRowWeights';out.mkdir(exist_ok=True);at=z/'shapeAtlas';perms=[[imagef(m,g)for m in range(1024)]for a,b,g in gperm];full=sum(1<<i for i in range(24)if i not in H);Hown=bitmem(hinge);E=[(*e,1)for n,e in enumerate(C0)if not Hown[n]]+[(-1,i,2)for i in range(24)if i not in H];dem=np.array([d for i,j,d in E],dtype=np.int64);ix=np.array([i if i>=0 else j for i,j,d in E]);jx=np.array([j if i>=0 else 0 for i,j,d in E]);rs0=np.array([i<0 for i,j,d in E]);
@lru_cache(maxsize=140)
def getR(d):
 dd=min(g[d]for g in perms);k=next(k for k,g in enumerate(perms)if g[dd]==d);a,b,g=gperm[k];f=(at/f'{dd}.txt').read_text().splitlines();M=np.array([list(map(int,l.split()))for l in f[2:]],dtype=np.int32);rm=np.zeros(len(M),dtype=np.int32);cm=rm.copy()
 for j,u in enumerate(a):rm|=((M[:,0]>>j)&1)<<u
 for j,u in enumerate(b):cm|=((M[:,1]>>j)&1)<<u
 return (rm,cm)
@lru_cache(maxsize=70)
def prep(d,q):
 rm,cm=getR(d);rq=sum(1<<fixed[j]for j in range(10)if q>>j&1);sel=(rm&rq)==rq;rm=rm[sel];cm=cm[sel];m0=(rm[:,None]>>ix&1)*((cm[:,None]>>jx&1)|rs0);return csr_matrix(m0.astype(np.int8))
def run(L,i,E0,g,bud,extra):
 BB=getgroups(E0,g,bud);M=[prep(d,r)for d,r,k in BB];counts=[m.shape[0]for m in M];assert all(counts);n=len(M);nz=len(E);nuse=[c for d,r,c in BB];seen=set();off=np.cumsum([0]+counts);N=off[-1]
 # Highly transposed primal LP: target includes auxiliary lambda; all lower-bound candidates require exact integer recomputation.
 H=np.repeat(np.arange(n),counts);T=csr_matrix((np.ones(N),(H,np.arange(N))),shape=(n,N));G=bmat([[*[-v.T for v in M],None],[*[T[:,off[j]:off[j+1]]for j in range(n)],csr_matrix(-np.array(nuse)[:,None])]],format='csc');f=linprog(np.r_[np.zeros(N),1],A_ub=G,b_ub=np.r_[-dem,np.zeros(n)],bounds=(0,None),method='highs');assert f.success;w=np.rint(-f.ineqlin.marginals[:nz]*10**6).astype(np.int64);caps=[int((m@w).max())for m in M];tot=int(dem@w);hi=sum(a*b for a,b in zip(nuse,caps));
 if tot<=hi:print('FAST OPEN',L,i,E0,round(float(f.fun),7),flush=True);return
 win=[(int(o),d,(i0,j0))for (i0,j0,d),o in zip(E,w)if o];assert all(o>0 for o,d,e in win);(out/f'{L}_{i}.json').write_text(json.dumps({'E':E0,'ii':i,'grp':g,'budget':bud,'stack':BB,'counts':counts,'w':win,'limits':caps,'demand':tot},separators=(',',':')));print('FAST PASS',L,i,E0,tot-hi,flush=True)
if __name__=='__main__':
 L,sh,mo=map(int,sys.argv[1:4]);qs=json.load((z/f'parts{L}.json').open());closed={int(f.stem.split('_')[1])for o in(out,z/'fastWeights')for f in o.glob(f'{L}_*.json')};arch={(u['E'],tuple(u['grp']),tuple(u['budget']))for f in z.glob(f'p{L}_*.json')if(u:=json.load(f.open()))};first=set()
 for f in t.glob(f'cal2P{L}fast_*.log'):
  for l in f.open():
   q=l.split()
   if q[:2]==['FAST','OPEN']:first.add(int(q[3]))
 orderindices=sorted(range(len(qs)),key=lambda i:(i not in first,i))
 for i in orderindices:
  e,g,n=qs[i]
  if L in (2,3)and not(all(2<=x<=3 for x in n[:-1]) and sum(x-1 for x in n[:-1])<=3):continue
  if i%mo==sh and i not in closed and(e,tuple(g),tuple(n))not in arch:run(L,i,e,g,n,0)
