"""Global joint cover/capacity for rank-one 6D polar local-stress branch. T-occupied common-plane labels belong to Γ0, all other labels relaxed to Γ_D but cannot contribute to the complete failed set D."""
from polar_dd_audit import S,dd
from polar_capacity_census import reps
from positive_orbits import G
from refined_cnf import O
from scipy.optimize import linprog
from scipy.sparse import vstack,hstack,csr_matrix,csc_matrix,eye
import numpy as np,sys,json
from pathlib import Path
from collections import Counter
from functools import lru_cache
h=Path(__file__).resolve().parent
def profiles(D):
 P=set();k=len(D)
 for l in (h/f'polar_rankone_{k}.log').read_text().splitlines():
  if not l.startswith('EMBED '):continue
  t=l.split();d=tuple(map(int,t[1:k+1]))
  if d!=D:continue
  marks=[0]*6
  for s in t[k+2:]:
   c,j=map(int,s.split(':'))
   for i in range(6):
    if c>>i&1:marks[i]|=1<<D[j]
  P.add(tuple(sorted(x for x in marks if x)))
 return P
def solve(D,pr=False):
 P=profiles(D)
 if not P:return None
 G0=[g for g in G if {g[t]for t in D}==set(D)];De=sum(1<<i for i in D);allu=(1<<32)-1;E=sorted((i,j)for i,r in enumerate(S)for j,x in enumerate(r)if x!=O);es=set(E);oo={}
 while es:
  i,j=min(es);o={(g[32+i],g[j])for g in G0};assert o<=es;es-=o
  for t in o:oo[t]=len(set(oo.values())) if False else -1
  if len(es)+len(o)==len(E):idx=0
  for t in o:oo[t]=idx
  idx+=1
 cells=len(set(oo.values()));orb=np.array([oo[e]for e in E]);rrow=np.array([i for i,j in E]);ccol=np.array([j for i,j in E]);size=np.bincount(orb,minlength=cells)
 crop=lambda t,g:sum(1<<g[j]for j in D if t>>j&1)
 tags={0}|{t for m in P for t in m};canon={t:min(crop(t,g)for g in G0)for t in tags};typeid=sorted(set(canon.values()));typ={t:k for k,t in enumerate(typeid)};fam=sorted(set(tuple(sorted(typ[canon[t]]for t in p))for p in P));n=len(typeid);red=[None]*n;D0,N0=dd([],'/tmp/ico_polar_dd');Y,Nd=dd(D,'/tmp/ico_polar_dd')
 for it,t in enumerate(typeid):
  angle=[]
  for r,c in (Y if not t else D0):
   if t&~c:continue
   c &= (allu^De)|t
   if not c:continue
   A=(np.right_shift(np.uint64(r),rrow.astype(np.uint64))&np.right_shift(np.uint64(c),ccol.astype(np.uint64))&1).astype(bool);angle.append(np.bincount(orb[A],minlength=cells))
  red[it]=(np.unique(np.array(angle,dtype=np.int16),axis=0)if angle else np.zeros((0,cells),dtype=np.int16))
 invalid={i for i,v in enumerate(red)if not len(v)}
 assert 0 not in invalid;fam=[p for p in fam if not(invalid&set(p))]
 if not fam:print('ALL MARKED FAMILIES lack a nonzero common balance label:',D,flush=True);return
 YL=np.array([[list(p).count(i) if i else 11-len(p) for i in range(n)]for p in fam],dtype=np.int16);AA=[]
 for i,v in enumerate(red):
  if not len(v):continue
  side=csr_matrix(([-1.]*len(v),(np.arange(len(v)),np.full(len(v),i))),shape=(len(v),n));AA.append(hstack((csr_matrix(v),side)))
 AA.append(hstack((csr_matrix((len(YL),cells)),csr_matrix(YL))))
 AB=vstack(AA,format='csc');b=np.zeros(AB.shape[0]);b[-len(YL):]=1.;c=np.r_[-size,np.zeros(n)];it=linprog(c,A_ub=AB,b_ub=b,bounds=(0,None),method='highs');assert it.success,it.message
 scale=10**8;w=np.rint(it.x[:cells]*scale).astype(np.int64);cost=np.array([max((int(vv)for vv in a.astype(np.int64)@w),default=0)for a in red],dtype=np.int64);total=int(w@size);caps=YL.astype(np.int64)@cost;maxcap=int(caps.max());print('D',D,'ordinary Γ0/Γ_D mixed capacity over all complete marked profiles:',len(P),'reduced',len(fam),'cone rays',Nd,'outside catalog',len(Y),'cell vars',cells,'constraint rows',AB.shape[0],'exact demand/max-profile',total,maxcap,'exclude?',total>maxcap,'excluded profile group count',sum(v<total for v in caps),'remaining',sum(v>=total for v in caps),flush=True)
 key='_'.join(map(str,D));f=h/f'polar_rankone_joint_{key}.json';f.write_text(json.dumps({'D':D,'w':w.tolist(),'total':total,'max':maxcap,'typeid':typeid,'period':cost.tolist(),'profile':fam,'caps':caps.tolist()},separators=(',',':'))+'\n')
 return total,maxcap
if __name__=='__main__':
 k=int(sys.argv[1]);D=tuple(map(int,sys.argv[2:]));[solve(d)for d,s in reps(k)if not D or d==D]
