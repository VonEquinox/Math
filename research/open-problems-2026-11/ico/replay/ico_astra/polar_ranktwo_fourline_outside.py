"""Assume exactly four failed blocks K and four L slots in polar 6D rank 2. Previous complete four-target marked line cones provide true Γ0 outlines. The virtual opposite-pair height v is sum of two Γ_D columns with supp⊆supp(v). For a safe upper bound on twin coverage, even allow *every* admissible Γ_D extreme ray on that support to fill independently anywhere it vanishes on the target incidences. The 10-s remaining true sources are relaxed to Γ_K. Weighted residual proof checks integer weights over every actual Γ_K allowed rectangle."""
from polar_rankone_four_line import h,S,O,prlist,reps
from polar_dd_audit import dd,H,A,I,equations
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
import numpy as np,sys,json,subprocess,os
from functools import lru_cache,reduce
from operator import or_
from collections import Counter
from polar_ranktwo_three_forest import maxim
FULL=(1<<32)-1
prlist_cached=lru_cache(None)(prlist)
@lru_cache(None)
def rr(D):
 T=equations(D,H,A,I);s=' '.join(map(str,[len(T),*(v for r in T for v in r)]))+'\n';v=list(map(int,subprocess.run([os.environ.get('ICO_EXCEPTIONAL_GAMMA','/tmp/ico_polar_dd')],input=s,text=True,capture_output=True,check=True).stdout.split()));assert len(v)==3+v[0];return v[3:]
Jallowed=[sum(1<<j for j in range(32)if S[i][j]!=O)for i in range(30)]
@lru_cache(None)
def raysupport(r):
 c=FULL
 for i in range(30):
  if r>>i&1:c&=Jallowed[i]
 return c

def data(K):
 f=h/('polar_four_tree_'+'_'.join(map(str,K))+'.json');X=json.loads(f.read_text());P={x['p']:x for x in X['profiles']};tag='_'.join(map(str,K));E=[(i,j)for i in range(30)for j in range(32)if S[i][j]!=O and j not in K];ei={a:1<<k for k,a in enumerate(E)};cols={}
 @lru_cache(None)
 def rect(r,c):return sum(ei.get((i,j),0)for i in range(30)if r>>i&1 for j in range(32)if c>>j&1)
 @lru_cache(None)
 def twin(D,r):return reduce(or_,(rect(z,raysupport(z))for z in rr(D)if not(z&~r)),0)
 X=json.loads((h/'polar_ranktwo_fourline_splitfaces.json').read_text());cases=next(v[2]for v in X if tuple(v[0])==K);groups={4:[],5:[]}
 for ip,k,l,D,F,delta in cases:
  ps=P[ip];marks=prlist_cached(K)[ip];
  if any(sum(t>>j&1 for t in marks)>2 for j in K):continue # genuine signed-line circuit cannot be a triple
  y=ps['face_tuples'][k][1];r,c=y[l];a=twin(tuple(D),r)|reduce(or_,(rect(r,c)for t,(r,c)in enumerate(y)if t!=l),0);groups[len(y)].append(a)
 return E,groups,rect

def solve(K):
 E,gs,rect=data(K);m=len(E);full=(1<<m)-1;Y={rect(r,c)for r,c in dd(K,'/tmp/ico_polar_dd')[0]}-{0};rv=[];cv=[]
 for j,y in enumerate(Y):
  while y:b=y&-y;y-=b;rv.append(j);cv.append(b.bit_length()-1)
 M=csr_matrix((np.ones(len(rv),dtype=np.int8),(rv,cv)),shape=(len(Y),m));res=[]
 for n,gr in gs.items():
  if not gr:continue
  wmax=maxim(gr);need=[[i for i in range(m)if not(a>>i&1)]for a in wmax];q=10-n;pend=set(range(len(need)));weak=[];weights=[]
  while pend:
   j=min(pend);a=need[j];M1=M[:,a];o=linprog(-np.ones(len(a)),A_ub=M1,b_ub=np.ones(M1.shape[0]),bounds=(0,None),method='highs');assert o.success;w=np.zeros(m,dtype=np.int64);w[a]=np.rint(o.x*1e7).astype(np.int64);cap=int((M@w).max());assert cap>0;good=[i for i in pend if int(w[need[i]].sum())>q*cap]
   if j not in good:weak.append([j,round(-o.fun,8)]);pend.remove(j)
   pend-=set(good);weights.append([[i,int(v)]for i,v in enumerate(w)if v]);print('K',K,'slots',n,'maximal',len(wmax),'outside q',q,'verified current ratio',int(w[a].sum())/cap,'good/remaining',len(good),len(pend),flush=True)
  res.append({'s':n,'worst':list(map(str,wmax)),'weights':weights,'weak':weak});print('FINAL',K,'s',n,'scope count',len(gr),'maximal',len(wmax),'still open',len(weak),flush=True)
 (h/('polar_ranktwo_fourline_ext_'+'_'.join(map(str,K))+'.json')).write_text(json.dumps({'K':K,'E':E,'cases':res},separators=(',',':'))+'\n')
if __name__=='__main__':
 sh,mod=map(int,sys.argv[1:3]);
 for k,(K,sz)in enumerate(reps(4)):
  if k%mod==sh:solve(K)
