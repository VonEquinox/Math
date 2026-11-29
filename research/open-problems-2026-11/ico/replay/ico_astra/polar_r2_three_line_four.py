"""Enumerate every three-L/four-failure core; combine two actual partially-balanced twin families with the three actual balanced labels. On every exact joint line-shape face (or a conservative face relaxation), locate physical cells no marked source can possibly hit. Remaining 11-(#used virtual/real slots+2) labels individually satisfy Gamma_K; an integer dual may strictly beat that budget. Do not assume arbitrary allowed cells are true positive."""
from polar_r2_three_line_cores import *
from polar_rankone_four_line import prlist
from polar_ranktwo_fourline_outside import rr,raysupport,FULL
from polar_ranktwo_three_forest import maxim
from polar_dd_audit import dd as menu, A as Bal,I as Bc
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
import numpy as np,os
def crop(m,g):
 return sum(1<<g[j]for j in range(32)if m>>j&1)
def form(K,P):
 refp=lambda m:sum(1<<K[j]for j in range(4)if m>>j&1);q=[refp(i)for i in P];g0=[g for g in G if {g[j]for j in K}==set(K)];solutions=[(tuple(sorted(crop(y,g)for y in q if y)),tuple(sorted(crop(y,g)for y in q[3:])))for g in g0];return min(solutions)
@lru_cache(None)
def old(K):return prlist(K)
def count():
 X=json.loads((h/'polar_r2_3line_cores4.json').read_text());ct=Counter()
 for K,orb,s,raw in X:
  K=tuple(K);F=old(K);family=set(form(K,P)for P,n in raw);st=Counter()
  for pr,virt in family:
   v=sum(sum(t>>j&1 for t in pr)==1 for j in K);st[len(pr),v,pr in F]+=1
  print(K,len(family),dict(st),flush=True);ct.update(st)
 print('TOTAL',dict(ct),flush=True)
@lru_cache(None)
def dim(D,rows):
 r=[i for i in range(30)if rows>>i&1];ac={x for j,v in Bc.items()if j not in D for x in v}
 if not r:return 0
 return len(r)-len(ref([[z[i]for i in r]for t,z in enumerate(Bal)if t in ac])[0])
@lru_cache(None)
def catalog(K):
 Y=menu(K,'/tmp/ico_polar_dd')[0];E=[(i,j)for i in range(30)for j in range(32)if S[i][j]!=O and j not in K];rect=lambda r,c:sum(1<<k for k,(i,j)in enumerate(E)if r>>i&c>>j&1);ext=sorted({rect(r,c)for r,c in Y}-{0});return E,ext
def run(K):
 K=tuple(K);C=next(x for x in json.loads((h/'polar_r2_3line_cores4.json').read_text())if tuple(x[0])==K)
 fam={form(K,P)for P,n in C[3]};F=old(K);e,f=(),();q=h/('polar_four_tree_'+'_'.join(map(str,K))+'.json');od={z['p']:z for z in json.loads(q.read_text())['profiles']};E,H=catalog(K);m=len(E);cache=Counter();g={4:[],5:[]};needmore=set()
 @lru_cache(None)
 def rect(r,c):return sum(1<<k for k,(i,j)in enumerate(E)if r>>i&c>>j&1)
 @lru_cache(None)
 def twin(D,r):
  ret=0
  for z in rr(D):
   if not(z&~r):ret|=rect(z,raysupport(z))
  return ret
 for pr,V in sorted(fam):
  assert len(set(pr))==len(pr)
  if pr not in F:
   extra=h/('polar_r2_3line_extra_'+'_'.join(map(str,K))+'.json');b=dict((tuple(p),v)for p,v in json.loads(extra.read_text())) if extra.exists()else {}
   if pr not in b:needmore.add(pr);continue
   z=b[pr]
  else:
   I=F.index(pr)
   if I not in od:needmore.add(pr);continue
   z=od[I]
  assert all(max(sum(t>>j&1 for t in pr)for j in K)<=2 for _ in [0])
  if not z.get('possible'):cache['failed_shape']+=1;continue
  for f0,fs in z['face_tuples']:
   oo=0
   for p,(r,c)in zip(pr,fs):
    if p not in V:
     oo|=rect(r,c)
    else:
     D=tuple(j for j in K if not(p>>j&1))
     if dim(D,r)==dim((),r):break
     oo|=twin(D,r)
   else:
    g[len(pr)].append(oo);cache['possible_f']+=1;continue
   cache['no_nonbal']+=1
 fn=h/('polar_r2_3line_four_'+'_'.join(map(str,K))+'.json')
 print('target',K,'colored base forms',len(fam),'shape/face outcomes',dict(cache),'missing new uncolored geometries',len(needmore),list(needmore),flush=True)
 res=[]
 rr0=[];cc=[]
 for i,mask in enumerate(H):
  ix=bits(mask);rr0+=[i]*len(ix);cc+=ix
 M=csr_matrix((np.ones(len(rr0),dtype=np.int8),(rr0,cc)),shape=(len(H),m))
 for s,ww in sorted(g.items()):
  if not ww:continue
  W=maxim(ww);N=[[i for i in range(m)if not(w>>i&1)]for w in W];q=9-s;pend=set(range(len(W)));weights=[];weak=[]
  print('K',K,'scalar slots',s,'maximal joint support relaxations',len(W),'underlying faces',len(ww),'exterior budget',q,'min outside cells',min(map(len,N)),flush=True)
  while pend:
   a=min(pend);ix=N[a];lp=linprog(-np.ones(len(ix)),A_ub=M[:,ix],b_ub=np.ones(len(H)),bounds=(0,None),method='highs');assert lp.success
   w=np.zeros(m,dtype=np.int64);w[ix]=np.rint(lp.x*10**7).astype(np.int64);c=int((M@w).max());dem=int(w[ix].sum());good={j for j in pend if int(w[N[j]].sum())>q*c};
   if a not in good:weak.append((a,round(-lp.fun,7)));pend.remove(a)
   if good:weights.append([[i,int(v)]for i,v in enumerate(w)if v]);pend-=good
   print('case',a,'cert',dem,q,c,'new',len(good),'remain',len(pend),flush=True)
  res.append({'s':s,'wm':list(map(str,W)),'weak':weak,'weights':weights})
 fn.write_text(json.dumps({'K':K,'E':E,'unread':sorted(needmore),'res':res},separators=(',',':'))+'\n')
 print('RESULT',K,'missing shapes',len(needmore),'remaining',[len(q['weak'])for q in res],flush=True)
if __name__=='__main__':
 if '--count'in sys.argv:count()
 else:
  sh,mod=map(int,sys.argv[1:3])
  for i,(K,_)in enumerate(reps(4)):
   if i%mod==sh:run(K)
