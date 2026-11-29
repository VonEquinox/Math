"""Distinguished-axis cuts beyond two common exceptions. Full original maximal rectangles, no support symmetry."""
from even_common_exception import *
from near_symmetric_support import E
from collections import Counter
from scipy.optimize import linprog
def allmax(side):
 P=[road,vc][side];S=load(False)
 if side:S=list(zip(*S))
 sm=[sum(1<<j for j,v in enumerate(row)if v!=O)for row in S];pool={(1<<len(S[0]))-1}
 for m in sm:pool|={v&m for v in pool}
 cs=np.array(sorted(pool),dtype=np.int64);r=np.zeros(len(cs),dtype=np.int64)
 for i,m in enumerate(sm):r|=np.where((cs&m)==cs,1<<i,0)
 keep=(r!=0)&(cs!=0);r=r[keep];cs=cs[keep];assert len(r)==1509714;gone=np.zeros(len(r),dtype=np.int64)
 for z,(i,j)in enumerate(P):gone|=np.where((r&(1<<i|1<<j))==0,1<<z,0)
 return ((cs,r,gone)if side else(r,cs,gone))
def cutLP(C,d):
 idx=set(map(int,np.argmax(C,axis=0)))
 for it in range(80):
  f=linprog(-d,A_ub=C[sorted(idx)],b_ub=np.ones(len(idx)),bounds=(0,None),method='highs')
  if not f.success:raise RuntimeError(f.message)
  w=f.x;ii=np.flatnonzero(w>1e-10);score=C[:,ii]@w[ii];bound=score.max();rat=-f.fun/bound
  # certified positive separation is enough; don't optimize away wall time
  if rat>11.12 or bound<=1.0000001:return w,rat
  over=np.flatnonzero(score>1.00000001);idx.update(map(int,over[np.argsort(score[over])[-min(30,len(over)):]]))
 return w,rat
def go(side,k):
 P=[road,vc][side];p=perm_axes(P,side);rep=all_masks(P,side);cases=[v for v,m in enumerate(rep)if m==v and v.bit_count()==k];R,C,Gone=allmax(side);idx={e:x for x,e in enumerate(E)};spec=[[(0,2)],[(1,6)],[(0,4),(1,6)],[(0,4),(24,12)],[(0,1),(24,2)],[(0,3),(8,10)],[(0,4),(25,6)],[(1,4),(27,6)]];Q={tuple(sorted((g[i],g[32+j])for i,j in v))for v in spec for g in G};rows={i:h for h,pair in enumerate(P)for i in pair};out=[];open0=[]
 for sid,T in enumerate(cases):
  tp={P[z][0] for z in range(len(P))if T>>z&1};gg=[g for g in G if {rows[g[32*side+i]]for i in tp}=={rows[i]for i in tp}];ok=(Gone&~T)==0;r,c=R[ok],C[ok];pool=set(Q);gr=[]
  while pool:
   a=min(pool);o={tuple(sorted((g[i],g[32+j])for i,j in a))for g in gg};pool-=o;gr.append(o)
  d=np.array([sum(map(len,o))for o in gr],dtype=np.int64);Z=np.zeros((len(r),len(gr)),dtype=np.uint8);H={}
  def hh(i,j):
   if (i,j)not in H:H[i,j]=((r>>i)&(c>>j)&1).astype(bool)
   return H[i,j]
  for col,orb in enumerate(gr):
   for v in orb:
    h=hh(*v[0]);Z[:,col]+=(h|hh(*v[1]))if len(v)==2 else h
  w,rat=cutLP(Z,d)
  if rat<=11.000001:open0.append(T);print('open',side,k,sid,T,'ratio',rat,flush=True);continue
  for scale in (30,100,1000,10000,1000000):
   y=np.floor(w*scale+.5).astype(int);nz=np.flatnonzero(y)
   if not len(nz):continue
   z=int(np.max(Z[:,nz]@y[nz]));de=int(d@y)
   if de>11*z:break
  assert de>11*z;terms=[(min(gr[a]),int(y[a]))for a in nz];out.append(dict(side=side,axesmask=T,demand=de,maxload=z,terms=terms,maxcount=len(r)));print('excluded',side,k,sid,T,len(r),de,z,flush=True);(here/f'kex_{side}_{k}.json').write_text(json.dumps(out)+'\n')
 print('done',side,k,'exclusions',len(out),'/',len(cases),'open',open0,flush=True)
if __name__=='__main__':go(int(sys.argv[1]),int(sys.argv[2]))
