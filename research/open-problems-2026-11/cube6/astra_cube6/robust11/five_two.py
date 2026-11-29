"""Five-dimensional 25-sheet, elevenfold target as used after contracting a doubled cut. Exact signed-target upper and explicit witnesses."""
from pathlib import Path
import sys,itertools,collections,numpy as np,inspect
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P.parent/'small'));import five_tight as m
src=inspect.getsource(m.cohorts).replace('def cohorts(e,K,M,stats):','def cohorts(tt,K,M,stats):');x=src.index(' tt=np.full');y=src.index(' top=int',x);src=src[:x]+src[y:];g=dict(m.__dict__);exec(src,g)
W={int(i):(12,3,2)[min(i.bit_count(),6-i.bit_count())-1]for i in range(1,32)}
def signed(mark,where='simple'):
 st=[p for p in m.gm if sorted(p[s]for s in mark)==sorted(mark)];B=sum(W[s]for s in mark)-7
 if B<0:return 'HARMONIC'
 A=[v for v in W if v not in mark];tot=0;stats=collections.Counter();seen=set()
 if B>=12 and where=='simple':return 'NONUNIT_NOT_CHECKED'
 def extensions(rem,i,q):
  if rem==0:yield tuple(q);return
  for j in range(i,len(A)):
   v=A[j]
   if W[v]>rem:continue
   if W[v]==12 and where=='no-single' or W[v]!=12 and not q and where=='one-positive-single':continue
   yield from extensions(rem-W[v],j,q+[v])
 for q in extensions(B,0,[]):
  if q in seen:continue
  seen.update(tuple(sorted(p[v]for v in q))for p in st);tot+=1
  tt=np.full(32,11,int);tt[0]=0
  for v in mark:tt[v]-=1
  for v in q:tt[v]+=1
  co=next(g['cohorts'](tt,11,25,stats),None)
  if co:
   cert=[[int(x)for x in m.b[j]]for j in co];assert len(cert)==25;raw={s:sum(sum((1-b[j])*(s>>j&1)for j in range(5))==1 for b in cert)for s in range(32)};assert all(raw[s]==tt[s]for s in range(32));print('TRUE 5D',mark,'excess',q,'columns',cert,flush=True);return ('SAT',tot,len(seen),dict(stats))
 return ('EXHAUSTED',tot,len(seen),dict(stats))
if __name__=='__main__':
 arg=sys.argv[1:]
 if arg and arg[0]=='double':mark=tuple(map(int,arg[1:]));print(mark,signed(mark,'full'),flush=True)
 else:
  allreq=itertools.chain(((v,)for v in W),itertools.combinations_with_replacement(W,2));seen=set()
  for q in allreq:
   if q in seen:continue
   seen.update(tuple(sorted(p[v]for v in q))for p in m.gm)
   print('mark',q,'price',sum(W[v]for v in q),'result',signed(q),flush=True)
