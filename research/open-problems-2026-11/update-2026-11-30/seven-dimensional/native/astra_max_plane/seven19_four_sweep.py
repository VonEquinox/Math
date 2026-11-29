"""Graph flag native sweep for four-cut strata. Grade-1..4 actual-cut capacities and the six-dimensional no-triangle/simplicity restrictions are enforced on the same columns. Heuristic limits return OPEN explicitly."""
from pathlib import Path
import sys,os,subprocess,tempfile,numpy as np
from itertools import permutations,combinations,product
from functools import cache
from seven19_layers import signatures
from seven19_graph_transfer import forbidden_fold
from seven_pack_sat import charges
F=list(combinations(range(8),2));X=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)],dtype=np.int16);ly=np.array([min(i.bit_count(),8-i.bit_count())-1 for i in range(1,128)])
def sweep(g,tbl,pr,od,seccap,section=None):
 H=signatures();I=[tuple(map(int,l.split()[:4]))for l in Path(tbl).read_text().splitlines()];E=[F[j]for j in range(28)if g>>j&1];assert len(E)==4;stamps=forbidden_fold(g);stmat=np.array([[(t>>s)&1 for t in stamps]for s in range(1,128)],dtype=np.int16);R=7-sum((X[:,i]+X[:,j]==1).astype(int)for i,j in E);tbls=[];F6=list(combinations(range(7),2));FF3=[tuple(F6.index(z)for z in combinations(y,2))for y in combinations(range(7),3)]
 for n in range(1,5):
  for edges in combinations(E,n):
   B=[{i}for i in range(8)]
   for i,j in edges:
    a=next(b for b in B if i in b);b=next(b for b in B if j in b);assert a is not b;B.remove(a);B.remove(b);B.append(a|b)
   M=np.array([[i in b for b in B]for i in range(8)],dtype=np.int16);old=[tuple(sorted((next(q for q,b in enumerate(B)if i in b),next(q for q,b in enumerate(B)if j in b)))) for i,j in E if (i,j)not in edges];assert all(a!=b for a,b in old)
   v=8-n;V=np.array([[(s>>i)&1 for i in range(v)] for s in range(1,1<<(v-1))],dtype=np.int16);target6=[];ubs=[]
   if n==1:
    fixed={F6.index(s)for s in old};dups=[(j,)for j in range(21) if j not in fixed]
    for s in dups+FF3:
     rr=[j for j in s if j not in fixed];target6.append(rr);ubs.append(1 if len(s)==1 else 2-len(set(s)&fixed))
   tbls.append((M,V,target6,ubs,n))
 target=np.array([3]*4+[4]*6+[6]*4+[5]);caps=[u for M,_,FQ,uu,q in tbls if q==1 for u in uu]
 @cache
 def each(i):
  B=[]
  for d,*a in H[I[i]]:B.extend((d,*v)for v in set(permutations(a)))
  Z=np.array(B,dtype=np.int16);H0=(X@Z[:,1:].T==Z[:,0]).T.astype(np.int16);ok=np.all(H0@stmat>0,axis=1);Z=Z[ok];H0=H0[ok];sz=len(Z);G=[];Q=[]
  for M,N,Qs,uu,n in tbls:
   z=Z[:,1:]@M;ds=Z[:,:1];s=np.sort(z,axis=1);G.append(np.all(s[:,:-2]==0,axis=1)&np.all(s[:,-2:]==ds,axis=1))
   if n==2:ok0=np.any(N@z.T==Z[:,0],axis=0);G[-1]=G[-1].astype(np.int16);G[-1][~ok0]=-2048
   if n==1:
    # Every cut extension allowed; the six-cube simple triangle-free graph must allow completing them simultaneously.
    N0=N@z.T==Z[:,0];P=[]
    for a,b in F6:
     zero=N[:,a]==N[:,b];P.append(~np.any(N0[zero],axis=0))
    P=np.stack(P,axis=1)
    for js in Qs:Q.append(P[:,js].any(axis=1))
  G=np.stack(G,axis=1);Q=np.stack(Q,axis=1);C=np.array([charges(tuple(row),E)for row in Z],dtype=np.int8);ok=(np.all(G>=0,axis=1)&np.all(C<2,axis=1)&np.all(Q[:,np.array(caps)==0]==0,axis=1));return Z[ok],H0[ok],G[ok].astype(np.int8),Q[ok].astype(np.int8),(C[ok]>0).astype(np.int8)
 od=Path(od);od.mkdir(exist_ok=True,parents=True);D0=Path(pr).read_text().splitlines();sheet_lim=int(os.environ.get('C4_GRAPH_CAP','60000000'));lo,hi=(0,len(D0))if not section else section
 rng=np.random.default_rng(4765)
 def case(k):
  fn=od/f'pr{k:04d}.out'
  if fn.exists():return
  a,b=D0[k].split('|');ex=np.array(list(map(int,a.split())));pr0=[tuple(map(int,el.split(':')))for el in b.split()];data=[each(i)for i,n in pr0]
  if any(len(v[0])==0 for v in data):fn.write_text('NO no candidate geometry\n');return
  V,A,G,Q,C=map(np.concatenate,zip(*data));q=np.array([n for i,n in pr0]);T=np.concatenate([np.full(len(v[0]),t)for t,v in enumerate(data)]);U=q[T].copy();U[np.any(G[:,:4],axis=1)]=1
  # True one-folding realizations cannot repeat on a fixed residual cut, by simplicity. It is safe also for nonmax original traces carrying the same e.
  w=np.c_[A,-A,G,-Q,-C].T.astype(np.int16);D=np.r_[R,-R-ex[ly],target,-np.array(caps),[-2]*4];perm=np.array(list(product(range(3),repeat=4)),dtype=np.int16);aa=perm@G[:,:4].T;dd=perm@target[:4];# few inexpensive combined-grade directions
  W=np.vstack([w,aa]);RR=np.r_[D,dd];grp=[T==i for i in range(len(q))]
  for it in range(3):
   on=U>0
   if any(not np.any(on&v)for v in grp):fn.write_text('NO no group\n');return
   mt=np.stack([W[:,on&v].max(axis=1)for v in grp],axis=1);bud=mt@q-RR
   if min(bud)<0:fn.write_text('NO joint support capacity\n');return
   for mx,row,c in zip(mt,W,bud):
    fee=mx[T]-row;U=np.minimum(U,np.where(fee>0,c//np.maximum(1,fee),15))
   if np.array_equal(on,U>0):break
  ix=np.flatnonzero(U);mini=w[:,ix].min(axis=1);w-=mini[:,None];D-=15*mini;on=D>0;w=w[on];D=D[on];Z=np.packbits(np.c_[A,np.zeros(len(A),dtype=np.int8)],axis=1,bitorder='little').view('<u8')
  with tempfile.TemporaryDirectory(dir='/tmp')as td:
   dest=Path(td)/'case'
   with dest.open('w')as fp:
    print(g,15,len(ix),len(w),len(q),file=fp);print(*(map(int,os.environ['C4_MARK_ORDER'])if os.environ.get('C4_MARK_ORDER')else range(8)),file=fp);print(*R,file=fp);print(*D,file=fp);print(*q,file=fp)
    for j in ix:print(j,U[j],T[j],*V[j],*Z[j],*w[:,j],file=fp)
   s=subprocess.run([os.environ.get('SEVEN4_EXE','/tmp/s19twin'),dest,'5000000',str(seccap)],capture_output=True,text=True,check=True).stdout
   if 'YES'in s:
    ids=list(map(int,next(l for l in s.splitlines()if l.startswith('YES ')).split()[1:]));assert min(A[ids].sum(axis=0)-R)>=0;import json
    (Path(__file__).parent/'certificate_examples/small7_k7_m19_four_g.json').write_text(json.dumps([(1,*(int(i in e)for i in range(8)))for e in E]+[tuple(map(int,V[j]))for j in ids])+'\n')
   fn.write_text(s)
  print(k,s.strip(),flush=True)
 for k in range(lo,hi):case(k)
if __name__=='__main__':sweep(int(sys.argv[1]),*sys.argv[2:5],int(sys.argv[5]),tuple(map(int,sys.argv[6:8]))if len(sys.argv)>6 else None)
