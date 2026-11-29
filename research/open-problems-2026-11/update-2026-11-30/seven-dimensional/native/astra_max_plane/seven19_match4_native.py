"""Native 127-row all-actual-columns replay for matching-orbit occupancy subcases. The leaf defaults to complete geometry, never assumes a symmetric cover."""
from pathlib import Path
from itertools import permutations,combinations
from functools import cache
from collections import defaultdict
import json,sys,numpy as np,subprocess,os,tempfile
from seven19_layers import signatures
from seven19_graph_transfer import forbidden_fold
from seven19_match4_orbits import E,C,W,X,R,pk
from seven_pack_sat import charges
F=list(combinations(range(8),2));g=sum(1<<F.index(e)for e in E);P=Path(__file__).parent;la=np.array([min(i.bit_count(),8-i.bit_count()) for i in range(1,128)])
def fit(Table,orb,opfile,out,cap,range_=(0,10000000)):
 H=signatures();I=[tuple(map(int,l.split()[:4]))for l in Path(Table).read_text().splitlines()];J=json.loads(Path(orb).read_text());O=J['options'];cases=[(int(z[0]),[tuple(map(int,p.split(':')))for p in z[1:]])for l in Path(opfile).read_text().splitlines()if(z:=l.split())];inter={i for k,l in cases for i,j,n in l};target=forbidden_fold(g);target=np.array([[(u>>i)&1 for u in target]for i in range(1,128)],dtype=np.int16);blk=[]
 for t in (1,2,3,4):
  for es in combinations(E,t):blk.append(([tuple([i for i in range(8)if not any(i in e for e in es)])]+list(es),t))
 def query(V): # one representative per graph orbit for aggregate, ordered features for the specified exact rows
  sizes=[];real=[];bad=np.zeros(len(V),dtype=bool)
  for t in (1,2,3,4):
   zz=[]
   for es in combinations(E,t):
    singles=[i for i in range(8)if not any(i in e for e in es)];mb=np.c_[V[:,np.array(singles,dtype=int)+1],np.stack([V[:,i+1]+V[:,j+1]for i,j in es],axis=1)];srt=np.sort(mb,axis=1);zz.append(np.all(srt[:,:-2]==0,axis=1)&np.all(srt[:,-2:]==V[:,:1],axis=1))
    if t<=2:
     sx=np.array([[v>>i&1 for i in range(8-t)]for v in range(1,1<<(8-t))],dtype=int);bad|=~np.any(sx@mb.T==V[:,0],axis=0)
   real+=zz;sizes.append(np.sum(zz,axis=0))
  return np.array(sizes).T,np.stack(real,axis=1),bad
 @cache
 def get(i):
  rows=[]
  for d,*a in H[I[i]]:rows.extend((d,*v)for v in set(permutations(a)))
  V=np.array(rows,dtype=np.int16);A=(X@V[:,1:].T==V[:,0]).T;# native forbidden common cells test
  # Merging empty rows + nonunit degree 2 was already included in the orbit table; game-independent forbidden folds can only delete more here.
  ok=np.all(A.astype(np.int16)@target>0,axis=1);A=A[ok];V=V[ok]
  if not len(V):return {}
  m,H0,bad=query(V);C6=np.array([charges(tuple(v),E)for v in V],dtype=np.int8);ok=~bad&(np.max(C6,axis=1)<2)
  V,A,m,H0,C6=V[ok],A[ok],m[ok],H0[ok],C6[ok];W=np.c_[A@C.T,m,-(C6>0).sum(axis=1)];keys={tuple(x):j for j,x in enumerate(O[str(i)])};which=np.array([keys[tuple(x)] for x in W]);return {j:(V[which==j],A[which==j],H0[which==j],C6[which==j])for j in range(len(keys))if np.any(which==j)}
 out=Path(out);out.mkdir(exist_ok=True,parents=True);threshold=np.array([3]*4+[4]*6+[6]*4+[5]);assert len(threshold)==15
 def run(bid,k,L):
  loc=out/f'{bid:05d}.log'
  if loc.exists():return
  vv=[];aa=[];hh=[];cc=[];T=[];q=[];rec=J['profiles'][k][0]
  for t,(i,j,n)in enumerate(L):
   d=get(i)
   if j not in d:loc.write_text('NO missing required native geometry orbit\n');return
   v,a,h,c=d[j];vv.append(v);aa.append(a);hh.append(h);cc.append(c);T.extend([t]*len(v));q.append(n)
  V=np.concatenate(vv);A=np.concatenate(aa).astype(np.int16);H1=np.concatenate(hh).astype(np.int16);C6=np.concatenate(cc);G=np.array(T);q=np.array(q);lows=R;ups=R+np.array(rec)[la-1];U=q[G];w=np.c_[A,-A,H1,-(C6>0).astype(np.int16)].T.astype(int);D=np.r_[lows,-ups,threshold,[-2]*4]
  for n in range(4):
   on=U>0;st=[G==i for i in range(len(q))]
   if any(not np.any(on&s)for s in st):loc.write_text('NO no required group\n');return
   vals=np.stack([w[:,on&s].max(axis=1)for s in st],axis=1);b=vals@q-D
   if min(b)<0:loc.write_text('NO per-occupancy capacity\n');return
   for row,rr,mt in zip(w,b,vals):
    fee=mt[G]-row;U=np.minimum(U,np.where(fee>0,rr//np.maximum(1,fee),15))
   if np.array_equal(on,U>0):break
  ix=np.flatnonzero(U);lo=w[:,ix].min(axis=1);w-=lo[:,None];D-=15*lo;alive=D>0;w,D=w[alive],D[alive];Z=np.packbits(np.c_[A,np.zeros(len(A),dtype=np.int16)],axis=1,bitorder='little').view('<u8')
  with tempfile.TemporaryDirectory(dir='/tmp')as td:
   dest=Path(td)/'in';
   with dest.open('w')as fd:
    print(g,15,len(ix),len(w),len(q),file=fd);print(*(map(int,os.environ['SEVEN_MATCH_ORDER'])if os.environ.get('SEVEN_MATCH_ORDER')else range(8)),file=fd);print(*R,file=fd);print(*D,file=fd);print(*q,file=fd)
    for h in ix:print(h,U[h],G[h],*V[h],*Z[h],*w[:,h],file=fd)
   st=subprocess.run([os.environ.get('SEVEN_MATCH_EXE','/tmp/s19paired7'),dest,'100000000',str(cap)],capture_output=True,text=True,check=True).stdout
   if 'YES'in st:
    ids=list(map(int,next(l for l in st.splitlines()if l.startswith('YES ')).split()[1:]));assert len(ids)==15 and min(A[ids].sum(axis=0)-R)>=0;full=[(1,*(int(i in e)for i in range(8)))for e in E]+[tuple(map(int,V[j]))for j in ids];print('VERIFIED ORIGINAL WITNESS',full,flush=True);(P/'certificate_examples/small7_k7_m19_match4.json').write_text(json.dumps(full)+'\n')
   loc.write_text(st)
  print(bid,k,loc.read_text().strip(),flush=True)
 for bid,(k,l)in enumerate(cases):
  if range_[0]<=bid<range_[1]:run(bid,k,l)
if __name__=='__main__':fit(*sys.argv[1:5],int(sys.argv[5]),tuple(map(int,sys.argv[6:8]))if len(sys.argv)>6 else (0,10000000))
