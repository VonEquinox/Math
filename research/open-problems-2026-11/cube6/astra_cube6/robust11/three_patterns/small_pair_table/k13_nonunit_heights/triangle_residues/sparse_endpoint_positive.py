"""Positive only. Many orbit LP vertices, rounded scale at most 118; a witness is saved only after multiplication on every one of 128 original inputs. Residual tolerances play no role in proof."""
from h5_dilate_endpoint import *
from fractions import Fraction
from math import lcm
import time,collections
start=time.monotonic();best=120
for nm,G in [groups[0],groups[3],groups[1],groups[2],groups[5]]:
 pool=set(R);roots=[];M=[];sz=[]
 while pool:
  v=min(pool);U=sorted({tuple(v[g[i]]for i in I)for g in G});pool-=set(U);roots.append(U);sz.append(len(U));M.append([sum(true(u,r)for r in U)for u in S])
 A0=np.array(M,dtype=int).T;A,ind=np.unique(A0,axis=0,return_index=True);B=np.array(D,dtype=int)[ind];n=A.shape[1];z=collections.Counter();rng=np.random.default_rng(17483);sz=np.array(sz);ty=[tuple(sorted([1-v for v in u[0]if v!=1],reverse=True))for u in roots];labs=list(sorted(set(ty)));tt=np.array([labs.index(t)for t in ty])
 for k in range(int(sys.argv[1])):
  c=rng.uniform(0,1,n)*sz
  if k%4!=0:c+=sz*rng.uniform(0,3+5*(k%4),7)[tt]
  if k%5==4:c+=np.array([5*(1 if min(r[0])<-1 and r[0].index(min(r[0])) in [2,5,6] else 0)for r in roots])
  w=so.linprog(c,A_eq=A,b_eq=B,bounds=(0,None),method='highs-ds',options={'threads':1});assert w.success
  for d in range(2,best):
   if d%2 or (nm in ('S2S3','C3xC2','diagS3') and d%12)or(nm=='S3'and d%6)or(nm=='swap'and d%4):continue
   x=np.rint(w.x*(d/2)).astype(int)
   if np.all(A@x==(d//2)*B):
    cert=[(r,int(v))for o,v in zip(roots,x)if v>0 for r in o];verify(cert,d);(p/f'h5-endpoint-scale{d}-{nm}-vertex.json').write_text(json.dumps({'scale':d,'rows':cert},separators=(',',':')));best=d;print('PASS true endpoint positive scale',d,'group',nm,'trial',k,'number of nonzero genuine native rows',len(cert),'sum',sum(v for r,v in cert),flush=True);break
  if k%1000==999:print('rational LP vertex search just heuristic',nm,k+1,'smallest certified',best,'seconds',time.monotonic()-start,flush=True)
