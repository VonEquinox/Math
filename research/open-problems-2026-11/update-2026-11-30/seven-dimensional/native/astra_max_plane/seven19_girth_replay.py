"""Cold exact proof for selected high-girth candidate graphs. Requirements: numpy, scipy.sparse (not LP-solving), C++. Only pre-existing substantive 6D lemma: every 18-sheet 7-cover has triangle-free maximal true-cut graph. The actual labels of six-dimensional solutions are not assumed."""
from pathlib import Path
import os
for k in ['SEVEN_WEAK_SIX','SEVEN_NO_FOLD','SEVEN_TRANSFER_G','SEVEN_TRIANGLE_ONLY']:os.environ[k]='1'
import numpy as np,json,gzip,sys,subprocess
from itertools import combinations
from scipy.sparse import vstack
from seven19_warm_bounds import load
P=Path(__file__).resolve().parent;cert=P/'certificate_examples'/os.environ.get('SEVEN_CERT_FOLDER','seven_19_girth');dt=np.dtype([('h','<u8',(2,)),('v','i1',(9,)),('cost','<i2'),('pad','u1')]);E=list(combinations(range(8),2))
def store(g,low,pf,wf,mode="simple",exception=None):
 cert.mkdir(exist_ok=True);L=np.loadtxt(low,dtype=np.int64).tolist();A=json.loads(Path(pf).read_text());W=json.loads(Path(wf).read_text());assert W['st']=='NO';v=dict(g=g,low=L,prices=A['weights'],post=W,mode=mode,girth=A.get('girth',False))
 if exception is not None:v['lowcase']=json.loads(Path(exception).read_text())
 with gzip.open(cert/f'g{g}.json.gz','wt')as f:json.dump(v,f,separators=(',',':'))
def main(w,selt):
 w=Path(w).resolve();w.mkdir(exist_ok=True,parents=True)
 def exe(f):
  out=w/f
  if not out.exists() or out.stat().st_mtime < (P/(f+'.cpp')).stat().st_mtime:subprocess.run(['c++','-O3','-std=c++17',P/(f+'.cpp'),'-o',out],check=True)
  return out
 cf=P/'seven_augmented_orbits.tsv';subprocess.run([exe('seven19_cramer_catalog'),cf],check=True);tab=w/'cols';catalog=exe('seven_priced_columns')
 if not tab.exists():
  with tab.open('wb')as h:subprocess.run([catalog,'write',cf,'1524'],stdout=h,check=True)
 cs=exe('seven19_price_server');low=exe('seven_low_singleton');proc=subprocess.Popen([cs,tab],stdin=-1,stdout=-1,text=True);C=np.memmap(tab,mode='r',dtype=dt)
 def cmd(q):proc.stdin.write(q+'\n');proc.stdin.flush();return np.fromstring(proc.stdout.readline(),dtype=np.int64,sep=' ')
 for fn in sorted(cert.glob('*.json.gz')):
  with gzip.open(fn,'rt')as f:J=json.load(f)
  g=J['g'];t=19-g.bit_count()
  if selt and g not in selt:continue
  lf=w/f'g{g}.low';np.savetxt(lf,np.array(J['low']),fmt='%d');z=subprocess.run([low,cf,'1524',str(g),lf],capture_output=True,text=True,check=True);tail=int(z.stderr.split()[-1]);assert z.stderr.split()[-2]=='left';raw=[tuple(map(int,l.split()))for l in z.stdout.splitlines()if l.strip()];assert len(raw)==tail
  ec=[e for j,e in enumerate(E)if g>>j&1];r=np.array([max(0,7-sum(((s>>i)^(s>>j))&1 for i,j in ec))for s in range(1,128)]);lb,n=cmd(f'G {g} 7 19')
  from seven19_graph_transfer import forbidden_fold
  fs=forbidden_fold(g)if J.get('girth') or raw else []
  if raw:
   LL=J.get('lowcase',[]);assert sorted(tuple(i['v'])for i in LL)==sorted(raw);native=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)]);idx0=np.flatnonzero(C['cost']==5040);assert len(idx0)==1688;VV=C[idx0]['v'];Cu=native@VV[:,1:].T==VV[:,0];masks=[sum(1<<s for s,x in enumerate(row,1)if x)for row in Cu.T];inds=np.array([i for i,m in enumerate(masks)if all(m&v for v in fs)]);X0=Cu[:,inds]
   for rec in LL:
    d,*a=rec['v'];h=native@a==d;mask=sum(1<<s for s,x in enumerate(h,1)if x)
    if 'fold'in rec:ff=int(rec['fold']);assert ff in fs and not mask&ff;continue
    d0=np.maximum(r-h,0);X=X0;bad=False
    for y in rec['y']:
     w=np.array(y,dtype=np.int64);assert min(w)>=0 and w.sum()<2**30;val=w@X;M=int(max(val));S=w@d0
     if S>(t-1)*M:bad=True;break
     X=X[:,val>=S-(t-2)*M]
    assert bad
  if J.get('girth'):n=int(cmd('F '+str(len(fs))+' '+' '.join(str(i) for v in fs for i in(v&((1<<64)-1),v>>64)))[0])
  for y in J['prices']:
   M,D,n=cmd('D 0 '+' '.join(map(str,y)));assert min(y)>=0 and D==int(r@np.array(y)) and n>0
  ii=cmd('I');assert ii[0]==len(ii)-1==n;idx=ii[1:];A=np.ascontiguousarray(C[idx]['h']).view(np.uint8).reshape(n,16);pf=w/f'g{g}.npz';np.savez_compressed(pf,v=C[idx]['v'],bits=A,weights=np.array(J['prices'],dtype=np.int64),remainder=t,req=r,complete=True)
  mode=J.get('mode','simple')
  os.environ.pop('SEVEN_NEW_QUOTIENT',None)
  if mode=='quotient':os.environ['SEVEN_NEW_QUOTIENT']='1'
  if mode in ('nonunit','quotient'):
   lim=w/'projected6'
   if not lim.exists():
    with lim.open('w')as fp:subprocess.run([exe('seven_projected_charge'),cf,P.parent/'astra_cube6/small/classes.txt'],stdout=fp,check=True)
   os.environ['SEVEN_CHARGE_PATH']=str(lim);os.environ.pop('SEVEN_WEAK_SIX',None)
   import seven19_warm_bounds as ww
   from seven_pack_sat import charges
   ww.charges=charges
  else:os.environ['SEVEN_WEAK_SIX']='1'
  G,t,N,U,F,b0,B,b1,orbits=load(pf);A=vstack([F,B],format='csr');b=np.r_[b0,b1];L=J['post'];assert G==g and list(N)==L['ids'];proven=False
  for sparse in L['proof']:
   y=np.zeros(len(b),dtype=np.int64);assert len({j for j,m in sparse})==len(sparse)
   for j,z in sparse:assert 0<=j<len(b)and z>=0;y[j]=z
   # Certificates generated with floating hints are checked by exact integer linear combinations and bounded slot knapsacks. Explicit bound protects int64.
   assert sum(map(int,y))*(t+1)<2**62;support=np.flatnonzero(y);v=-np.asarray(A[support].T@y[support]).ravel();hb=int(y@b);o=np.argsort(-v);take=o[np.cumsum(U[o])-U[o]<t];vals=np.repeat(v[take],U[take])[:t];pre=np.r_[0,np.cumsum(vals)]
   if len(vals)<t or hb+pre[t]<0:proven=True;break
   for l in range(1,t+1):U[(U>=l)&(hb+l*v+pre[t-l]<0)]=l-1
   for po in orbits:
    if len(po)>1:U[list(po)]=min(U[i]for i in po)
   if sum(U)<t or np.any((-A.minimum(0))@U < -b):proven=True;break
  assert proven,('bad terminal',g);print('verified',g,'cuts',19-t,'tail candidates 0, high remaining',n,'terminal slots',len(N),'integer prices',len(L['proof']),flush=True)
 proc.terminate()
if __name__=='__main__':
 if sys.argv[1]=='store':store(int(sys.argv[2]),*sys.argv[3:])
 else:main(sys.argv[1],set(map(int,sys.argv[2:])))
