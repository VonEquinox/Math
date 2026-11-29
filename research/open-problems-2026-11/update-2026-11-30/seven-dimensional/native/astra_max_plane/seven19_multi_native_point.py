"""Batch conditional original-point duals. A cache of prices and admissible ≥24-hit columns is used only for discovery. Every claimed terminal is separately checked against *all* true real original hyperplanes with the no-symmetry 3+4 native replayer. Handles arbitrary octagon true graph, any number of known rows, and 0/1 nonnegative original demands."""
from pathlib import Path
import sys,os,json,subprocess,numpy as np
from scipy.optimize import linprog
from seven19_full_axis_micro import high,low
from seven19_seed_price_replay import oracle,E,CUT
from seven19_layers import signatures
P=Path(__file__).resolve().parent;U=(1<<64)-1
def go(root,folder,cap=75):
 root=Path(root);out=Path(folder);out.mkdir(exist_ok=True,parents=True);ln=(root/'input').read_text().splitlines();g,L,n,na,*_=map(int,ln[0].split());p=g.bit_count();k=19-p-L;rr=[int(b[0])+(int(b[1])<<64)for l in ln[2:2+n]for b in[l.split()]];A=np.fromfile(root/'x.key','<i4').reshape(-1,k);jobs=np.arange(len(A)) if os.environ.get('EULER_ALL_3D') else np.fromfile(root/'x.keep','<i4');gs=[v for j,v in enumerate(E)if g>>j&1];cuts=[CUT[e]for e in gs];px=sorted(high(24)-set(CUT.values()));lo=np.array([h&U for h in px],dtype='u8');hi=np.array([h>>64 for h in px],dtype='u8');V=np.unpackbits(np.column_stack([lo,hi]).copy().view('u1'),axis=1,bitorder='little')[:,1:];assert V.shape==(len(px),127);group=[np.array([s-1 for s in range(1,128)if min(s.bit_count(),8-s.bit_count())==i])for i in range(1,5)];shape=low(24);rows=sorted({a for am in signatures().values()for a in am});cache=[];T=out/'pricing-oracle'; 
 if not T.exists():subprocess.run(['c++','-O2','-std=c++17','-march=native',P/'seven19_seed_pricing_oracle.cpp','-o',T],check=True)
 Dall=np.fromfile(root/'x.need','i1').reshape(-1,127);ID=np.arange(127); 
 for j0,i in enumerate(jobs):
  i=int(i);dest=out/f'{g}-{i}.json';H=[rr[z]for z in A[i]];D=Dall[i].astype('i4');B=cuts+H;F=oracle(B,gs);valid=np.ones(len(px),dtype=bool)
  if dest.exists():
   o=json.loads(dest.read_text());y=o.get('y')
   if y:cache.append(np.array(y,dtype='i4'))
   continue
  for q in F:valid &= ((lo&np.uint64(q&U))|(hi&np.uint64(q>>64)))!=0
  X=V[valid].astype('i4');ok=False
  def save(y,how):
   dest.write_text(json.dumps(dict(g=g,K=k,i=i,H=list(map(str,H)),y=y.tolist()),separators=(',',':')));print(i,how,'earned',int(D@y),flush=True);cache.append(y)
  for y in cache:
   capY=int(np.max(X@y));per=[np.r_[0,np.cumsum(sorted(y[a],reverse=True),dtype='i8')]for a in group];cop=int(np.max(sum(per[b][shape[:,b]]for b in range(4))));
   if L*max(capY,cop)<int(D@y):save(y,'cached small capacity');ok=True;break
  if ok:continue
  inp=out/'current.in';(out/'at').write_text(str(i))
  with inp.open('w')as f:
   print(127,1,len(F),len(rows),file=f);print(*ID,file=f);print(*range(8),file=f)
   for q in F:print(q&U,q>>64,file=f)
   for row in rows:print(*row,file=f)
  weights=X@D;ids=np.argsort(-weights,kind='stable')[:400];active=X[ids];native=[];best=None 
  for it in range(int(cap)):
   r=linprog(np.r_[-D,L],np.c_[active,-np.ones(len(active))],np.zeros(len(active)),A_eq=[np.r_[np.ones(127),0]],b_eq=[1],bounds=(0,None),method='highs');assert r.success
   if r.fun>=-1e-8:print(i,'OPEN finite genuine subsystem fractional',len(active),flush=True);break
   y=np.maximum(0,np.rint(r.x[:127]*200000)).astype('i4');goal=int(D@y);q=X@y
   if max(q)*L>=goal:
    b=np.flatnonzero(q*L>=goal);bt=b[np.argsort(-q[b],kind='stable')[:45]];active=np.vstack([active,X[bt]]);continue
   yy=out/'current.y';ym=out/'current.r';yy.write_text(' '.join(map(str,[L,goal,64,*y]))+'\n');subprocess.run([T,inp,yy,ym],stderr=subprocess.DEVNULL,check=True);rs=[tuple(map(int,l.split()))for l in ym.read_text().splitlines()]
   if not rs:save(y,'all-type exact');ok=True;break
   new=[tuple((a+(b<<64))>>j&1 for j in range(1,128))for v,a,b in rs];active=np.vstack([active,new])
  else:print(i,'discovery budget',flush=True)
 print('aggregate',len(list(out.glob(f'{g}-*.json'))),'covered',len(jobs),'true4D cores',flush=True)
if __name__=='__main__':go(*sys.argv[1:])
