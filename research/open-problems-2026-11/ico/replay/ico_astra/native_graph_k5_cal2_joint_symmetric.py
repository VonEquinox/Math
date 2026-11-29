"""Adaptive common component-capacity separator for whole physical direction-group atlas. We symmetrise the *certificate*, never the sought factorization. Actual calibrated source supports and integer occupancy caps are re-evaluated exactly after the LP proposes weights. Optional pair demands can be supplied by already-checked seed certificates. LP matrix is generated with exact rectangle support oracles, not replacing true geometry by a sampled basis."""
from native_graph_k5_cal2_support_atlas import *
from native_graph_k5_cal2_generalweights import getgroups
from collections import Counter
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
import numpy as np,sys
at=z/'shapeAtlas';dirs=z/'symbank';dirs.mkdir(exist_ok=True);perms=[(a,b,g)for a,b,g in gperm];gb=[[imagef(m,g)for m in range(1024)]for a,b,g in gperm];mset=[int(v)for v in sys.argv[1].split(',')];seed=int(sys.argv[2])if len(sys.argv)>2 else 0;mode=sys.argv[3]if len(sys.argv)>3 else 'all';cache={};idq={};types=[];spec=[];labs=[];orbits={};dp=[];termof={};ts=[];ds=[];hingeMR=hinge;HITS=lambda e,r:bool(r[0]>>e[0]&r[1]>>e[1]&1)
def canonical(t0):
 d,r=t0;return min((g[d],g[r])for g in gb)
def typ(u):
 q=canonical(u)
 if q not in idq:idq[q]=len(types);types.append(q)
 return idq[q]
old=set()
if mode=='remaining':
 for x in dirs.glob('*.json'):
  f=json.load(x.open());old.update(tuple(v)for v in f['covered'])
for L in mset:
 qs=json.load((z/f'parts{L}.json').open())
 for i,(E,g,budget)in enumerate(qs):
  if(L,i)in old:continue
  labs.append((L,i));st=getgroups(E,g,budget);q=Counter();
  for d,r,n in st:q[typ((d,r))]+=n
  spec.append(sorted(q.items()))
if not spec:print('already bank-covered');quit()
def addterm(e):
 if e in termof:return
 if len(e)==2 and e[0]>=0:
  i,j=e;wt=1-sum(HITS(e,r)for r in hingeMR);orb={(a[i],b[j])for a,b,g in perms}
 elif len(e)==2:
  i=e[1];wt=2;orb={(-1,a[i])for a,b,g in perms}
 else:
  i,j,k,l=e;wt=2-sum(HITS((i,j),r)or HITS((k,l),r)for r in hingeMR);orb=set()
  for a,b,g in perms:
   f,y=sorted([(a[i],b[j]),(a[k],b[l])]);orb.add((*f,*y))
 if wt<=0:return
 if any(r in termof for r in orb):return
 u=len(ts);ts.append(sorted(orb));ds.append(len(orb)*wt)
 for r in orb:termof[r]=u
for e in C0:addterm(e)
for u in fixed:addterm((-1,u))
if seed:
 occ=Counter()
 for f in list((t/'cal1').glob('*.weighted.json'))+list((t/'cal1').glob('*.bins.json'))+list(z.glob('p[2-9]_*.json')):
  for w,d,e in json.load(f.open())['w']:
   if len(e)!=4:continue
   i,j,k,l=e;orb=min(tuple(y for q in sorted([(a[i],b[j]),(a[k],b[l])])for y in q)for a,b,g in perms);occ[orb]+=1
 for e,v in occ.most_common(seed):addterm(e)
nt=len(ts);nc=len(types);ns=len(spec);print('bank dims terms, source types, budget types',nt,nc,ns,'groups',mset,flush=True);aa=[];Rall=[]
for d,r in types:
 if d not in cache:
  f=(at/f'{d}.txt').read_text().splitlines();cache[d]=np.array([list(map(int,l.split()))for l in f[2:]],dtype=np.int32)
 rr=cache[d];req=sum(1<<fixed[k]for k in range(10)if r>>k&1);rr=rr[(rr[:,0]&req)==req];assert len(rr);HGT=np.zeros((len(rr),nt),dtype=np.uint8);a,b=rr.T
 for i,orb in enumerate(ts):
  for e in orb:
   if len(e)==4:j,k,l,m=e;y=(a>>j&b>>k&1)|(a>>l&b>>m&1)
   elif e[0]<0:j=e[1];y=a>>j&1
   else:j,k=e;y=a>>j&b>>k&1
   HGT[:,i]+=y.astype(np.uint8)
 aa.append(np.unique(HGT,axis=0));Rall.append(len(rr))
# Generate exact integer templates and supply only necessary ones to the LP oracle.
print('source orbit counts',sum(Rall),'signatures after eliminating identical',sum(map(len,aa)),flush=True);active=[{0}for _ in types];I0=[];J0=[];D0=[]
for i,q in enumerate(spec):
 for k,n in q:I0.append(i);J0.append(nt+k);D0.append(n)
ata=np.array(ds);wid=nt+nc;seen={};RRES=None
for turn in range(75):
 I=I0.copy();J=J0.copy();D=D0.copy();b=[1.]*ns;off=ns
 for j,u in enumerate(active):
  for ix in sorted(u):
   a=aa[j][ix];kk=np.flatnonzero(a);I.extend([off]*(len(kk)+1));J.extend(kk.tolist()+[nt+j]);D.extend(a[kk].tolist()+[-1]);off+=1;b.append(0.)
 f=linprog(np.r_[-ata,np.zeros(nc)],A_ub=coo_matrix((D,(I,J)),shape=(off,wid)).tocsr(),b_ub=b,bounds=[(0,1)]*wid,method='highs');assert f.success;w=f.x[:nt];ks=f.x[nt:];views=[];added=0
 for j,m in enumerate(aa):
  h=m@w;v=float(h.max());views.append(v)
  cand=np.flatnonzero(h>ks[j]+1e-7)
  if len(cand):
   cand=cand[np.argsort(-h[cand])[:4]]
   for ix in cand:
    if int(ix)not in active[j]:active[j].add(int(ix));added+=1
 w0=np.maximum(0,np.rint(w*10**6)).astype(np.int64);req=int(ata@w0);caps=[int((m@w0).max())for m in aa];covered=[u for u,q in zip(labs,spec)if sum(n*caps[k]for k,n in q)<req]
 if req and len(covered)>len(seen):
  seen=set(covered);RRES={'mset':mset,'seed':seed,'turn':turn,'ts':[[int(w),orb]for w,orb in zip(w0,ts)if w],'types':types,'caps':caps,'target':req,'covered':covered};print('new exact coverage',turn,len(covered),'/',len(labs),'worst integer demand/gross',req,max(sum(n*caps[k]for k,n in q)for q in spec),'new constraints',added,flush=True)
 if not added or len(covered)==len(labs):break
 if turn%10==0:print('iteration',turn,added,'restricted LP',round(-f.fun,7),'source any covered',len(covered),flush=True)
if RRES:
 dest=dirs/('sym'+''.join(map(str,mset))+'_'+str(seed)+'_'+str(len(labs))+'.json');dest.write_text(json.dumps(RRES,separators=(',',':')));print('saved conserved common weight',len(seen),'of',len(labs),'in',dest.name,flush=True)
else:print('no strict common weight was generated (not feasibility).',flush=True)
