"""Matrix-free simultaneous first-/two-fold positive quotas and all 127 real points. A finite 2-parameter arrangement supplies every row with positive quotient credit; zero-credit rows are priced by independent full real original enumeration. No presumed input row is rated solely from its four-layer signature. To run: atlas, destination, graph masks; optionally supply selected original responders as H in a JSON seed file in place of an integer graph mask."""
from pathlib import Path
from collections import defaultdict, deque
from itertools import combinations
import numpy as np,json,sys,subprocess,os
from scipy.optimize import linprog
from seven19_seed_price_replay import oracle,E,CUT
from seven19_direct_fold_conflict import reject
from seven19_twofold_sources import chart,CUBE
from seven19_full_axis_micro import high
from seven19_layers import signatures
from seven19_trigger_sources import gen
P=Path(__file__).resolve().parent;U=(1<<64)-1;_high_native={}
_warm=defaultdict(lambda:deque(maxlen=10))
def once(g,S,out,hpool,typ,extraF=(),weight_floor=0,virtual=False,matching=False,tri_cap=0,reuse=False,cycle=False,literal=(),extra4=(),activity=False,loss_top=0,quad_cap=0):
 gs=[v for i,v in enumerate(E)if g>>i&1];G0=gs;B=[CUT[e]for e in gs]+S
 if virtual:
  from seven19_virtual_folds import contexts
  gs=contexts(gs,S)
 why=reject(gs,B);out=Path(out);out.mkdir(exist_ok=True,parents=True)
 if why:(out/'direct').write_text(json.dumps(dict(g=g,H=list(map(str,S)),why=why),separators=(',',':')));print('PASS immediate genuine local conflict',g,why,flush=True);return True
 F=oracle(B,gs)|set(extraF);from seven19_harmonic_budget import mass,filter_rows,active,active_mass
 ac=active(B,19-len(B)) if activity else ()
 if ac:weight_floor=max(weight_floor,ac[0])
 special={}
 if cycle:
  from seven19_c6_tail import target
  special=target(G0,S)
 typ=filter_rows(typ,weight_floor);d0=[max(0,7-sum(h>>i&1 for h in B))for i in range(1,128)];L=19-len(B);eq={};six=[];pool=set();fkey={}
 for e in gs:
  di=CUBE^CUT[e];rep=[i for i in range(8)if i!=e[1]];cm={CUT[v]&di:v for v in combinations(rep,2)};old=[v for h in B if (v:=h&di)in cm];k=max(0,7-len(old))
  if k:six.append((di,set(cm),k))
  for h in old:
   f=cm[h];M,df,c=chart(e,f);q=max(0,special.get(df,7)-sum((z&df)in c for z in B))
   if q:
    eq[df]=(df,set(c),q);pool.update(M);fkey[df]=(e,f)
 if six and virtual:
  from seven19_grid_twofold_checker import maximal_sources,wedges
  for d,_,k in six:pool.update(maximal_sources(d))
  if g.bit_count()<8:pool.update(wedges())
 elif six:pool.update(gen(gs)[1]) # first-stage full-cut responders have to be credited even where no second-stage quota is positive
 sets=six+list(eq.values());M0=0;Vmatch=set()
 if tri_cap:
  from seven19_threefold_lift_grid import budget as tri_budget,arrangement,coordinates
  from seven19_grid_twofold_checker import maskclass
  def triorder(row):
   d,k=row;_,J=coordinates(d)
   return -k,len(set(j for i,j in J)),d
  for d,k in sorted(tri_budget(G0,B,extra4).items(),key=triorder)[:tri_cap]:
   sets.append((d,maskclass(d),k));pool.update(arrangement(d))
 if quad_cap:
  from seven19_fourfold_lift_grid import budget as quad_budget, sources
  from seven19_grid_twofold_checker import maskclass,blocks
  def qorder(t):
   d,k=t
   return (-k,-max(map(len,blocks(d))),d)
  for d,k in sorted(quad_budget(g,S).items(),key=qorder)[:quad_cap]:
   if k<max(1,19-len(B)-2):continue
   sets.append((d,maskclass(d),k));pool.update(sources(d))
 if matching:
  from seven19_responder_matching import exact
  M0,Vmatch=exact(G0,S,F,weight_floor)
  if M0>0:pool.update(Vmatch)
 from seven19_harmonic_budget import layer
 def pair(rows):
  return np.array([[v&U,v>>64]for v in rows],dtype='u8').reshape(-1,2)
 def count(H, mask):
  return np.bitwise_count(H[:,0]&np.uint64(mask&U))+np.bitwise_count(H[:,1]&np.uint64(mask>>64))
 global _high_native
 key=tuple(hpool) if len(hpool)<100 else id(hpool)
 if key not in _high_native:
  HV=sorted(hpool);HR=pair(HV);WM=sum(w*count(HR,M).astype('i4')for w,M in zip((60,10,4,3),layer))
  _high_native[key]=(hpool,HV,HR,WM)
 _,HV,HR,WM=_high_native[key]
 def allowed(A,mm):
  ok=mm>=weight_floor
  if ac:ok&=sum(w*count(A,m).astype('i4')for w,m in zip((60,10,4,3),ac[1]))>=ac[0]
  for f in F:
   ok&=((A[:,0]&np.uint64(f&U))|(A[:,1]&np.uint64(f>>64)))!=0
  return ok
 highp={HV[j]for j in np.flatnonzero(allowed(HR,WM)) if HV[j] not in literal}
 pool={v for v in pool if v not in literal and v not in CUT.values()and mass(v)>=weight_floor and all(v&f for f in F)and(not ac or active_mass(v,ac[1])>=ac[0])};hs=sorted(highp|pool)
 loss=[];pending_caps=[]
 if loss_top and hs:
  from seven19_saturated_folds import pending
  cand=[(d,k)for d,k in pending(g,S,L)if k<=3 and d.bit_count()>=3]
  pending_caps=cand
  if cand:
   sample=pair(hs[::max(1,len(hs)//350)])
   T=pair(d for d,k in cand)
   zeros=np.sum(((sample[:,0,None]&T[:,0])|(sample[:,1,None]&T[:,1]))==0,axis=0)
   rr=sorted(zip(cand,map(int,zeros)),key=lambda v:(-(L*v[1]-len(sample)*v[0][1]),v[0][1],v[0][0]))
   loss=[z for z,k in rr if k][:max(1,loss_top//3)]
 mpos=127+len(sets);lpos=mpos+bool(M0)
 def demand():return np.array(d0+[k for _,_,k in sets]+([M0]if M0 else [])+[-k for d,k in loss],'i4')
 D=demand()
 def feature(rows):
  H=pair(rows);X0=np.unpackbits(H.view('u1'),axis=1,bitorder='little')[:,1:]
  Z=np.column_stack([count(H,d)==(((d.bit_count()+1)//2))for d,m,k in sets])if sets else np.zeros((len(rows),0),'u1')
  X=[X0,Z]
  if M0:X.append(np.fromiter((h in Vmatch for h in rows),'u1',len(rows)))
  if loss:X.extend(-(count(H,d)==0).astype('i1')for d,k in loss)
  return np.column_stack(X)
 X=feature(hs);K=len(D);scores=X@D
 ids=np.argsort(-scores,kind='stable')[:450];active=X[ids];active_rows=[hs[j]for j in ids]
 z=Path(out);z.mkdir(exist_ok=True,parents=True);b=z.parent/('work-input-'+str(os.getpid()));exe=z.parent/('pricing-oracle-loss'if loss_top else'pricing-oracle-activity'if ac else'pricing-oracle-literal'if literal else'pricing-oracle')
 if not exe.is_file():subprocess.run(['c++','-std=c++17','-O2','-march=native',P/'seven19_seed_pricing_oracle.cpp','-o',exe],check=True)
 with b.open('w')as f:
  print(127,1,len(F),len(typ),file=f);print(*range(127),file=f);print(*range(8),file=f)
  for q in F:print(q&U,q>>64,file=f)
  for r in typ:print(*r,file=f)
 lf=z.parent/('literal-bans-'+str(os.getpid()))
 if literal or ac or loss_top:lf.write_text(''.join(f'{v&U} {v>>64}\n'for v in sorted(literal)))
 af=z.parent/('residual-active-mass-'+str(os.getpid()))
 if ac:af.write_text(f'{ac[0]}\n'+''.join(f'{v&U} {v>>64}\n'for v in ac[1]))
 print(g,len(S),'positive needs',len(sets),'loss capacities',len(loss),'responders',len(pool),'physical subset',len(hs),flush=True)
 warm_key=(g,len(S),virtual,matching,tri_cap,cycle,loss_top,quad_cap)
 def _native(y,goal):
  if loss:
   amin,am=ac if ac else(0,(0,0,0,0));lp=[(d,int(w))for (d,k),w in zip(loss,y[lpos:])if w]
   af.write_text(f'{amin}\n'+''.join(f'{v&U} {v>>64}\n'for v in am)+f'{len(lp)}\n'+''.join(f'{d&U} {d>>64} {w}\n'for d,w in lp))
  yp=z/'yp';yp.write_text(' '.join(map(str,[L,goal,64,*y[:127]]))+'\n');ym=z/'ym';subprocess.run([exe,b,yp,ym]+([lf]if literal or ac or loss else[])+([af]if ac or loss else[]),stderr=subprocess.DEVNULL,check=True)
  return [int(v[1])+(int(v[2])<<64)for l in ym.read_text().splitlines()for v in[l.split()]]
 def save(y,goal,comment):
  obj=dict(g=g,virtual=virtual,responder=[M0,int(y[mpos]) if M0 else 0],H=list(map(str,S)),L=L,goal=goal,y=y[:127].tolist(),quotas=[[str(df),k,int(w)]for (df,cm,k),w in zip(sets,y[127:])if w])
  if cycle:obj['marked_C6']=True
  if ac:obj['active_mass']=True
  if loss:obj['loss_caps']=[[str(d),k,int(w)]for (d,k),w in zip(loss,y[lpos:])if w]
  (z/'cert').write_text(json.dumps(obj,separators=(',',':')))
  if reuse:
   _warm[warm_key].append((tuple(obj['y']),{int(d):w for d,k,w in obj['quotas']},obj['responder'][1],{int(d):w for d,k,w in obj.get('loss_caps',[])}))
  print('PASS global complete fold plus original integer feasibility certificate',g,len(S),comment,flush=True)
 if reuse and _warm[warm_key]:
  U0=np.array([list(y0)+[q0.get(df,0)for df,_,_ in sets]+([p0]if M0 else [])+[l0.get(df,0)for df,k in loss]for y0,q0,p0,l0 in _warm[warm_key]],dtype='i4');gm=U0@D
  m=gm-L*(X@U0.T).max(axis=0,initial=0)
  for i in np.argsort(-m,kind='stable')[:3]:
   if m[i]<=0:break
   y=U0[i];V=_native(y,int(gm[i]))
   if not V:save(y,int(gm[i]),'reused price');return True
   active=np.vstack([active,feature(V)]);active_rows.extend(V)
 for it in range(165):
  a=linprog(np.r_[-D,L],np.c_[active,-np.ones(len(active))],np.zeros(len(active)),A_eq=[np.r_[np.ones(K),0]],b_eq=[1],bounds=(0,None),method='highs');assert a.success
  if a.fun>=-1e-9:
   if len(loss)<loss_top and active_rows and pending_caps:
    x=-a.ineqlin.marginals;assert len(x)==len(active_rows)
    ix=np.flatnonzero(x>1e-9);new=[q for q in pending_caps if q not in set(loss)]
    if len(ix) and new:
     Z=pair(active_rows[j]for j in ix);P0=pair(d for d,k in new)
     empty=((Z[:,0,None]&P0[:,0])|(Z[:,1,None]&P0[:,1]))==0
     vio=x[ix]@empty-np.array([k for d,k in new])
     chosen=[new[j]for j in np.argsort(-vio,kind='stable')[:min(2,loss_top-len(loss))]if vio[j]>1e-7]
     if chosen:
      loss.extend(chosen);D=demand();K=len(D);X=feature(hs);active=feature(active_rows)
      print(' exact loss inequalities added to reject current fractional candidate',g,len(S),len(chosen),float(max(vio)),flush=True)
      continue
   print('OPEN',g,len(S),'fractional gross',flush=True);return False
  y=np.maximum(0,np.rint(a.x[:K]*200000)).astype('i4');goal=int(D@y);vx=X@y;bads=np.flatnonzero(vx*L>=goal)
  if goal<=0:print('OPEN',g,len(S),'nonpositive rounded pricing target',flush=True);return False
  if len(bads):
   if not it%5:print(' opt',g,it,len(active),len(bads),round(a.fun,5),flush=True)
   ix=bads[np.argsort(-vx[bads],kind='stable')[:55]];active=np.vstack([active,X[ix]]);active_rows.extend(hs[j]for j in ix);continue
  V=_native(y,goal)
  if not V:
   save(y,goal,it);return True
  V0=feature(V);active=np.vstack([active,V0]);active_rows.extend(V)
 print('discovery unfinished',g,flush=True);return False
def go(out,*jobs):
 out=Path(out);out.mkdir(exist_ok=True,parents=True);H=high(24)-set(CUT.values());T=sorted({a for rr in signatures().values()for a in rr})
 for spec in jobs:
  if spec.isdigit():g=int(spec);S=[];tag=spec
  else:v=json.loads(Path(spec).read_text());g=v['g'];S=[int(h)for h in v['H']];tag=Path(spec).stem
  if not (out/tag/'cert').exists() and not (out/tag/'direct').exists():once(g,S,out/tag,H,T)
if __name__=='__main__':go(*sys.argv[1:])
