from pathlib import Path
# Enumerate every ordinary pair graph at fixed and near-fixed triple sheets, instead of fixing the original three ordinary pair excess atoms. Tests are constructive probes, not negative verdicts for the full continuum.
exec((Path(__file__).resolve().parent/'target_storage_marked.py').read_text().split('V=defaultdict(list);tot=0')[0])
from functools import lru_cache
shapes=defaultdict(set)
for _,name,pars,ids,pc,tr in J:
 if name.endswith('_0') and 0<=pc<=4:shapes[pars[2],pc,tr].add(tuple(pars[3:]))
# degree signatures of every labelled p with p(q)=0.
def vec(ds,M):
 out=[0]*M
 for e in ds:out[e]+=1
 return tuple(out)
pg=defaultdict(list)
for pc in range(5):
 for es in combinations_with_replacement(range(1,21),pc):
  de=tuple(sum(i in EE[e]for e in es)for i in I);pg[pc,de].append(vec(es,21))
acs=defaultdict(list)
for a in range(5):
 for z in combinations_with_replacement(I,a):acs[a].append(vec(z,7))
acs={a:np.array(t)for a,t in acs.items()}
def flows(n):
 s={(0,)*7}
 for k0 in range(n):
  qk=set()
  for a in s:
   for i in I:
    for j in I:
     if i==j:continue
     z=list(a);z[i]+=1;z[j]-=1;qk.add(tuple(z))
  s=qk
 return np.array(sorted(s))
F={i:flows(i)for i in range(5)}
@lru_cache(None)
def ok(b,c,e,u):
 W=np.array(u)[None,:]-F[c]
 return bool(np.any(np.all(W>=0,axis=1)&np.array(((W%2).sum(axis=1)<=b))))
g0=defaultdict(list);allseen=set();stats=Counter();rg=random.Random(817041);pcorig=tuple(pe)
for h in (6,7):
 for Pn in (0,1,2,3,4):
  targetT=35-2*h-2*Pn;dc=targetT-T;ls=shapes[h,Pn,targetT];tg={tuple(t)}
  # Keep true total and move at most a few units; all vector acceptance checks exact afterward.
  fl=[i for i,v in enumerate(t)for n in range(v)]
  if dc==0:
   for f0 in set(fl):
    for f1 in range(35):
     g=t.copy();g[f0]-=1;g[f1]+=1;tg.add(tuple(g))
  elif abs(dc)==2:
   tg=set()
   for i,j in (combinations(fl,2)if dc<0 else combinations_with_replacement(range(35),2)):
    g=t.copy();g[i]+=1 if dc>0 else -1;g[j]+=1 if dc>0 else -1;tg.add(tuple(g))
  else:
   tg=set()
   for j in range(1100):
    g=t.copy();a0=rg.choices(range(35),k=dc)if dc>0 else rg.sample(fl,-dc)
    for u in a0:g[u]+=1 if dc>0 else -1
    tg.add(tuple(g))
  for tb in sorted(tg,key=lambda v:sum(abs(a-b)for a,b in zip(t,v))):
   td=M@np.array(tb)
   templates=defaultdict(list)
   for sh in ls:
    a,b,c,d,e,y,z=sh;Cc=130-a-5*c-6*e-3*y-6*z
    if a>4 or c>4:continue
    templates[a,b,c,e,Cc].append(sh)
   for (a,b,c,e,Cc),Gsh in templates.items():
    ar=acs[a];bvec=td+np.array([13-h if i in q else 0 for i in I])+Cc
    res=(ar+bvec)%5;masks=(res.sum(axis=1)==2*Pn)&(res.max(axis=1)<=Pn)&(res[:,0]+res[:,1]<=Pn)
    for rid in np.nonzero(masks)[0]:
     ac=tuple(ar[rid]);degrees=tuple(res[rid]);uw=tuple((res[rid]-bvec-ar[rid])//5)
     if not ok(b,c,e,tuple(sorted(uw))):continue
     for px in pg[Pn,degrees]:
      dist=0.85*sum(abs(u-v)for u,v in zip(px,pcorig))+0.45*sum(abs(u-v)for u,v in zip(t,tb))
      for sh in Gsh:
       K1=(h,sh,ac,uw,tb,px)
       if K1 in allseen:continue
       allseen.add(K1);stats[h,Pn]+=1;pr=dist+rg.random()*3+0.08*(sh[0]+sh[1]+sh[2]+sh[4])+.05*sh[3];g0[h].append((pr,K1))
print('positive possibilities with every legal native ordinary pair multigraph and exact 32/41/221 margin',dict(stats),'total',len(allseen),flush=True)
V=g0


stats=Counter();seen=set();G=sorted(V[6]+V[7]);full=[]
for _,key in G:
 h,sh,ac,U,tb,px=key
 if key in seen:continue
 seen.add(key);a,b,c,d,e,y,z=sh;Htar=list(orig[:7])+[h if i==0 else 13+px[i]for i in range(21)]+[13+v for v in tb]+list(sh);bound=np.array([sh[i]for i in ind]);lb=np.zeros(462)
 for r in range(462):
  j=ind[r]
  if j==0:lb[r]=bound[r]=ac[special[r]]
  if j==1:bound[r]=min(b,max(0,U[special[r]]+c))
  if j==4:bound[r]=min(e,max(0,(U[special[r]]+c)//2))
  if j==2 and (U[uR[r]]<1-(c-1) or U[vR0[r]]>b+2*e+c-2+1):pass
 # Lazy measureable positive heuristic, no false impossibility claim. Bound only truly necessary capacity.
 per=1.5 if len(seen)<60 else .75;cost=np.array([(.02+rr.random()*.1)-(1 if occ[i] else 0)for i in range(462)]);op=milp(cost,integrality=np.ones(462),bounds=Bounds(lb,bound),constraints=LinearConstraint(cA,Htar,Htar),options={'threads':1,'time_limit':per,'mip_rel_gap':.1})
 stats[op.status]+=1
 if op.x is not None:
  pz=np.rint(op.x).astype(int);sol=[v for r,n in enumerate(pz)for v in [R[r]]*int(n)];assert len(sol)==32 and list(cA@pz)==Htar and all(sum(z)==2 for z in sol);calc=lambda s:sum(sum(z[i]for i in I if s>>i&1)==1 for z in sol);assert all(calc(s)==0 if s in(0,127)else calc(s)==h if s in(3,124)else calc(s)>=13 for s in range(128));(p/'construct-broadermark-true.rows').write_text('TRUE 13 32 native k=13 mark=3 h='+str(h)+'\n'+''.join(' '.join(map(str,v))+'\n'for v in sol));print('VERIFIED height',h,'at',len(seen),flush=True);break
 if len(seen)%25==0:print('selected-mip-probe',len(seen),stats,'positive-only',flush=True)
 if len(seen)>=1500:break

