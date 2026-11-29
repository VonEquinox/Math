"""Direction-group integer weights for right-rank=7 tight defect 2, for an exact nonempty true set E of genuinely disturbed blocks. A source within direction g can violate only E\g and can supply no corresponding fixed row; a remaining nonparticipating direction or uncalibrated unrestricted category is pooled in the fully conservative E-dropped class."""
from native_graph_k5_cal1_signed import *
from itertools import combinations,product
from pathlib import Path
z=t/'cal2';CACH={};allr=sum(1<<i for i in range(24)if i not in H)
def rs(drop,oblig):
 if drop not in CACH:
  allow=allr^sum(1<<i for j,i in enumerate(fixed)if drop>>j&1);CACH[drop]=rectangles(raycone(drop),allow)
 req=sum(1<<fixed[j]for j in range(10)if oblig>>j&1);return[r for r in CACH[drop]if not req&~r[0]]
def getgroups(E,grp,counts):
 BB=[]
 for G,n in zip(grp,counts):
  T=[1<<j for j in range(10)if G>>j&1];d=E^G
  if n==2 and len(T)==1:BB.append((d,G,2))
  elif n==3 and len(T)==2:BB+=[(d,G,1),(d,T[0],1),(d,T[1],1)]
  else:BB.append((d,0,n))
 if counts[-1]:BB.append((E,0,counts[-1]))
 return BB
def solve(ii,E,grp,budget):
 BB=getgroups(E,grp,budget);groups=[rs(d,req)for d,req,n in BB];nds=[n for d,req,n in BB];R=sum(groups,[]);assert all(groups)and sum(nds)==9
 CM=bitmem(R);Hown=bitmem(hinge);zz=[];DEM=[];seen=set()
 def mk(ms,d,e):
  if d<=0 or(ms,d)in seen:return
  zz.append(ms);DEM.append((d,e));seen.add((ms,d))
 for i,e in enumerate(C0):mk(CM[i],1-Hown[i].bit_count(),e)
 for i in fixed:mk(sum(1<<k for k,(a,b)in enumerate(R)if a>>i&1),2,(-1,i))
 pr={};
 for e,f in P2:
  d=2-(Hown[e]|Hown[f]).bit_count()
  if d>0:pr[CM[e]|CM[f],d]=(e,f)
 n=len(R);L=len(nds);start=np.cumsum([0]+list(map(len,groups)))
 for step in range(20):
  I=[];J=[];D=[];n0=len(zz)
  for i,ms in enumerate(zz):
   m=ms
   while m:b=m&-m;m^=b;I.append(i);J.append(b.bit_length()-1);D.append(-1.)
  for u,g in enumerate(groups):
   for k in range(start[u],start[u+1]):I.append(n0+u);J.append(k);D.append(1.)
   I.append(n0+u);J.append(n);D.append(-float(nds[u]))
  pp=coo_matrix((D,(I,J)),shape=(n0+L,n+1)).tocsr();sol=linprog(np.r_[np.zeros(n),1.],A_ub=pp,b_ub=-np.array([d for d,e in DEM]+[0]*L),bounds=(0,None),method='highs');
  if not sol.success:
   assert sol.status==2 and 0 in zz;W=np.zeros(n0,dtype=int);W[zz.index(0)]=1
  else:W=np.rint(-sol.ineqlin.marginals[:n0]*10**6).astype(np.int64)
  load=[0]*n;dem=0;witness=[]
  for (d,e),w,ms in zip(DEM,W,zz):
   if w:
    w=int(w);assert w>=0;dem+=w*d;witness.append((w,d,e));m=ms
    while m:b=m&-m;m^=b;load[b.bit_length()-1]+=w
  lim=[max(load[a:b])for a,b in zip(start,start[1:])];bc=sum(a*b for a,b in zip(lim,nds))
  if dem>bc:
   (z/f'p{E.bit_count()}_{ii}.json').write_text(json.dumps({'E':E,'ii':ii,'grp':grp,'budget':budget,'stack':BB,'counts':list(map(len,groups)),'w':witness,'limits':lim,'demand':dem},separators=(',',':')));print('GENERAL PASS',ii,E,list(map(len,groups)),dem,'>',bc,'cost',step,flush=True);return True
  act=[(1<<j,v)for j,v in enumerate(sol.x[:n])if v>1e-8];cur=[]
  for (ms,d),(e,f)in pr.items():
   if(ms,d)in seen:continue
   v=sum(y for z,y in act if z&ms)
   if v<d-1e-7:cur.append((v/d,ms,d,e,f))
  if not cur:print('GENERAL OPEN',ii,E,list(map(len,groups)),sol.fun,flush=True);return False
  for _,ms,d,e,f in sorted(cur)[:70]:mk(ms,d,(*C0[e],*C0[f]))
if __name__=='__main__':
 L,sh,mo=map(int,sys.argv[1:]);qs=json.load((z/f'parts{L}.json').open())
 for i,(E,g,n)in enumerate(qs):
  if i%mo==sh and not(z/f'p{L}_{i}.json').exists():solve(i,E,g,n)
