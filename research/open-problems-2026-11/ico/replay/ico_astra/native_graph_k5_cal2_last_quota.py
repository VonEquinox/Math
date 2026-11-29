from native_graph_k5_cal1_signed import *
from itertools import permutations
Z8=json.load((t/'cal2/remaining447.json').open());canon=set();J=[i for i in range(10)if not 447>>i&1];assert len(J)==2
for n,m,edges in Z8:
 assert (n,m)==(2,4)and all(i>=0 for i in edges);q=min(tuple(edges[i*4+j]for i in u for j in v)for u in permutations(range(2))for v in permutations(range(4)));canon.add(q)
assert len(canon)==1;g,=canon;Frows=[[g[4*i+j]for j in range(4)]for i in range(2)]+[[g[j],g[4+j]]for j in range(4)]+[J,[J[0]],[J[1]]]
def solve():
 allr=sum(1<<i for i in range(24)if i not in H);groups=[];cache={}
 for n0 in (447,1023^447):
  rays=raycone(1023^n0);allow=allr^sum(1<<i for j,i in enumerate(fixed)if not n0>>j&1);cache[n0]=(rays,rectangles(rays,allow))
 for u,fr in enumerate(Frows):
  rs,R0=cache[447 if u<6 else 1023^447];req=sum(1<<fixed[j]for j in fr);rc=[r for r in R0 if req&~r[0]==0];assert rc;groups.append(rc)
 nds=[1]*9;R=sum(groups,[]);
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
   (t/'cal2/full10LastQuota.json').write_text(json.dumps({'groupsFX':Frows,'counts':list(map(len,groups)),'w':witness,'limits':lim,'demand':dem},separators=(',',':')));print('LAST PASS',list(map(len,groups)),dem,'>',bc,'cost',step,flush=True);return True
  act=[(1<<j,v)for j,v in enumerate(sol.x[:n])if v>1e-8];cur=[]
  for (ms,d),(e,f)in pr.items():
   if(ms,d)in seen:continue
   v=sum(y for z,y in act if z&ms)
   if v<d-1e-7:cur.append((v/d,ms,d,e,f))
  if not cur:print('LAST OPEN',list(map(len,groups)),sol.fun,flush=True);return False
  for _,ms,d,e,f in sorted(cur)[:70]:mk(ms,d,(*C0[e],*C0[f]))

if __name__=='__main__':solve()
