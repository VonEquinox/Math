"""Independently check the required 407 fully excluded physical pair-resource profiles. Reconstruct the tangent and exterior conjugacy via actual facet inequalities and projective coordinates; verify every missing physical case against a primitive structural inequality or a stated price certificate. Numeric maximization uses connected partial subgraphs, not the C++ placement enumeration."""
from eight_triple_context_capacity import *
from functools import lru_cache
from math import prod
from itertools import product
import sys
def verify():
 V,F=build();faces=list(F);_,_,_,Z=run();H0=(h/'eight_physical_mirrors.dat').read_text().splitlines()[1:];M=[list(map(int,l.split()[2:]))for l in H0];H=[((1<<30)-1)^int(v)for l in H0 for v in l.split()[:2]];S=dot(V[0],V[0]);it=iter((h/'eight_all_external_poles.dat').read_text().splitlines());n,L=map(int,next(it).split());P=[];T=[];index={};G={tuple(range(30))};pool=list(G)
 while pool:
  m=pool.pop()
  for r in M:
   t=tuple(r[i]for i in m)
   if t not in G:G.add(t);pool.append(t)
 for idx in range(n):
  k,d,inf,c0,c1,*m=map(int,next(it).split());w=Z[k];assert (w[3]==O)==inf;caps=[0,0]
  for p,v in enumerate(V):
   direction=tuple(sub(a,b)for a,b in zip(v,w[:3])) if not inf else w[:3];a={sign(dot(direction,y[0]))for f,y in F.items()if p in f};assert a!={0}
   if a<={0,-1}:caps[0]|=1<<p
   if a<={0,1}:caps[1]|=1<<p
  assert caps==[c0,c1];E=tuple((i,j)for i,j in enumerate(m)if i<j);assert len(E)==d;index[E]=idx;T.append(E);P.append((k,d,caps,m))
 PP=[[index[tuple(sorted(tuple(sorted((p[a],p[b])))for a,b in t))]for t in T]for p in G];cfg=[];cids=set();tab=[[-1]*n for _ in range(n)]
 for cnum in range(L):
  a,b,pol,sq,nn=map(int,next(it).split());orb={(p[a],p[b])for p in PP};assert not(cids&orb)and len(orb)==nn;cids|=orb
  for i,j in orb:tab[i][j]=cnum
  A,B=P[a],P[b];x,y=Z[A[0]],Z[B[0]];assert pol==(dot(x[:3],y[:3])==mul(S,mul(x[3],y[3])));sq0=set()
  for p in range(30):
   q,r=A[3][p],B[3][p]
   if q>=0 and r>=0:
    s=B[3][q];pos={p,q,r,s}
    if s>=0 and len(pos)==4 and A[3][r]==s:sq0.add(tuple(sorted(pos)))
  assert len(sq0)==sq and (not sq0 or pol);assert all(not(set(z)&set(w))for z,w in combinations(sq0,2));dead=any(sum(not(h0&c)for c in A[2]+B[2])>=2 for h0 in H);cfg.append((a,b,sq,dead))
 assert len(cids)==n**2 and L==684
 # Text export provides a one-valued verified representative ID for every ordered pair, reused in the cross-profile step.
 with(h/'eight_exterior_pair_orbit_index.dat').open('w')as f:
  for row in tab:print(*row,file=f)
 status={int(s[0]):set(map(int,s[2:]))for l in(h/'eight_external_pair_status.dat').open()if(s:=l.split())};needed={i for i,o in status.items()if not o};assert len(needed)==407;full='--all'in sys.argv;targets=set(status)if full else needed;profiles={};total=0
 for l in(h/'eight_external_source_profiles.dat').open():
  i,*v=map(int,l.split());profiles[i]=tuple(v)
 @lru_cache(None)
 def parts(cnum,j):
  a,b,_,_=cfg[cnum];pp=[P[a],P[b]];C=list(product(*(range(2)if j>>r&1 else[-1]for r in range(2))));W=[{p for p in range(30)if all(s<0 or pol[2][s]>>p&1 for s,pol in zip(c,pp))}for c in C];E=[[]for _ in C]
  for n,m in combinations(range(len(C)),2):
   dif=[g for g in range(2)if C[n][g]!=C[m][g]]
   if len(dif)==1:E[n].append((m,dif[0]));E[m].append((n,dif[0]))
  comp={};result=[]
  for mask in range(1<<len(C)):
   selected={k for k in range(len(C))if mask>>k&1};er=[0,0];eq=(j==3 and len(selected)==4)
   for x in selected:
    for y,g in E[x]:
     if y in selected and y>x:er[g]+=1
   cg=[]
   while selected:
    x=min(selected);part={x};todo=[x]
    while todo:
     v=todo.pop()
     for w,g in E[v]:
      if w in selected and w not in part:part.add(w);todo.append(w)
    selected-=part;k=tuple(sorted(part));cg.append(k)
    if k in comp:continue
    cand=[]
    for u in W[x]:
     d={x:u};todo=[x];ok=True
     while todo and ok:
      v=todo.pop()
      for w,g in E[v]:
       if w not in part:continue
       p=pp[g][3][d[v]]
       if p not in W[w]or w in d and d[w]!=p:ok=False;break
       if w not in d:d[w]=p;todo.append(w)
     if ok:assert len(set(d.values()))==len(k);cand.append(sum(1<<i for i in d.values()))
    comp[k]=tuple(cand)
   if all(comp[k]for k in cg):result.append((tuple(cg),*er,eq))
  return comp,result
 @lru_cache(None)
 def price(c,j,T,a,b,e,f,s):
  M,R=parts(c,j);Q={k:max((a-b)*(p&T).bit_count()+b*len(k)for p in u)for k,u in M.items()if u};return max(sum(Q[k]for k in sel)+e*ee+f*ff+s*ss for sel,ee,ff,ss in R)
 witnesses={}
 for l in(h/'eight_external_pair_prices.dat').open():
  i,c,*v=map(int,l.split())
  if i in targets:witnesses[i,c]=v
 for i in targets:
  v=profiles[i];h0=sum((1<<(j%4).bit_count())*u for j,u in enumerate(v[:4]));n0=sum((1<<(j%4).bit_count())*u for j,u in enumerate(v));o=[]
  for u in(1,2):
   k=v[u]+2*v[3];kk=k+v[4+u]+2*v[7];o.append(max(kk-n0+30,k-h0+10))
  o.append(max(0,v[3]+v[7]-n0+30,v[3]-h0+10))
  for c,(p,q,sq,dead)in enumerate(cfg):
   if c in status[i]:continue
   d=(P[p][1],P[q][1],sq)
   if dead or any(de<re for de,re in zip(d,o)):continue
   assert (i,c)in witnesses;T,a,b,t,e,f,s,lft,right=witnesses[i,c];rhs0=a*T.bit_count()+b*(30-T.bit_count())-20*t+sum(g*(lb if g>=0 else ub)for g,lb,ub in zip((e,f,s),o,d))
   cap0=sum(v[j]*price(c,j%4,T,a-t*(j>=4),b-t*(j>=4),e,f,s)for j in range(8)if v[j]);assert cap0==right<lft==rhs0;total+=1
 # Recompute all source requirements rather than trusting persisted profile membership.
 lev=dict(zip(profiles.values(),profiles));dead=set();ct=0
 for l,ar in zip((h/'eight_reduced_30.dat').open(),(h/'eight_external_source_profile_map.dat').open(),strict=True):
  a=l.split();i,z=int(a[0]),int(a[2]);N,ns=map(int,a[4:6]);C=list(map(int,a[6:]));gr=[];slot=z
  for x in a[3]:
   k=ord(x)-97
   if k>=2:
    rr=[c for c in C if c>>slot&1];ss=sum(c.bit_count()<=3 for c in rr)
    if max(len(rr)-N+30,ss-ns+10)>=3:
     gr.append((slot,slot+1))
     if k>=4:gr.append((slot+2,slot+3))
   slot+=k
  req=set()
  for (p,q),(s,t)in combinations(gr,2):
   v=[0]*8
   for c in C:
    if c>>q&1 or c>>t&1:continue
    v[(c>>p&1)+2*(c>>s&1)+4*(c.bit_count()>3)]+=1
   u=tuple(v);u0=tuple(v[j]for j in(0,2,1,3,4,6,5,7));req.add(lev[min(u,u0)])
  rid,np,*listp=map(int,ar.split());assert rid==i and len(req)==np and req==set(listp);ct+=bool(req)
  if req&needed:dead.add(i)
 assert ct==136103 and len(dead)==20116;print('PASS independent true exterior pair/real tangent allocation: every one of 684 geometric orbits rechecked,',total,'numeric joint-quota witnesses in all 407 fully refuted profiles; 136103 charts tested and 20116 strictly excluded. Weakly possible profiles are not factorizations.',flush=True)
 if full:assert total==134122;print('PASS every one of all 134,122 graded native price constraints across every pair/profile cell; available as full common-frame input.',flush=True)
if __name__=='__main__':verify()
