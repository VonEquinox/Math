"""Progressive true original-slot compatibility, width28 with M=9."""
from t10_rank3_m7_raw import *
from itertools import product
from collections import defaultdict
Q=json.loads((P/'t10_rank3_w28_m9_raw.json').read_text())
@lru_cache(None)
def ipart(n,u=1):
 if not n:return ((),)
 return tuple((i,*x)for i in range(u,n+1)for x in ipart(n-i,i))
def mask(s):return sum(1<<i for i in set(s))
def ok(R,D):return rk(R,ALL)>rk(R,D)
T=Counter();out=[]
for it,(w,E,X,Y,b,J,z,Z) in enumerate(Q):
 ag,pg,gr,P0=z;K=tuple(v for v in X if v not in J and v!=b);J=tuple(J);k=len(K)
 M=ALL^mask(Y);r={v:RALL^Z[v]for v in X};d={v:mask(e for e in Y if v in E[e])for v in X}
 Ypair=[];jc={};ax0=[];S0=[];sg0=[];D0=[];sz0=[]
 for u,g in enumerate(ag):
  x=RALL;y=M
  for s in g:x&=r[J[s]];y|=d[J[s]];jc[J[s]]=u
  t=len(g)+1;ax0.extend([u]*t);sg0.extend([0]+[1]*len(g));sz0.append(t)
  S0.extend([x,*(r[J[s]]for s in g)]);D0.append(y)
 for e in Y:
  if all(v in jc for v in E[e]):
   a=frozenset(jc[v]for v in E[e])
   if len(a)==2:Ypair.append((e,a))
 nt=len(ax0);h=len(sz0);pl=[next(i for i,g in enumerate(pg)if t in g)for t in range(k)]
 FD=[mask(e for i in g for e in Y if K[i] in E[e])for g in pg]
 for ps in ipart(10-nt):
  sz=sz0+list(ps);az=ax0+[h+i for i,t in enumerate(ps) for _ in range(t)]
  sg=sg0+[0]*(10-nt);R=S0+[RALL]*(10-nt)
  if any(a+b>5 for a,b in combinations(sz,2)):continue
  D=D0+[M]*len(ps);G=list(map(frozenset,P0))
  for i,g in enumerate(G):
   for a in g:D[a]|=FD[i]
  if any(not ok(R[i],D[az[i]])for i in range(10)):continue
  opts=[]
  for j,v in enumerate(K):
   p=pl[j];L=[]
   for s in combinations(range(10),3):
    g=frozenset(az[i]for i in s)
    if len(g)!=3 or sum(sz[a]for a in G[p]|g)>5:continue
    if all(ok(R[i]&r[v],D[az[i]]|FD[p])for i in s):
     sn=tuple(sorted((az[i],sg[i])for i in s))
     L.append((s,g,sn))
   opts.append(tuple(L))
  order=sorted(range(k),key=lambda i:len(opts[i]))
  if not opts[order[0]]:T[len(J),'no local short']+=1;continue
  def rec(t,R,D,G,T0,SN):
   if t==k:
    for s in T0:
     pools=[tuple(i for i in range(10)if az[i]==az[j] and sg[i]==sg[j])for j in s]
     if any(tuple(sorted(v)) not in T0 for v in product(*pools)):return
    T[len(J),'survive']+=1
    out.append((it,az,sg,T0,R,D))
    return
   j=order[t];p=pl[j];v=K[j]
   for s,g,sn in opts[j]:
    if s in T0 or (g in SN and SN[g]!=sn):continue
    v0=G[p]|g
    if sum(sz[a]for a in v0)>5 or any(len(v0&a)>=2 for i,a in enumerate(G)if i!=p):continue
    R1=R[:];D1=D[:];G1=G[:];G1[p]=v0
    dm=FD[p]|mask(e for e,a in Ypair if a<=v0)
    for a in v0:D1[a]|=dm
    for i in s:R1[i]&=r[v]
    T[len(J),'on-stage candidate']+=1
    if any(not ok(R1[i],D1[az[i]])for i in range(10)):continue
    rec(t+1,R1,D1,G1,[*T0,s],{**SN,g:sn})
  rec(0,R,D,G,[],{})
print('width28 M9 original simultaneous slot auditor',dict(T),'remain',len(out),flush=True)
(P/'t10_rank3_w28_m9_slots.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
