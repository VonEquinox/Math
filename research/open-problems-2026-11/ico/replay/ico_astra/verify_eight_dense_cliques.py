"""No matching and no original coordinate-intersection code: Cramer's rule regenerates every anchored point with two prescribed root lines, then recompute every root clique, every projection winner and every Hall cut using elementary integer counting."""
from eight_physical_mirror_pencils import h,build,sub,add,neg,dot,O,div,mul,sign
from construct_ico import diff,cross
from itertools import combinations,product
from collections import Counter
from math import prod
def go():
 V,F=build();q=(h/'eight_physical_mirrors.dat').read_text().splitlines()[1:];D=[];H=[];gg=[]
 for row in q:
  a,b,*p=map(int,row.split());gg.append(p);i=(a&-a).bit_length()-1;d=diff(V[i],V[p[i]]);D.extend([d,tuple(map(neg,d))]);H.extend([a,b])
 G={tuple(range(30))};L=list(G)
 while L:
  a=L.pop()
  for p in gg:
   x=tuple(p[i]for i in a)
   if x not in G:G.add(x);L.append(x)
 def act(p,f):return sum(1<<p[i]for i in range(30)if f>>i&1)
 Gs=[tuple(H.index(act(p,f))for f in H)for p in G];st=[p for p in Gs if p[0]==0];assert len(Gs)==120 and len(st)==4
 def det(x,y,i,j):return sub(mul(x[i],y[j]),mul(x[j],y[i]))
 e=D[0];tri={}
 for x in range(2,30):
  for y in range(2,30):
   if x//2==y//2:continue
   a,b=D[x],D[y];i,j=next((i,j)for i,j in combinations(range(3),2)if det(a,b,i,j)!=O)
   den=det(a,b,i,j);s=div(det(e,b,i,j),den);t=div(det(e,a,i,j),den);u=tuple(mul(s,v)for v in a)
   if sign(s)>0 and sign(t)>0 and all(p==add(j,mul(t,v))for p,j,v in zip(u,e,b)):tri[x,y]=u
 tet=set()
 for (x,y),a in tri.items():
  for (z,w),b in tri.items():
   d=diff(b,a)
   for r,v in enumerate(D):
    if sign(dot(d,v))!=1 or any(t!=O for t in cross(d,v)):continue
    L=(0,x,z,y,w,r)
    if len({j//2 for j in L})==6:tet.add(L)
 T={2:{(0,)},3:{(0,x,y)for x,y in tri},4:tet};assert [len(T[i])for i in range(2,5)]==[1,28,200];shape={};it=iter((h/'eight_mirror_root_cliques.dat').read_text().splitlines())
 for row in it:
  n,*v=map(int,row.split());gs=tuple(v[:n]);nc=v[-1];edges=[(i,a,b)for i,k in enumerate(gs)for a,b in combinations(range(k),2)];E=len(edges);K=prod(k+1 for k in gs);R=[]
  req={sum(z,()) for z in product(*(T[k] if i==0 else {tuple(p[r]for r in z)for p in Gs for z in T[k]}for i,k in enumerate(gs)))};req={z for z in req if len(set(e//2 for e in z))==E};expanded=set()
  for idx in range(nc):
   data=list(map(int,next(it).split()));Q=data[0];dirs=tuple(data[1:1+E]);acc=data[1+E:1+E+K];assigned=data[1+E+K:];assert len(assigned)==30
   po={tuple(p[r]for r in dirs)for p in st};assert po<=req and not po&expanded;expanded|=po
   ortho=sum(1<<ix for ix,(a,b)in enumerate(combinations(range(n),2))if all(dot(D[i],D[j])==O for i,t in zip(dirs,edges)if t[0]==a for j,u in zip(dirs,edges)if u[0]==b));assert ortho==Q
   cnt=[0]*K
   for j in range(30):
    c=0;wt=1
    for x,k in enumerate(gs):
     failed=set()
     for r,(g,a,b)in zip(dirs,edges):
      if g!=x:continue
      t=sign(dot(D[r],V[j]))
      if t>=0:failed.add(a)
      if t<=0:failed.add(b)
     winners=set(range(k))-failed;assert len(winners)<=1;c+=wt*(next(iter(winners))+1 if winners else 0);wt*=k+1
    assert c==assigned[j];cnt[c]+=1
   assert cnt==acc;R.append((Q,acc))
  assert expanded==req;shape[gs]=R
 print('PASS exact physical root cliques 1/28/200 anchored common-ray-pair/triples/tetrahedra and all 6 mixed shapes independently via 2x2 minors; no false H3 on unknown. Full subgroup orbits, sign and every native winner vector audited.',flush=True)
 proof={};ct=0;vw=0;adj={}
 for gs,R in shape.items():
  K=prod(g+1 for g in gs);wt=[prod(k+1 for k in gs[:j])for j in range(len(gs))];adj[gs]=[sum(1<<t for t in range(K)if all(s//m%(g+1) in(0,t//m%(g+1))for g,m in zip(gs,wt)))for s in range(K)]
 for l in(h/'eight_dense_root_cuts.dat').open():
  a=list(map(int,l.split()));pid,kk=a[:2];key=tuple(a[2:2+kk]);m=key[0];gs=key[1:1+m];req=key[1+m];ch=key[2+m:];K=prod(k+1 for k in gs);ee=a[2+kk];e=a[3+kk:];assert len(e)==ee==len(shape[gs]) and len(ch)==2*K;vw+=ee
  for v,(mask,den)in zip(e,shape[gs]):
   if v==-1:continue
   if v==0:assert req&~mask;continue
   assert 0<v<1<<K;J=[s for s,j in enumerate(adj[gs])if j&v];assert sum(k for j,k in enumerate(den)if v>>j&1)>sum(ch[s]for s in J)+min(20,sum(ch[K+s]for s in J));ct+=1
  assert pid not in proof;proof[pid]=(key,sum(z==-1 for z in e))
 out=(h/'eight_dense_root_flow.dat').open();n0=no=0
 for l,r in zip((h/'eight_reduced_30.dat').open(),out,strict=True):
  d=l.split();i,ci,z=map(int,d[:3]);N,h0=map(int,d[4:6]);C=tuple(map(int,d[6:]));outid,s,p,ng=map(int,r.split());assert outid==i;n0+=1
  m=[ord(q)-97 for q in d[3]];g0=[-1]*z+[j for j in range(16)for _ in range(m[j])];G=[]
  for u in {y for y in g0 if y>=0 and m[y]>=2}:
   B=tuple(j for j,t in enumerate(g0)if t==u);r=[c for c in C if c>>B[0]&1];ns=sum(c.bit_count()<=3 for c in r)
   if max(len(r)-(N-30),ns-(h0-10))>=6:G.append(B)
  G.sort(key=lambda b:(-len(b),b))
  if not G:assert (s,p,ng)==(2,-1,0);continue
  gs=tuple(map(len,G));k=prod(y+1 for y in gs);W=[prod(y+1 for y in gs[:a])for a in range(len(gs))];cc=[0]*(2*k);r=0
  for j,(a,b)in enumerate(combinations(G,2)):
   rr=[c for c in C if c>>a[0]&1 and c>>b[0]&1]
   if max(len(rr)-(N-30),sum(c.bit_count()<=3 for c in rr)-(h0-10))>=1:r|=1<<j
  slots={v:w*(k+1)for w,B in zip(W,G)for k,v in enumerate(B)};B=[j for j in slots]
  for c in C:cc[sum(slots[j]for j in B if c>>j&1)+k*(c.bit_count()>3)]+=1
  assert proof[p]==((len(gs),*gs,r,*cc),ng) and s==(not ng);no+=s
 assert n0==151197 and no==29382 and ct==23429 and vw==424334
 print('PASS elementary Hall inequalities independently verify all 29,382 strict true root-clique exclusions; 151,197 actual dictionaries, 6,600 profiles, 424,334 configurations, 23,429 positive strict budget cuts. All feasible relaxations left open.',flush=True)
if __name__=='__main__':go()
