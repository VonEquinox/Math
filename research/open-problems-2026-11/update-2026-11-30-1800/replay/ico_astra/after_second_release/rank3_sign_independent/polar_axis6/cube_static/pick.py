import sys,json
from pathlib import Path
from itertools import combinations,product
a=sys.argv
D=json.loads(Path(a[1]).read_text())[int(a[2])]
C=D['C'];N=len(C);sg=D['R'];K=11
cc=0;buf=[]
def var():
 global cc
 cc+=1;return cc
one=var()
def add(*s):
 if one not in s:buf.append([q for q in s if q!=-one])
buf.append([1])
def th(L,k):
 t=[one]+[-one]*k
 for x in L:
  z=[one]
  for i in range(1,k+1):
   u,v=t[i],t[i-1]
   if v==-one:w=-one
   elif u==-one and v==one:w=x
   else:
    w=var();add(-u,w);add(-v,-x,w);add(-w,u,x);add(-w,u,v)
   z.append(w)
  t=z
 return t[k]
def andf(L):
 f=var();add(f,*[-x for x in L])
 for x in L:add(-f,x)
 return f
U={m:var()for m in C};V=list(U.values())
add(th(V,32));add(-th(V,33))
for i in range(K):add(th([v for m,v in U.items()if m>>i&1],2))
add(th([v for m,v in U.items()if m.bit_count()<=3],4))
BI=[];single=[];b0=0
for g,(n,v)in enumerate(zip(sg['D'],sg['v'])):
 pos=list(range(b0,b0+v));neg=list(range(b0+v,b0+n));b0+=n
 for A in (pos,neg):
  for q in combinations(A,2):BI.append((g,q))
  for q in combinations(A,3):single.append((g,q))
for g,T in BI:
 mask=sum(1<<a for a in T)
 add(th([v for m,v in U.items()if not m&mask],8))
 pairs=[]
 for m,u in U.items():
  if m>>T[0]&1:
   h=m^(1<<T[0])^(1<<T[1]);assert h in U
   pairs.append(andf([u,U[h]]))
 if len(pairs)>12:add(-th(pairs,13))
for g,T in single:
 G=[]
 for m,z in U.items():
  if m>>T[0]&1:
   h=m^(1<<T[0]);S=[h|(1<<i)for i in T]
   assert all(u in U for u in S);G.append(andf([U[u]for u in S]))
 if len(G)>5:add(-th(G,6))
AA={}
for k in (3,4):
 for B in combinations(BI,k):
  if len({j for j,t in B})!=k:continue
  A=[t for j,t in B];F=sum(1<<t[0]for t in A);R=F|sum(1<<t[1]for t in A)
  G=[]
  for m in C:
   if m&R!=F:continue
   T=[(m^F)|sum(1<<i for i in ss)for ss in product(*A)]
   assert all(z in U for z in T)
   if k==4:add(*[-U[z]for z in T])
   else:G.append(andf([U[z]for z in T]))
  if k==3 and len(G)>1:add(-th(G,2))
for a,b,c in product(single,BI,BI):
 if b>c or len({a[0],b[0],c[0]})!=3:continue
 W=[a[1],b[1],c[1]];F=sum(1<<t[0]for t in W);Q=sum(1<<i for t in W for i in t)
 for m in C:
  if m&Q!=F:continue
  T=[(m^F)|sum(1<<i for i in ss)for ss in product(*W)]
  assert all(z in U for z in T);add(*[-U[z]for z in T])
with open(sys.argv[3],'w')as f:
 print('p cnf',cc,len(buf),file=f)
 for t in buf:print(*t,0,file=f)
