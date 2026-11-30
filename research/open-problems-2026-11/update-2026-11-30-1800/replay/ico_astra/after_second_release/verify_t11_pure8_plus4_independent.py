"""Cold independent original t11,s2 actual 8+4 coplanar closure:
all physical data, lexical weak order/cycle pages, strict exact FM,
and height minors with original physical row orientation reversed."""
from replay_common import *
from native_global_balance_joint_exact import Gp
import json
def dot(a,b):return sumq(mul(x,y)for x,y in zip(a,b)if x!=O and y!=O)
def bits(x):return [j for j in range(x.bit_length())if x>>j&1]
def im(f,p):return sum(1<<p[j]for j in bits(f))
def iso(v):return normalized(v)
E=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
def is_pure(F):
 for o in F:
  a,b=E[o];s={a}
  for _ in range(6):
   for e in reversed(F):
    if e!=o and s.intersection(E[e]):s.update(E[e])
  if b not in s:return False
 return True
B2=ref(S[::-1])[0];V=[tuple(x[j]for j in reversed(B2))for x in S]
planes={iso(ker([V[j]for j in p])[0])for p in combinations(range(30),3)}
OCT=set();F4=set()
for v in planes:
 J=[j for j,q in enumerate(V)if dot(v,q)==O]
 if len(J)>=4:F4.update(mask(a)for a in combinations(J,4)if is_pure(a))
 if len(J)>=8:OCT.update(a for a in combinations(J,8)if is_pure(a))
assert len(F4)==195 and len(OCT)==30
# Independently implemented and previously verified boundary-order generator.
p0=(FROZEN/'verify_t11_grid_8_pure_plane.py').read_text()
exec(p0[p0.index('def qfac'):p0.index('C=Counter();T=')])
exec(p0[p0.index('def order'):p0.index('# No H3')])
T={m:charts(m,6-m)for m in (2,3)}
Rs=[mask(i for i,u in enumerate(z)if u!=O)for z in S]
Gp=tuple(tuple(p)for p,t in Gp)
@lru_cache(None)
def trim(v,f):
 X=set(bits(v));s=-1
 B=[tuple((i,x)for i,x in enumerate(a)if x)for j,a in enumerate(A)if not f>>j&1]
 while s!=len(X):
  s=len(X);Z=set()
  for l in B:
   r=[(i,x)for i,x in l if i in X]
   if r and len({x for i,x in r})==1:Z.update(i for i,x in r)
  X-=Z
 if any(not any(A[j][i]for i in X)for j in bits(f)):return 0
 return mask(X)
def min0(x,y):return x if sign(sub(x,y))<=0 else y
def lin(x,s):return tuple(mul(a,s)for a in x)
def fm(L,n):
 """L=(linear functional with trailing constant, strict inequality flag)."""
 while n:
  k=min(range(n),key=lambda i:sum(sign(x[i])>0 for x,s in L)*sum(sign(x[i])<0 for x,s in L))
  Y=[[],[],[]]
  for x,s in L:Y[sign(x[k])+1].append((x,s))
  for (a,s),(b,t)in product(Y[0],Y[2]):
   z=add(lin(a,b[k]),lin(b,neg(a[k])));Y[1].append((z,s or t))
  M={}
  for t,s in Y[1]:
   r=tuple(x for i,x in enumerate(t)if i!=k)
   z=next((u for u in r[:-1]if u!=O),None)
   if z is None:
    if sign(r[-1])<0 or s and r[-1]==O:return False
    continue
   b=lin(r,div(I,z if sign(z)>0 else neg(z)))
   M[b]=M.get(b,False)or s
  L=list(M.items());n-=1
 return all(sign(x[-1])>0 if s else sign(x[-1])>=0 for x,s in L)
def gauge(q,f):
 J=bits(f);K=ker(list(zip(*(V[j]for j in J))))[0];G=[(j,z)for j,z in zip(J,K)if sign(z)==sign(K[0])];N=[(j,z)for j,z in zip(J,K)if sign(z)!=sign(K[0])];assert len(G)==len(N)==2
 a,b,c,d=[scale(S[j],div(z if sign(z)==sign(K[0])else neg(z),K[0]))for j,z in (G[0],*N,G[1])]
 assert add(a,d)==add(b,c)
 y0=tuple(map(min0,a,c));y1=tuple(map(min0,b,d));x=diff(a,y0);u=tuple(map(min0,y0,y1));R=[j for j,z in enumerate(u)if z!=O]
 v=[dot(x,[(t,0)for t in r])for r in A]
 L0=[[(a[i],0)for i in R]+[v[j]]for j,a in enumerate(A)if not q>>j&1]
 piv,L=ref(L0)
 if len(R)in piv:return 'inconsistent'
 free=[j for j in range(len(R))if j not in piv];d=len(free)
 base=[]
 for k in range(len(R)):
  if k not in piv:base.append(tuple(I if k==j else O for j in free)+(O,))
  else:base.append(tuple(neg(L[piv.index(k)][j])for j in (*free,len(R))))
 L1=[(a,False)for a in base]+[(tuple(neg(z)for z in a[:-1])+(sub(u[r],a[-1]),),False)for a,r in zip(base,R)]
 if not fm(L1,d):return 'empty box'
 for j in bits(q):
  a=A[j];g=tuple(sumq([(v[j]if k==d else O),*(mul((a[r],0),b[k])for b,r in zip(base,R)if a[r])])for k in range(d+1))
  if not fm([*L1,(g,True)],d) and not fm([*L1,(tuple(map(neg,g)),True)],d):return 'mandatory is forced zero'
 return 'live'
def det(M):
 if len(M)==1:return M[0][0]
 return sumq(mul(x if i%2==0 else neg(x),det([r[:i]+r[i+1:]for r in M[1:]]))for i,x in enumerate(M[0])if x!=O)
C=Counter();found=[]
for J in sorted(OCT,reverse=True):
 q=mask(J)
 if q!=min(im(q,g)for g in Gp):continue
 G0=[g for g in Gp if im(q,g)==q]
 R0=order(J);D0={}
 for F in T.values():
  for h in F:
   for a in h:
    if a in D0:continue
    z=(1<<32)-1
    for p in bits(a):z&=Rs[R0[p]]
    D0[a]=z
 for f in sorted(F4,reverse=True):
  if f&q or f!=min(im(f,g)for g in G0):continue
  C['pair']+=1;local=[]
  for m,U in T.items():
   for L in U:
    D=[trim(D0[h],f)for h in L]
    if not all(D):continue
    for k,j in enumerate(R0):
     t=Rs[j]
     for h,d in zip(L,D):
      if h>>k&1:t&=~d
     if t:break
    else:local.append((m,L))
  if not local:continue
  C.update({'carrier':len(local),'physical pair with carrier':1})
  z=gauge(q,f);C[z]+=1
  if z!='live':continue
  print('one exact live small quad',q,f,'carriers',local,flush=True)
  p=ref([V[j]for j in R0])[0];assert len(p)==3
  U=[tuple(V[j][i]for i in p)for j in R0]
  for m,F in local:
   Z=[]
   for k in F:
    D=bits(255^k);assert len(D)==4
    a=[det([list(U[j])for j in D if j!=v])for v in D]
    a=[v if i%2==0 else neg(v)for i,v in enumerate(a)]
    assert all(dot(a,[U[j][r]for j in D])==O for r in range(3))
    k=[O]*8
    for u,b in zip(D,a):k[u]=b
    Z.append(k)
   p=ref(Z)[0]
   if len(p)!=5:found.append((q,f,m,F));continue
   M0=next((D for rr in combinations(range(6),5) if (D:=det([[Z[r][s]for s in p]for r in rr]))!=O),None)
   assert M0 is not None
   print('Q(phi) explicit 5×5 nonzero height minor',m,len(p),[[str(a),str(b)]for a,b in [M0]],flush=True)
   C['independent diagram exact height exclusion']+=1
print('independent original 8+4 coplanar proof:',dict(C),'remaining',found,flush=True)
assert C['physical pair with carrier']==16 and C['live']==1 and C['independent diagram exact height exclusion']==2 and not found
print('PASS independent complete pure actual 8+4, with actual whole-W cases excluded by rank7')
