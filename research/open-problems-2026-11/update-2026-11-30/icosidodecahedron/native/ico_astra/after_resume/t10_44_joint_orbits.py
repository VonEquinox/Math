"""Cold cover of all 600 sign-normalized exact 4+4+1 terminal price templates.
Physical symmetry is certified entry by entry, not required of factors.
A saved integer witness is in exact Q(phi) and is sufficient without LP.
Pass --check to skip optimization and verify the archived weights."""
from t10_44_joint_price import *
from collections import Counter
from pathlib import Path
import hashlib
def signnorm(s):return min(tuple(s),tuple(-x for x in s))
def markdata():
 d0=json.loads((P/'t10_44_physical_residual_cases.json').read_text())
 phase={(ig,b,a,q,j):(F0,F1,Z)for ig,b,a,q,j,F0,F1,Z in d0}
 seen=set()
 for ig,b,a,q,j,si,k in json.loads((P/'t10_44_exterior_coverage_open.json').read_text()):
  si=signnorm(si);key=(ig,b,a,q,j,si,k)
  if key in seen:continue
  seen.add(key)
  a0,b0,Z=phase[ig,b,a,q,j];assert len(a0)==len(b0)==1
  E0=tuple(map(tuple,g[ig][0]));V=D[E0,tuple(Z)]
  f,x,u=a0[0];c,y,v=b0[0];u=tuple(map(tuple,u));v=tuple(map(tuple,v))
  ff=shp(E0,V,b,tuple(f),a^x,u);gg=shp(E0,V,b,tuple(c),q^y,v)
  t0,L0=recipe(E0,V,b,tuple(f),a^x,u);t1,L1=recipe(E0,V,b,tuple(c),q^y,v)
  known=addrs([frame(w)for w in ff+gg+(V[b],)])
  masks=tuple(sorted(s0|s1 for i,s0 in enumerate(L0)for l,s1 in enumerate(L1)if ((i>=2)^(l>=2))==k))
  right=()
  if b in E0[j]:
   z,u=E0[j];right=tuple(frame(V[z if u==b else u]))
  yield (known,masks,si,j,right),key
def pats():
 S=tuple(map(tuple,load(False)));I={v:i for i,v in enumerate(E)}
 assert len(set(S))==32
 for c,r in Gp:
  rr=[0]*32
  for i,L in enumerate(S):
   y=[O]*30
   for j,x in enumerate(L):y[c[j]]=x
   rr[i]=S.index(tuple(y))
  def permraw(m):return sum(1<<rr[i]for i in range(32)if m>>i&1)
  assert all(permraw(R[i])==R[r[i]]for i in range(12))
  k=tuple(I[r[i],c[j]]for i,j in E)
  yield (tuple(c),tuple(r),tuple(rr),k)
def move(t,G):
 u,m,q,j,r0=t;c,r,p,k=G
 def vec(x):
  if not x:return ()
  z=[O]*120
  for i,a in enumerate(x):z[k[i]]=a
  return tuple(z)
 v=[0]*12
 for i,s in enumerate(q):v[r[i]]=s
 m1=tuple(sorted(sum(1<<p[i]for i in range(32)if a>>i&1)for a in m))
 return (vec(u),m1,signnorm(v),c[j],vec(r0))
def exact_charge(mark,w):
 known,mask,si,j,r0=mark
 lower=sum(w);assert min(w)>=0;d=dotr(known,w)
 family=[candidate(si,m)for m in mask]
 C0=[tuple((int(j==l),0)for i,l in E)]
 if r0:C0.append(r0)
 family.append(C0)
 for Y in family:d=add(d,maxr(Y,w))
 return lower,d,family
def lp(B):
 known,m,si,j,r0=B
 d,w,family=exact_charge(B,[0]*120)
 M=[]
 for i,Y in enumerate(family):
  for x in Y:
   u=[fv(z)for z in x]+[0.]*len(family);u[120+i]=-1;M.append(u)
 C=[fv(x)for x in known]+[1.]*len(family)
 eq=[1.]*120+[0.]*len(family)
 rs=linprog(C,A_ub=csr_matrix(M),b_ub=np.zeros(len(M)),A_eq=[eq],b_eq=[1.],bounds=(0,None),method='highs')
 assert rs.success
 vect=list(map(int,np.rint(rs.x[:120]*1e8)))
 return vect,rs.fun
def stamp(B):
 def q(t):return [[str(x),str(y)]for x,y in t]
 a,b,c,d,e=B
 return hashlib.sha256(json.dumps([q(a),b,c,d,q(e)],separators=(',',':')).encode()).hexdigest()
M=Counter();K={}
for m,k in markdata():
 M[m]+=1;K[m]=k
print('actual 600 sign-normalized terminal markings; exact templates',sum(M.values()),len(M),flush=True)
assert sum(M.values())==600
G=list(pats());assert len(G)==120;left=set(M);blocks=[]
while left:
 s=min(left);o={move(s,p)for p in G}
 assert o<=left
 left-=o
 blocks.append((s,o,sum(M[t]for t in o)))
print('independent physical exact template orbits',[(len(o),w)for t,o,w in blocks],flush=True)
path=P/'t10_44_joint_witnesses.json'
read='--check' in sys.argv
old={a:b for a,b,*_ in json.loads(path.read_text())}if read else {}
records=[];failed=[]
for t,o,no in blocks:
 h=stamp(t)
 if read:assert h in old;w=old[h]
 else:w,gap=lp(t)
 lo,cost,_=exact_charge(t,w)
 if sign(sub((lo,0),cost))<=0:
  failed.append((h,no,K[t]));print('open sample',no,K[t],gap if not read else 'nonpositive',flush=True);continue
 records.append([h,w,lo,[str(x)for x in cost],len(o),no])
 binary=sum(x for x,a in zip(w,t[0]) if a!=O)
 for grp in exact_charge(t,w)[2]:binary+=max(sum(a for a,v in zip(w,u)if v!=O)for u in grp)
 print('Q(phi) exact integer gap',h[:10],'covers',no,float(lo)-fv(cost),'support-only cost',binary,flush=True)
print('all actual original columns jointly priced, covered',sum(a[-1]for a in records),'of',sum(M.values()),'open orbits',len(failed),flush=True)
if not read:path.write_text(json.dumps(records,separators=(',',':'))+'\n')
assert not failed and sum(a[-1]for a in records)==600
print('PASS no t=10,s=2 pair profile (4,4,1)',flush=True)
