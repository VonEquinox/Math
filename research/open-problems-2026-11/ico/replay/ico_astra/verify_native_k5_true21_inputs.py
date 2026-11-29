"""Create independent exact angular/orbit/lift data for the Boolean audit:
native rank-5 row cone by active-set facets; all 28 calibration cones from
reversed, rebuilt zero relations and rank-based (not adjacency-table) DD;
weak-order diagrams by literal integer minors; native contact-route ledger."""
from pathlib import Path
from itertools import combinations,permutations
from fractions import Fraction
from collections import Counter,defaultdict
from functools import lru_cache
import subprocess,json,sys
from native_graph_k5_rank4_local import null
from residual_screen import O,div,mul,add,sub,sign,matrix_rank
p=Path(__file__).resolve().parent;t=p/'nativeGraph';z=t/'cal2';X=json.load((t/'forced233699955_1.json').open());Y=[[tuple(x)for x in r]for r in X['S']];P=json.load((t/'K5rank4_poly.json').open());H=P['axes'];hmap={a:(h,tuple(map(Fraction,c)))for a,h,b,c in P['hinge_rows']};fixed=[i for i in P['Xrows']if i not in hmap];assert len(fixed)==10;fx={i:j for j,i in enumerate(fixed)};SUP=[sum(1<<j for j,v in enumerate(r)if v!=O)for r in Y];base=[sum(1<<j for j,x in enumerate(r)if (sub(x,mul(hmap[i][1],Y[hmap[i][0]][j]))if i in hmap else x)!=O)for i,r in enumerate(Y)];assert base[13]==base[15]
basis=[]
for row in reversed(Y):
 if matrix_rank([*basis,row])>len(basis):basis.append(row)
assert len(basis)==5;A=[]
for i in fixed:
 col=[j for j in reversed(range(30))if Y[i][j]==O];E=null([[r[j]for j in col]for r in basis]);assert len(E)==2
 for rr in E:
  r=[O]*30
  for j,x in zip(col,rr):r[j]=x
  A.append(r)
# Edge/facet incidence representation direct from integer Q(phi) 4x4 minors;
# no general double-description needed for this 5D cone. Subdet cache.
GG=tuple(zip(*basis));zero=(0,0)
@lru_cache(None)
def det(R,I):
 if len(R)==1:return GG[R[0]][I[0]]
 g=(0,0)
 for k,j in enumerate(I):
  v=mul(GG[R[-1]][j],det(R[:-1],I[:k]+I[k+1:]));g=add(g,v)if(len(R)-1+k)%2==0 else sub(g,v)
 return g
nmax=(1<<30)-1;Kset=set()
for W in combinations(range(30),4):
 n=[det(W,tuple(v for v in range(5)if v!=j))for j in range(5)]
 if not any(y!=O for y in n):continue
 signs=[];prev=0
 for j,xx in enumerate(GG):
  d0=O
  for l,(a,b)in enumerate(zip(n,xx)):d0=add(d0,mul(a,b))if l%2==0 else sub(d0,mul(a,b))
  sd=sign(d0);signs.append(sd)
  if sd and prev and prev!=sd:break
  if sd:prev=sd
 else:assert prev;Kset.add(sum(1<<j for j,v in enumerate(signs)if v))
assert len(Kset)==33;print('PASS original 30 native inequality restrictions in a 5-space by all 27405 four-constraint choices: 33 physical K rays',flush=True)
# All actual physical row relabels with the fixed hemisphere absent.
J=X['columns'];norm=lambda r:tuple(div(v,next(x for x in r if x!=O))for v in r);graded=list(map(norm,Y));gp=[];missing={i for i in range(30)if X['m']>>i&1}
for l in(p/'eleven_native/H3target.dat').open():
 u=list(map(int,l.split()))
 if {u[i]for i in missing}!=missing:continue
 pp=[J.index(u[v])for v in J];r=[graded.index(norm([x[j]for j in pp]))for x in Y];gp.append([fixed.index(r[i])for i in fixed])
assert len(gp)==20
Msets={sum(1<<i for i in a)for n in(2,3)for a in combinations(range(10),n)};Eset=sorted({min(sum(1<<g[j]for j in range(10)if m>>j&1)for g in gp)for m in Msets});assert len(Eset)==13
L={}
for d in sorted({u for m in Eset for u in range(1024)if not u&~m}):
 v=[q for j,q in reversed(list(enumerate(A)))if not d>>(j//2)&1];ss=f'{len(v)} 30\n'+'\n'.join(' '.join(f'{a} {b}'for a,b in q)for q in v)+'\n';nr,_,_,*rr=map(int,subprocess.run(['/tmp/ico9sixpure/r4rnkDD'],text=True,input=ss,capture_output=True,check=True).stdout.split());assert len(set(rr))==nr;L[d]=set(rr)
print('PASS 28 independent local cones via opposite-basis rank DD for the 13 actual two/three-face orbits among all 165 raw sets.',flush=True)
def key(q):
 m=len(q);f=tuple(a for a,b in q)+tuple(b for a,b in q)
 return min(tuple(w[(j+t)%(2*m)]for j in range(2*m))for w in(f,f[::-1])for t in range(2*m))
D={}
for T in range(1,256):
 a=[0]
 for i in range(8):a.append(a[-1]+(T>>i&1))
 n=a[-1]+1
 for s in range(512):
  b=[s>>i&1 for i in range(9)];M=[[0,0]for i in range(n)]
  for i,sg in zip(a,b):M[i][sg]+=1
  if sum(min(u)>0 for u in M)<2:continue
  o=key(M)
  if o in D:continue
  ct=sum(x*y for x,y in M)
  for i,j,k in combinations(range(n),3):
   ct+=M[i][0]*M[j][1]*M[k][0]+M[i][1]*M[j][0]*M[k][1]
  D[o]=ct
Q=json.load((z/'true21Catalog.json').open());assert {key(q)for q,c in Q}=={k for k,v in D.items()if v>=21} and len(Q)==50
def direct(q):
 c=[(a,a*i,i)for i,(m,n)in enumerate(q)for a,ct in((1,m),(-1,n))for j in range(ct)];ans=set();ds=lambda i,j:c[i][0]*c[j][1]-c[i][1]*c[j][0]
 for ij in combinations(range(9),2):
  i,j=ij
  if ds(i,j)==0 and c[i][0]!=c[j][0]:ans.add(sum(1<<k for k in ij))
 for ijk in combinations(range(9),3):
  i,j,k=ijk;v=[ds(i,j),ds(j,k),ds(k,i)]
  if min(v)>0 or max(v)<0:ans.add(sum(1<<k for k in ijk))
 return c,ans
rows=set();graphs=[]
for k,(q,cc)in enumerate(Q):
 vv,C=direct(q);assert C==set(cc);graphs.append(cc);pp=[j for j,m in enumerate(cc)if m.bit_count()==2]
 for e in Eset:
  f=[u for u in range(10)if e>>u&1]
  for targets in permutations(pp,len(f)):
   def axle(j):return vv[(cc[j]&-cc[j]).bit_length()-1][2]
   ds=[axle(j)for j in targets]
   if len(set(ds))<2:continue
   marks=[-1]*10
   for i,j in zip(f,targets):marks[i]=j
   drop=[sum(1<<u for u,b in zip(f,ds)if b!=sc)for _,_,sc in vv]
   for shared in (0,1):
    if len(cc)>=22-shared:rows.add((k,e,shared,*marks,*drop))
old={tuple(map(int,l.split()[1:]))for l in(z/'true21Cases.dat').open()};assert rows==old and len(rows)==2086
print('PASS second finitization: all rank-two orderings, 50 true dihedral types, all 2086 axis/matrix-face binding cases with both axial alternatives.',flush=True)
u=iter(map(int,(z/'true21Geometry.dat').read_text().split()));take=lambda n:[next(u)for _ in range(n)];assert take(2)==H and take(10)==fixed and take(24)==SUP and take(24)==base and set(take(next(u)))==Kset
for i in range(next(u)):
 d=next(u);assert set(take(next(u)))==L[d]
assert next(u)==50
for cc in graphs:assert take(next(u))==cc
assert list(u)==[]
with(z/'true21ColdGeometry.dat').open('w')as f:
 print(*H,file=f);print(*fixed,file=f);print(*SUP,file=f);print(*base,file=f);print(len(Kset),*sorted(Kset,reverse=True),file=f);print(len(L),file=f)
 for d,r in reversed(list(L.items())):print(d,len(r),*sorted(r,reverse=True),file=f)
 print(len(graphs),file=f)
 for c in graphs:print(len(c),*c,file=f)
print('PASS elementwise equality of actual geometry, retained conservative rays and all supports; alternate geometry emitted.',flush=True)
