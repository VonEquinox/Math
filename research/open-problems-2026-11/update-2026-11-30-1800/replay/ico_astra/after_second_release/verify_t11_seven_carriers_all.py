"""No gauge sparse filter used. Whole physical pure seven sets, then geometry once
per real H3 orbit; match largest facet then explicit complete target permutations."""
from replay_common import *
from native_global_balance_joint_exact import Gp
from itertools import combinations_with_replacement as cwr
import subprocess,tempfile,json
E=json.loads((H/'ten_nine/k6Native.json').read_text())['edge'];Em=[mask(l)for l in E]
def isp(J):
 for j in J:
  a,b=E[j];W={a}
  for i in range(6):
   for k in J:
    if k!=j and W.intersection(E[k]):W.update(E[k])
  if b not in W:return False
 return True
# Independent reversed row basis and literal signed cofactor construction.
D=ref(S[::-1])[0];V=[tuple(x[i]for i in reversed(D))for x in S];NL=[]
F4=set();F7=set()
for a,b,c in combinations(range(30),3):
    z=ker([V[j]for j in (a,b,c)]);assert len(z)==1
    D0=[0]*3
    for j,w in enumerate(V):D0[sign(dot(w,z[0]))+1]|=1<<j
    f=D0[1]
    if f.bit_count()>=4:
     K=list(bits(f));F4.update(mask(l)for l in combinations(K,4)if isp(l))
     if len(K)>=7:F7.update(mask(l)for l in combinations(K,7))
    NL.append((a,b,c,D0[0],D0[2],D0[1]))
assert len(F4)==195 and len(F7)==720 and not any(isp(list(bits(x)))for x in F7)
print('independent native planes: 720 coplanar seven sets, zero pure',flush=True)
CP=tuple(tuple(p)for p,r in Gp);assert len(set(CP))==120
RW={tuple(a):i for i,a in enumerate(Smat)}
for p in CP:
 rp=tuple(RW[tuple(dict(zip(p,v))[i]for i in range(30))]for v in Smat)
 assert all(tuple(A[p[j]][rp[i]]for i in range(32)) in (tuple(A[j]),tuple(-z for z in A[j]))for j in range(30))
T=set()
for m,n in ((2,4),(3,3)):
 u=[1<<(i//n)|1<<(m+i%n)for i in range(m*n)]
 Hs={tuple((x>y)-(x<y)for x in a for y in b)for a in cwr(range(6),m)for b in cwr(range(6),n)}
 for h in Hs:
  if min(h)!=-1 or max(h)!=1:continue
  v=[u[i]for i,z in enumerate(h)if not z]+[u[i]|u[j]for i,j in combinations(range(m*n),2)if h[i]*h[j]==-1 and (i//n==j//n or i%n==j%n)]
  k=len(v)
  if k not in (7,8):continue
  for b in (range(8)if k==8 else [7]):
   w=[x for i,x in enumerate(v)if i!=b]+([v[b]]if b!=7 or k==8 else [])
   assert len(w)==k
   F=tuple(sorted(mask(j for j,x in enumerate(w)if not x>>i&1)for i in range(6)))
   T.add((k,*F))
print('reversed order distinct unpermuted seven/eight chart masks',len(T),flush=True)
X=[[e,mask(i for i,z in enumerate(r)if z!=O),mask(i for i,x in enumerate(a)if x>0),mask(i for i,x in enumerate(a)if x<0)]for e,r,a in zip(Em,S,A)]
with tempfile.TemporaryDirectory(prefix='ico_verify_two_source_axes_')as d:
 exe=Path(d)/'go';subprocess.run(['g++','-std=c++17','-O3','-march=native',P/'verify_t11_seven_carriers_all.cpp','-o',exe],check=True)
 inp='\n'.join(' '.join(map(str,z))for z in [*X,*NL,*CP,[len(F4)],sorted(F4),[len(T)],*sorted(T)])+'\n'
 with(P/'verify_t11_seven_carriers_all.dat').open('w')as f:subprocess.run([exe],input=inp,text=True,stdout=f,check=True)
