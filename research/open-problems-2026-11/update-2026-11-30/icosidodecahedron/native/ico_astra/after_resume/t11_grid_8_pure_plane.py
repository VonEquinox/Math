"""All pure coplanar eight-target proper grid symmetry/edge assignments;
raw positivity and calibration-zero propagation are necessary only."""
from real_rays import *
from original_eleven_cone_game import A
from native_global_balance_joint_exact import Gp
from itertools import combinations,combinations_with_replacement as cwr,permutations,product
from collections import Counter
import json
S=list(zip(*data0()[0]));I=ref(S)[0];V=[tuple(v[i]for i in I)for v in S];ALL=(1<<32)-1
Q=[q for q,k,*Fs in (map(int,l.split())for l in (P/'t11_grid_8_native_geometry_candidates.dat').open())if not k]
C=Counter()
def bits(q):
 while q:
  x=q&-q;q-=x;yield x.bit_length()-1
def im(q,p):return sum(1<<p[j]for j in bits(q))
Z0=json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text())
F=[*Z0['3'],*Z0['4']];Gp=tuple(tuple(p)for p,c in Gp)
R=[sum(1<<k for k,u in enumerate(z)if u!=O)for z in S]
Pm=[sum(1<<k for k,v in enumerate(r)if v>0)for r in A]
Nm=[sum(1<<k for k,v in enumerate(r)if v<0)for r in A]
AM=tuple(a|b for a,b in zip(Pm,Nm))
def qtrim(h,f):
 z=h^1
 while z!=h:
  z=h
  for j in bits(((1<<30)-1)^f):
   if not h&Pm[j]:h&=~Nm[j]
   if not h&Nm[j]:h&=~Pm[j]
 return h
@lru_cache(None)
def trim(h,f):
 h=qtrim(h,f)
 return h if all(h&AM[j]for j in bits(f))else 0
def dot(z,w):return sumq(mul(x,y)for x,y in zip(z,w))
def hull_order(J):
 p=ref([V[j]for j in J])[0];assert len(p)==3
 W=[tuple(V[j][i]for i in p)for j in J];G=[[]for j in J]
 for i,j in combinations(range(8),2):
  l=ker([W[i],W[j]]);assert len(l)==1
  q={sign(dot(w,l[0]))for w in W};assert len(q)==3 or q in ({0,-1},{0,1})
  if len(q)==2:G[i].append(j);G[j].append(i)
 assert set(map(len,G))=={2}
 L=[0,G[0][0]]
 while len(L)<8:
  j,=tuple(k for k in G[L[-1]]if k!=L[-2]);assert j not in L;L.append(j)
 assert L[-1]in G[0];return tuple(J[i]for i in L)
def gtypes(m,n):
 Z={tuple((a>b)-(a<b)for a in S for b in T)for S in cwr(range(m+n),m)for T in cwr(range(m+n),n)}
 G=set()
 for h in Z:
  w=[(1<<(i//n))|(1<<(m+i%n))for i in range(m*n)]
  u=sorted([a for a,b in zip(w,h)if b==0]+[w[i]|w[j]for i,j in combinations(range(m*n),2)if h[i]*h[j]==-1 and (i//n==j//n or i%n==j%n)])
  if len(u)!=8:continue
  # With maximum eight extreme points, six coordinates all induce distinguished facets.
  if not -1 in h or not 1 in h or len(u)!=len(set(u)):continue
  G.add(tuple(u))
 return G
def orders(w):
 g=[[]for _ in range(8)]
 for i,j in combinations(range(8),2):
  a=w[i]|w[j]
  if sum(b&~a==0 for b in w)==2:g[i].append(j);g[j].append(i)
 def go(c,m):
  if not m:
   if c[0]in g[c[-1]]:yield tuple(c)
   return
  for v in g[c[-1]]:
   if m>>v&1:yield from go(c+[v],m^(1<<v))
 for i in range(8):yield from go([i],255^(1<<i))
def tab(m,n):
 H={}
 for w in gtypes(m,n):
  for L in orders(w):
   s=tuple(w[i]for i in L)
   f=tuple(sum(1<<j for j,v in enumerate(s)if v>>i&1)for i in range(6))
   D=tuple(sorted(f));H.setdefault(D,[]).append((w,L))
 return H
Ta={m:tab(m,6-m)for m in (2,3)}
print('physical 8-edge cycle assignment shapes',[(i,len(t))for i,t in Ta.items()],flush=True)
live=[]
for q in Q:
 if min(im(q,g)for g in Gp)!=q:continue
 H=hull_order(list(bits(q)));stab=[g for g in Gp if im(q,g)==q];print('large octagon',q,H,'orbit',120//len(stab),flush=True)
 for f in F:
  if f&q or min(im(f,g)for g in stab)!=f:continue
  k=f.bit_count();C['pairs',k]+=1
  def raw(a):
   h=ALL
   for j in bits(a):h&=R[H[j]]
   return trim(h,f)
  buf={}
  for m,T in Ta.items():
   for D in T:
    U=[]
    for a in D:
     if a not in buf:buf[a]=raw(a)
     U.append(buf[a])
    C['physical assignments',m,k]+=1
    if not all(U):continue
    qs=[0]*8
    for a,u in zip(D,U):
     for j in bits(a):qs[j]|=u
    if any(R[j]&~u for j,u in zip(H,qs)):continue
    C['raw actual coverage',m,k]+=1
    live.append((q,f,m,D,U))
print('necessary proper pure coplanar unique carriers',dict(C),'live',len(live),flush=True)
(P/'t11_grid_8_pure_plane_candidates.json').write_text(json.dumps(live,separators=(',',':'))+'\n')
