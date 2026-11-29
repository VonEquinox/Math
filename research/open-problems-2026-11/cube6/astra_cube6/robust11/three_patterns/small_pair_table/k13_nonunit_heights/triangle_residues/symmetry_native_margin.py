"""Second, independent projection of a hypothetical symmetric system. Every admissible low atomic relation has to hold on every genuine S2×S5 orbit, and all origin-point capacities are enforced with integer divisibility. No symmetry assumption for the unrestricted theorem."""
from pathlib import Path
import sys,itertools,collections,json
from functools import lru_cache,reduce
p=Path(__file__).resolve().parent;exec((p/'height8_aut_pricing.py').read_text());J=json.loads((p.parent/'k13m32/all.json').read_text());current=[837,840,842,844,845,847,850,852,855,857,889,891,894,895,898,900,920]
cmp=len(GG);has={g:i for i,g in enumerate(GG)};invs=[next(j for j in range(cmp)if mult[i][j]==0)for i in range(cmp)]
def conj(H,u):return tuple(sorted(mult[u][mult[v][invs[u]]]for v in H))
reps={min(conj(h,g)for g in range(cmp)):h for h in allh if len(h)>=int(sys.argv[1])};ps=[(1,)*4];U=[(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,)*5];at=lambda r:U.index(tuple(sorted([1-i for i in r if i!=1],reverse=True)));rows={tuple(1-x.count(i)for i in I)for x in itertools.combinations_with_replacement(I,5)}
def targetmap(H,j,K):
 ss0=set(ss[j]);orb=[]
 while ss0:
  n=min(ss0);o={per[g][n]for g in H};ss0-=o
  if n==q:continue
  g0=[g for g in H if per[g][n]==n];a=set(S[n]);dv=[]
  for b in(a,set(I)-a):
   rem=set(b);ls=[]
   while rem:
    i0=min(rem);cc={GG[g][i0]for g in g0};rem-=cc;ls.append(len(cc))
   dv.append(reduce(gcd,ls))
  m=lcm(*dv);base=(-13)%m;inc=tuple(sum(i0 in S[t]for t in o)for i0 in I);orb.append((base,m,len(o),inc))
 bK=sum(base*o for base,m,o,i in orb);z=tuple(sum(base*w[i]for base,m,o,w in orb)for i in I)
 if bK>K:return set()
 dp={(bK,z)}
 for base,m,o,w in orb:
  found=set(dp);wt=m*o;v=tuple(x*m for x in w)
  for b,s in dp:
   for k in range(1,(K-b)//wt+1):found.add((b+wt*k,tuple(a+k*w for a,w in zip(s,v))))
  dp=found
 return {v for s,v in dp if s==K}
def cost_ons(H,cap):
 pool=rows.copy();out={j:set()for j in range(7)}
 while pool:
  r=min(pool);o=set(tuple(r[GG[g][i]]for i in I)for g in H);pool-=o;j=at(r);cw=len(o)
  qv=tuple(sum((int(v[i]==-4)if j==0 else 5*int(v[i]==0)if j==1 else 5*(int(v[i]==-2)-int(v[i]==-1))if j==2 else 10*int(v[i]==0)if j==4 else 0)for v in o)for i in I);out[j].add((cw,qv))
 B={};zero=(0,)*7
 for j in (0,1,2,4):
  M=cap[j];V=[set()for _ in range(M+1)];V[0].add(zero)
  for r,v in out[j]:
   if r>M:continue
   for i in range(r,M+1):V[i].update(tuple(a+b for a,b in zip(z,v))for z in V[i-r])
  B[j]=V
 counts={}
 for j in range(7):
  reachable={0}
  for wt,v in out[j]:
   for k in range(wt,33):
    if k-wt in reachable:reachable.add(k)
  counts[j]=reachable
 return B,counts
def additions(V,A):return {tuple(a+b for a,b in zip(x,y))for x in V for y in A}
dct=collections.defaultdict(list)
for key in sorted(reps,key=lambda x:(-len(x),x)):
 H=frozenset(key);caps={0:2,1:4,2:3,4:5};B,cs=cost_ons(H,caps);sol=[]
 for Pn,Tn in maps[H]:
  EE=targetmap(H,2,Pn);TT=targetmap(H,3,Tn)
  if not EE or not TT:continue
  # exact T total is at most 19; only meaningful compact degree arrays of these label orbits are needed.
  DE={tuple(a-b-(5 if i<2 else 0)for i,(a,b)in enumerate(zip(x,y)))for x in EE for y in TT}
  for i in current:
   _,a,b,c,e,pg,tg,_,_,_,_,_=J[i];
   if (pg,tg)!=(Pn,Tn)or any(v not in cs[j]for j,v in [(0,a),(1,b),(2,c),(4,e)]):continue
   y0=27-4*a-3*(b+c)-2*e;z0=32-a-b-c-e-y0;poss=[d for d in range(33)if d in cs[3]and y0-2*d in cs[5]and z0+d in cs[6]]
   if not poss:continue
   C=130-a-5*c-6*e-3*y0-6*z0;V=additions(B[0][a],B[1][b]);W=additions(B[2][c],B[4][e]);mask=False
   for xx in DE:
    if any(tuple(z-C-f for z,f in zip(xx,u))in W for u in V):mask=True;break
   if mask:sol.append((i,poss))
 dct[len(H)].append((key,sol));print('integer native group marginals order',len(H),'group key',key,'live',sol,flush=True)
print('FINAL complete up to conjugacy',{g:(len(h),sum(bool(s)for k,s in h))for g,h in dct.items()},flush=True)

