"""No external packages, no input tables, no lookup of a prior search result. Generate all 462 rows and all high type shapes and evaluate their actual Boolean hit masks in the native 128-point coordinates."""
from itertools import combinations,combinations_with_replacement,permutations,product
from collections import Counter
from math import comb
I=range(7);P=list(combinations(I,2));T=list(combinations(I,3));Q=list(combinations(I,4));q=(0,1);rr=sorted({tuple(1-x.count(i)for i in I)for x in combinations_with_replacement(I,5)});N=[(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,)*5]
def ty(r):return N.index(tuple(sorted([1-x for x in r if x!=1],reverse=True)))
H=[sum((1<<s)for s in range(128)if sum(r[i]for i in I if s>>i&1)==1)for r in rr];character=[sum(1<<s for s in range(128)if (s&sum(1<<i for i in z)).bit_count()%2)for z in Q]
FP=[[h.bit_count()-2*(h&c).bit_count()for c in character]for h in H];F=[[]for _ in range(7)]
for i,r in enumerate(rr):F[ty(r)].append(i)
for t in (3,5,6):assert all(not any(u%16 for u in FP[i])for i in F[t])
# Derive row-layer hit totals from native masks, not a borrowed type table.
mass=[[sum(H[i]>>sum(1<<v for v in S)&1 for S in A)for A in([(j,)for j in I],P,T)]for i in range(462)]
coef=[mass[f[0]]for f in F];assert all(mass[idx]==coef[t]for t in range(7)for idx in F[t])
target=[];supp={q:3,(0,4):2,(1,4):2,(3,4):2}
for s in range(128):
 v=tuple(i for i in I if s>>i&1);v=v if len(v)<=3 else tuple(i for i in I if i not in v);target.append(0 if not v else 26+supp.get(v,0))
Udeg=[sum(n for g,n in supp.items()if i in g)for i in I];assert Udeg==[5,5,0,2,6,0,0]
TF=[sum(z*(-1 if c>>s&1 else 1)for s,z in enumerate(target))for c in character];allowed=[];raw=0
def cp(n,k):
 if n==1:yield[k];return
 for i in range(k+1):
  for z in cp(n-1,k-i):yield[i]+z
for a in range(14):
 for b in range(19):
  for c in range(19):
   for e in range(28):
    y0=54-4*a-3*(b+c)-2*e;z0=64-a-b-c-e-y0
    if y0<0 or y0//2<max(0,-z0):continue
    if 5*b+4*e+9*y0+10*z0!=555 or 10*c+12*e+12*y0+20*z0!=910:continue
    raw+=1;C=260-a-5*c-6*e-3*y0-6*z0;A0=[(s-C)%5 for s in Udeg];rem=a-sum(A0)
    if rem<0 or rem%5:continue
    for x in cp(7,rem//5):
     A=[u+5*v for u,v in zip(A0,x)];U=[(s-C-v)//5 for s,v in zip(Udeg,A)];allowed.append((a,b,c,e,A,U))
assert raw==24 and len(allowed)==2;print('PASS layer/singleton integral families',raw,'after native star modulo5',allowed,flush=True)
configs=[];counts=[];ccmask=[0]*35
for a,b,c,e,A,U in allowed:
 giant=[i for j,n in enumerate(A)for _ in range(n)for i in F[0]if rr[i][j]==-4];assert len(giant)==a and c==1
 nraw=0
 for r32 in F[2]:
  v=[int(w==-2)-int(w==-1)for w in rr[r32]]
  for es in ([(i,)for i in F[4]]if e else[()]):
   B=[u-z-2*sum(rr[j][i]==0 for j in es)for i,(u,z)in enumerate(zip(U,v))]
   if min(B)<0 or sum(B)!=b:continue
   choices=[[i for i in F[1]if rr[i][j]==0]for j,n in enumerate(B)for _ in range(n)]
   for rs in product(*choices):
    cfg=tuple(giant+[r32]+list(es)+list(rs));row=len(configs);configs.append(cfg);nraw+=1;v0=[tf-sum(FP[r][j]for r in cfg)for j,tf in enumerate(TF)]
    for j,val in enumerate(v0):
     if not val%16:ccmask[j]|=1<<row
    assert any(s%16 for s in v0)
 print('PASS shape',a,b,c,e,'ordered native high choices',nraw,'all reject modulo16',flush=True);counts.append(nraw)
assert sorted(counts)==[540,3888]
ones=(1<<len(configs))-1
def masks(js):
 m=ones
 for j in js:m&=ccmask[j]
 return m
for s in range(1,8):
 cert=next((cc for cc in combinations(range(35),s)if not masks(cc)),None)
 if cert is not None:break
assert cert;print('PASS minimum number of simultaneous genuine quartic character tests across all 4428 allowed configurations',s,'quartets',[Q[i]for i in cert], 'prefix survivors',[masks(cert[:i]).bit_count()for i in range(len(cert)+1)],flush=True)
