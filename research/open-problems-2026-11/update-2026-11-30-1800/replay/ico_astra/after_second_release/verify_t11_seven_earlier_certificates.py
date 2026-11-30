"""Independent compact certificates for non-terminal actual 7+4 carriers.
Eight-ray geometry: direct projective cofactor against true row or facet.
All four row17 cases: unique provider at j=12 overfills j=14. No moving
facet endpoint computation at all, hence no dependence on its degeneration."""
from replay_common import *
F=(1<<30)-1
def d3(M):
 (a,b,c),(d,e,f),(g,h,i)=M
 return sumq((mul(a,sub(mul(e,i),mul(f,h))),mul(b,sub(mul(f,g),mul(d,i))),mul(c,sub(mul(d,h),mul(e,g)))))
def annihilate(v):
 assert len(v)==3 and len(v[0])==4
 Q=[d3([tuple(y for j,y in enumerate(x)if j!=k)for x in v])for k in range(4)]
 return tuple(x if i%2==0 else neg(x)for i,x in enumerate(Q))
p=ref(S[::-1])[0];V=[tuple(z[j]for j in p[::-1])for z in S]
K=ref(list(zip(*V)))[0];L=ref([[*V[j],*S[j]]for j in K])[1]
W=tuple(zip(*(z[4:]for z in L)))
assert all(tuple(dot(v,x)for v in W)==y for x,y in zip(V,S))
N=tuple(sumq(v[i]for v in W)for i in range(4))
C=Counter()
def norm_H(f,J):
 L=list(bits(f));assert len(L)>=3
 c=annihilate([V[j]for j in L[:3]])
 assert any(x!=O for x in c)and not any(dot(c,V[j])!=O for j in L)
 a=next(dot(c,V[j])for j in J if j not in L)
 c=scale(c,div(I,a));assert all(sign(dot(c,V[j]))>0 for j in J if j not in L)
 return c
def hull_domain(f,q,d):
 R=set(range(32))
 for j in bits(q^f):
  R.intersection_update(r for r,x in enumerate(S[j])if x!=O)
 proof=[]
 while True:
  changed=False
  for j in range(29,-1,-1):
   if d>>j&1:continue
   P=[(r,A[j][r])for r in R if A[j][r]]
   if P and max(x for r,x in P)==min(x for r,x in P):
    req=tuple(r for r,x in P);proof.append((j,req));R.difference_update(req);changed=True
  if not changed:break
 return R,proof
for s in (P/'t11_seven_survivor_small4.dat').open():
 q,f,k,*U=map(int,s.split());J=list(bits(q))
 L=[z&F for z in U];A0=[z>>30 for z in U]
 Hs=[norm_H(u,J)if u.bit_count()>=3 else None for u in L]
 if q==44581380:
  C['independent terminal Farkas covers']+=1;continue
 if q!=25252872:
  assert k==24 and all(Hs)
  h=annihilate([w for w,t in zip(Hs,A0)if t]);assert any(x!=O for x in h)
  u=dot(N,h)
  if u==O:
   C['impossible eighth ray: no positive norm']+=1;print('eighth positive sum necessarily zero',q,flush=True);continue
  h=scale(h,div(I,u))
  bad=[(r,dot(z,h))for r,z in enumerate(W)if sign(dot(z,h))<0]
  fail=[(i,dot(z,h))for i,(z,t)in enumerate(zip(Hs,A0))if not t and sign(dot(z,h))<=0]
  assert bad or fail
  print('physical eighth rejection',q,'negative original row',bad[:1],'not strictly positive known facet',fail[:1],flush=True)
  C['impossible eighth ray: wrong physical slacks']+=1;continue
 usable=[]
 for i,z in enumerate(L):
  r,T=hull_domain(z,q,f)
  if 17 not in r:
   if Hs[i] is None:print('unknown triangular source loses literal row17 on zero row',next((j,l)for j,l in T if 17 in l),flush=True)
   continue
  if not z>>12&1:usable.append(i)
 i,=usable
 assert Hs[i] is not None
 h=Hs[i];v,w=dot(h,V[12]),dot(h,V[14])
 assert sign(v)>0
 r0=div(w,v)
 assert r0==(Q(2),Q(2))
 x,y=S[12][17],S[14][17]
 assert sign(sub(mul(r0,x),y))>0
 print('actual private col12 overfills col14 in row17',q,k,'unique raw facet mask',L[i],'required',mul(r0,x),'capacity',y,flush=True)
 C['one private raw coefficient overfills']+=1
assert C=={'impossible eighth ray: wrong physical slacks':3,'one private raw coefficient overfills':4,'independent terminal Farkas covers':2} or C['impossible eighth ray: wrong physical slacks']+C['impossible eighth ray: no positive norm']==3 and C['one private raw coefficient overfills']==4 and C['independent terminal Farkas covers']==2
print('PASS independent compact physical exclusions of all six carrier orbits',dict(C),flush=True)
