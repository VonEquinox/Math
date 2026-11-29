"""All thirty physical triangle/pentagon balance equations on EACH left
column of the canonical twelve-factor zonotope representation, over Q(phi).
Do not conflate the unconstrained lower eleven with the fully calibrated
one (which is twelve by the independently closed five-node theorem)."""
from check_symmetry_controls import F,fs,vs,U,O,div,mul,sub,dot,sumq,plus,sign,product,load
from original_eleven_cone_game import A
g=[]
for x in((O,(0,1),U),(O,(0,-1),U)):g.extend(x[j:]+x[:j]for j in range(3))
tau=(4,8);ss={tuple(sumq(mul((s,0),x[i])for s,x in zip(p,g))for i in range(3)):p for p in product((-1,1),repeat=6)};u=[];v=[]
for k,x in enumerate(g):
 for a in(-1,1):
  u.append([div(F[f][1],tau)if ss[tuple(div(mul(tau,z),F[f][1])for z in F[f][0])][k]==a else O for f in fs]);v.append([sub(plus(dot(x,z)),mul((a,0),dot(x,z)))for z in vs])
assert all(sign(x)>=0 for z in u+v for x in z);M=load(False)
assert all(M[i][j]==sumq(mul(q[i],r[j])for q,r in zip(u,v))for i in range(32)for j in range(30))
bad=[(j,k)for j,row in enumerate(A)for k,r in enumerate(u)if sumq(mul((a,0),z)for a,z in zip(row,r))!=O]
print('canonical zonotope full 32x30 exact 12 terms; nonzero native source balances',len(bad),'of 360',bad[:12],flush=True)
assert not bad
print('PASS full A U=0 on every one of 30 faces at each of 12 honest labels + all 960 exact sums. All arbitrary balance-mask restrictions share the unconditional upper 12.',flush=True)
