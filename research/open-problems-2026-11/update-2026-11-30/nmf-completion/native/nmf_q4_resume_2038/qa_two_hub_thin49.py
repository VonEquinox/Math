from paired_tree_marking import marked
from random import Random
r=Random(29111912);ct=blocks=prior=0
for it in range(1800):
 q=r.randrange(4,12);n=r.randrange(4,11);E=[r.getrandbits(q)for i in range(n)];P=[w&r.getrandbits(q)for w in E];E[0]=3;P[0]=1;u,y=1,2;E[u]=(E[u]|1)&~2;P[u]&=~3;E[y]=(E[y]|2)&~1;P[y]=(P[y]|2)&~1
 D=[d for d in range(3,n)if not P[d]&(E[u]^P[u])]
 H=[(0,2),(2,1),*[(1,j+3)for j,d in enumerate(D)]];pick=[0,u,y,*D]
 b=marked([E[d]for d in pick],[P[d]for d in pick],H)
 A=P[u]
 for d in range(n):
  if d==u or P[d]&(E[u]^P[u]):continue
  g=E[u]&P[d];A&=E[d]&(~P[d]|(~g if g.bit_count()==1 else -1))
 ans=A&(E[y]^P[y]);assert bool(ans)==bool(b),(E,P,H,D,b,A)
 ct+=1;blocks+=not ans;prior+=bool(A)and not ans
print('PASS true double-hub anchored capacity vs all dual marking states',ct,'universal',blocks,'where old critical target u survived',prior)
