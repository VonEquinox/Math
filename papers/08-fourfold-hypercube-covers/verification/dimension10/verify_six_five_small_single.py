"""Eight mod-4 long-slope cases for the single true pivot u=1.
Computes q and z as F2 polynomial coefficient arrays, not functions on points."""
from itertools import product,combinations
def put(dic,key,z):dic[key]=dic.get(key,0)+z
def calc(C):
 freq=lambda j:sum(C[i]*C[k]for i,k in combinations(set(range(6))-{j},2))
 R=[[0]*4,[1,0,0,0],[0,1,0,0],[(-freq(j)*pow(freq(3),-1,4))%4 for j in (1,2,4,5)],[0,0,1,0],[0,0,0,1]]
 Q={};Z={}
 for i,j in combinations(range(6),2):
  for a,b in product(range(4),repeat=2):put(Q,tuple(sorted((a,b))),(sum(C)-C[i]-C[j])*R[i][a]*R[j][b])
 for i in range(6):
  for j in range(4):put(Z,(j,),(sum(C)-C[i])*R[i][j])
 assert all(not v%2 for v in [*Q.values(),*Z.values()])
 return {k for k,v in Q.items()if (v//2)%2},{k for k,v in Z.items()if (v//2)%2}
for c2,c3,c4,c5 in product((1,3),(1,3),(1,3),(0,2)):
 C=(1,c2,c3,c4,c5,0)
 if sum(C[:4])%4:continue
 q,z=calc(C);assert ((2,2) in q and (3,3) in q and not (2,3) in q)
 assert all(((i,2) in q)==((i,3) in q)for i in (0,1))
 if c5==0:assert (2,)in z and (3,)in z
 if c5==2:
  L={i for i in (0,1)if (i,2)in q}
  qq={(2,2),(3,3)} | {(i,i)for i in L} | {(i,j)for i in L for j in (2,3)}
  assert q==qq,(C,q,L)
 print('C2345',C[1:5],'q',sorted(q),'z',sorted(z))
