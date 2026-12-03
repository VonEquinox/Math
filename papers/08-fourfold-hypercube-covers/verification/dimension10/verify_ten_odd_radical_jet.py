"""Reconstruct the three contradictory physical-jet equalities on the ten-dimensional puncture."""
from itertools import combinations
def span(B):
 S=[0]
 for b in B:S +=[q^b for q in S]
 return S
A=[sum(((x>>i)&1)<<x for x in range(16)) for i in range(4)]
C=A+[a&b for a,b in combinations(A,2)]
P=span(C);D=sum(1<<x for x in range(16)if x.bit_count() in (2,3))
I={p&D:p for p in P}
assert len(I)==len(P)==1024
def par(a):return a.bit_count()&1
rows=[]
for i,j,k in [(0,4,9),(0,5,8),(3,4,5)]:
 x,y,z=(C[t]for t in(i,j,k));b=par(x&y&z)^par(I[x&y&D]&z)^par(I[x&z&D]&y)
 m=(par(y&z)<<(24+i))^sum(par(x&a&z)<<(4*(j-4)+l)for l,a in enumerate(A))^sum(par(x&a&y)<<(4*(k-4)+l)for l,a in enumerate(A))
 print((i,j,k),[h for h in range(28)if m>>h&1],b);rows.append((m,b))
assert rows[0][0]^rows[1][0]^rows[2][0]==0 and rows[0][1]^rows[1][1]^rows[2][1]==1
print('PASS ten-dimensional all-odd branch: three equalities XOR to 0=1.')
