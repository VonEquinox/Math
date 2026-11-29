from pathlib import Path
from itertools import permutations
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
def co(n,k):
 if k==1:yield(n,);return
 for j in range(n+1):
  for s in co(n-j,k-1):yield(j,*s)
p=Path(__file__).resolve().parent;C=[tuple(1-i for i in z)for z in co(3,5)];A=Matrix([[int(sum(c[i]for i in range(5)if s>>i&1)==1)for c in C]for s in range(1,16)]);B=hermite_normal_form(A);I=B.inv()*A
assert len(C)==35 and B.rows==B.cols==15 and all(x.is_Integer for x in I)and B*I==A
with (p/'four_unit_data.txt').open('w')as f:
 for j,c in enumerate(C):
  v=sum(int(A[i,j])<<(4*i)for i in range(15));q=sum((int(I[i,j])%2)<<i for i in range(15));print(v,q,*c,file=f)
 for pi in permutations(range(5)):
  tr=[]
  for S in range(1,16):
   s=sum(1<<pi[i]for i in range(5)if S>>i&1);tr.append(min(s,31^s)-1)
  assert sorted(tr)==list(range(15));print(*tr,file=f)
print('det',B.det(),'native positive columns',len(C),'projective permutations',120)
