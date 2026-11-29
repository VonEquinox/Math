'''Independent of absorbing the carry into an unbounded last axis: builds the original delayed functions z^t b_1^{beta_1}...b_d^{beta_d} with all beta_i<=N. Tests their first M native Taylor rows directly.'''
from math import comb
from itertools import product
p=1000000007
def mul(a,b):return [sum(a[j]*b[i-j] for j in range(i+1))%p for i in range(len(a))]
def inverse(f,n):
 # Newton-free formal series recurrence P(b)=s z: P=y+sum_{j>=2}p_j y^j; coefficient t of powers j>=2 depends only on b_1..b_{t-1}.
 u,s=f;P=[0,1]
 for a in u:P=[(P[i] if i<len(P) else 0)-(a*P[i-1] if i>0 else 0) for i in range(len(P)+1)]
 b=[0,s]+[0]*(n-1); powers=[[0]*(n+1) for _ in range(len(P))];powers[0][0]=1; powers[1][1]=s
 for t in range(2,n+1):
  for j in range(2,len(P)):
   powers[j][t]=sum(b[v]*powers[j-1][t-v] for v in range(1,t))%p
  b[t]=powers[1][t]=-sum(P[j]*powers[j][t] for j in range(2,len(P)))%p
 return b

def rank(A):
 A=[r[:] for r in A]; n=len(A)
 for j in range(n):
  z=next((i for i in range(j,n) if A[i][j]),None)
  if z is None:return j
  A[j],A[z]=A[z],A[j];g=pow(A[j][j],-1,p)
  for i in range(j+1,n):
   if not A[i][j]:continue
   u=A[i][j]*g%p;A[i]=[(a-u*b)%p for a,b in zip(A[i],A[j])]
 return n
def run(d,N,r):
 orig=[(t,b) for b in product(range(N+1),repeat=d) for t in range((r-sum(b))//(N+1)+1) if t or any(b)]; M=len(orig)
 alt=sum(max(0,r+1-sum(b)) for b in product(range(N+1),repeat=d-1))-1; assert M==alt
 Bs=[inverse(([1+i+4*j+j*j for j in range(N)],19+i*7+i*i*5),M) for i in range(d)];one=[1]+[0]*M
 pw=[]
 for B in Bs:
  a=[one]
  for j in range(N):a.append(mul(a[-1],B))
  pw.append(a)
 rows=[]
 for t,b in orig:
  v=one
  for i,j in enumerate(b):
   if j:v=mul(v,pw[i][j])
  rows.append(([0]*t+v)[1:M+1]);
 assert rank(rows)==M,(d,N,r,M)
 return M
cases=[(d,N,r) for d,N,R in [(1,1,10),(1,2,9),(2,1,11),(2,2,9),(2,3,8),(3,1,10),(3,2,6),(3,3,5),(4,1,7),(4,2,5),(5,1,4)] for r in range(1,R+1)]
a=[run(*v) for v in cases];print('PASS',len(cases),'original DELAYED full Taylor minors; d<=5, N<=3, r<=11, maximum matrix order',max(a))
