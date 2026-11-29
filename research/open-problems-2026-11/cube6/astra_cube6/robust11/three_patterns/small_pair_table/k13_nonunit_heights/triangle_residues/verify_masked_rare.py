from itertools import product,combinations,permutations
from random import Random
from collections import Counter
rng=Random(271828);ct=0
def chk(U,H,b,brute=False):
 n=len(U);W={0};O=sum((1<<i)for i,u in enumerate(U)if u>0 and u%2)
 for t in H:W.update(x|t for x in list(W))
 F={s:sum((t&s)==t for t in H)-sum(max(0,u)//2 for i,u in enumerate(U)if s>>i&1)for s in W};D=sum(max(-u,0)for u in U)
 a=D+max(F[x]+F[y]-(O&y).bit_count()for x in W for y in W if x&y==y)
 native=min(sum(max(0,2*z.count(i)-u)for i,u in enumerate(U))for z in product(*[[i for i in range(n)if t>>i&1]for t in H]));assert a==native
 if brute:
  st={tuple(2*z.count(i)+y.count(i) for i in range(n))for z in product(*[[i for i in range(n)if t>>i&1]for t in H])for y in product(range(n),repeat=b)}
  for c in range(4):
   assert (U in st)==(a<=c and not(b==0 and c==1 and a==0))
   st={tuple(v+d for v,d in zip(u,T))for u in st for T in delta[n]}
 return a
delta={n:[tuple((k==i)-(k==j)for k in range(n))for i,j in permutations(range(n),2)]for n in range(3,8)}
for n in (3,4,5,6,7):
 for it in range(350):
  e=rng.randrange(5);b=rng.randrange(4);U=[0]*n
  for j in range(b+2*e):U[rng.randrange(n)]+=1
  for j in range(rng.randrange(6)):
   i,k=rng.sample(range(n),2);U[i]+=1;U[k]-=1
  H=[rng.randrange(1,1<<n)for j in range(e)];chk(tuple(U),H,b,brute=(it<4 and n<=5));ct+=1
 print('PASS mask assignments vs nested pair price',n,'labels 350 deterministic independent cases',flush=True)
A=(1,1,0,3,1,-1,0);H=(49,100);assert chk(A,H,1)==4
print('PASS 1750 complete per-mask minima + exact arc lengths n=3..5 and true 3-label strict two-level price 4 vs 3')
