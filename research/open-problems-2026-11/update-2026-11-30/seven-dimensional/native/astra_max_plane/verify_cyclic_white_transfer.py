"""Independent exact Q native-axis moment matrices versus transfer polynomial dimension."""
from fractions import Fraction as Q
from math import prod
from random import Random

def rank(A):
 piv={}
 for aa in A:
  a=list(map(Q,aa))
  for i in range(len(a)):
   if not a[i]:continue
   if i in piv:
    q=a[i];v=piv[i];a[i:]=[x-q*y for x,y in zip(a[i:],v[i:])]
   else:
    v=a[i];a[i:]=[x/v for x in a[i:]];piv[i]=a;break
 return len(piv)

def verify(q,k,t):
 E=[(j,i) for j in range(q) for i in range(k-t[j]+1)];A=[]
 for h in range(k):
  for j in range(1,q):A.append([((e==j)-(e==0))*(q*i+e)**h for e,i in E]);
 N=[x-1 for x in t];K=sum(N);dim=max(0,k-K);rr=rank(A)
 assert len(E)-rr==dim and rank(A+[[1]*len(E)])-rr==(dim>0),(q,k,t,dim)
 if k==K+1 and K:
  a=Q(q*(K*K-sum(x*x for x in N))+2*sum(j*x for j,x in enumerate(N)),2*K)
  assert rank(A+[[q*i+j-a for j,i in E]])==rr
 return k==K+1
if __name__=='__main__':
 gen=Random(736158);cases=ends=0
 for q in range(2,7):
  for k in range(2,8):
   for t in ([[1]*q,[k]*q]+[gen.choices(range(1,k+1),k=q) for _ in range(2)]):
    cases+=1;ends+=verify(q,k,t)
   a=[1]*q
   for _ in range(k-1):a[gen.randrange(q)]+=1
   cases+=1;ends+=verify(q,k,a)
 print('independent native moment ranks, dimensions, nonzero white tests:',cases,'with',ends,'endpoint first-moment tests: PASS')
