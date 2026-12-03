"""128 possible residue classes when four top forms share a primitive and the split is one step.
Keeps the genuine sixth, half-denominator, column. Tests all four binary cubic coefficients."""
from itertools import combinations,product
from collections import Counter
N=6
def q(s,j=-1):return sum(s[i]*s[k] for i,k in combinations(range(N),2) if i!=j and k!=j)
def e3(s):return sum(i*j*k for i,j,k in combinations(s,3))
def e3b(c,k):return (e3(c),sum(k[j]*q(c,j)for j in range(N)),sum(c[j]*q(k,j)for j in range(N)),e3(k))
def hit(s,i,j):return sum(s)-s[i]-s[j]
def solve(C,K,j,mod=4):
 a,b,d,e=q(C,1),q(C,3),q(K,1),q(K,3);iv=pow(a*e-b*d,-1,mod);u,v=-q(C,j),-q(K,j)
 return (e*u-b*v)*iv%mod,(a*v-d*u)*iv%mod
def mixed(C,K,T,mod=4):
 b,p=solve(C,K,4,mod);B,P=solve(C,K,5,mod)
 x=[0,b,0,p,1,0];z=[0,B,0,P,0,1]
 return sum(hit(T,i,j)*(x[i]*z[j]+x[j]*z[i])for i,j in combinations(range(N),2))%mod
def run():
 d=Counter()
 for c2,c3,c4,c5,k2,k4,k5 in product([1,3],[1,3],[1,3],[0,2],[0,2],[1,3],[0,2]):
  C=(1,c2,c3,c4,c5,0);K=(0,k2,1,k4,k5,0);I=sum(C)*sum(K)-sum(i*j for i,j in zip(C,K))
  if (1+c2+c5)%4 or any(i%4 for i in e3b(C,K)):continue
  assert mixed(C,K,C)==mixed(C,K,K)==0
  if I%4==0:assert c5==2
  d[I%4,c5]+=1
 print('PASS: 128 candidate slope settings, surviving (I mod4,C5 mod4) counts:',sorted(d.items()))
if __name__=='__main__':run()
