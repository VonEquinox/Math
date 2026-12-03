"""§155 boundary: include the actual K6=0 or 4 mod8, not just a zero."""
from verify_six_five_common_cross import *
from itertools import product
from collections import Counter
def stats(C,K,i):
 b,p=solve(C,K,i,4); a0,a1,d0,d1=q(C,1),q(C,3),q(K,1),q(K,3)
 iv=pow(a0*d1-a1*d0,-1,4);z,w=(q(C)*d1-a1*q(K))*iv%4,(a0*q(K)-q(C)*d0)*iv%4
 assert (z,w)==(1,1)
 def calc(T):
  eta=lambda j:sum(T)-T[j];rho=(eta(1)*b+eta(3)*p+eta(i))%4
  L=(rho-hit(T,1,3)*(b*w+p*z)-hit(T,1,i)*z-hit(T,3,i)*w)%4
  an=[0,b,0,p,0,0];an[i]=1;al=sum(hit(T,j,k)*an[j]*an[k]for j,k in combinations(range(6),2))%4
  return rho,L,al
 return calc(C),calc(K)
def run():
 for g in (1,3):
  nev=0;out=Counter()
  for c2,c3,c4,c5,k2,k4,k5,k6 in product((1,5),(g,g+4),(g,g+4),(2,6),range(0,8,2),range(1,8,2),range(0,8,2),(0,4)):
   nev+=1; C=(1,c2,c3,c4,c5,0);K=(0,k2,1,k4,k5,k6)
   I=sum(C)*sum(K)-sum(i*j for i,j in zip(C,K))
   if I%4 or any(x%8 for x in e3b(C,K)):continue
   rr=I//4%2
   (rc5,lc5,ac5),(rk5,lk5,ak5)=stats(C,K,4)
   (rc,lc,ac),(rk,lk,ak)=stats(C,K,5)
   assert not mixed(C,K,C)%4 and not mixed(C,K,K)%4
   assert (lc5,lk5)==(0,0)
   assert ac5==2 and ac==2 and rc5%2==rc%2==0 and rk5%2==rk%2==1
   assert rc5==(2 if g==1 else 0) and rc==(0 if g==1 else 2)
   assert lc%2==lk%2==0
   ep=((lk-rr*lc)//2)%2;al=(ak-rr*ac)%4
   assert (ep,al) in ((0,0),(1,2))
   out[ep,al]+=1
  print('PASS: g=',g,' exhaustive mod8 settings=',nev,' survivors (epsilon,alpha mod4)=',dict(sorted(out.items())))
if __name__=='__main__':run()
