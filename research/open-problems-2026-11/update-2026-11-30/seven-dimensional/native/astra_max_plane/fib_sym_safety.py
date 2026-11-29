"""Integer-only uniform sufficient margin; sieve and F_{2m+1}, no floating point."""
from math import isqrt
def audit(B):
 prime=bytearray([1])*(B+1);prime[:2]=bytes([0,0])
 for i in range(2,isqrt(B)+1):
  if prime[i]:prime[i*i::i]=bytes((B-i*i)//i+1)
 pp=[0]*(B+1)
 for i in range(2,B+1):
  if prime[i]:
   z=i
   while z<=B:pp[z]=i;z*=i
 L=1;u,v=1,1;bad=[]
 for N in range(2,B+1):
  # before testing N, u=F_{2(N-2)+1}, L=lcm through N-1
  if pp[N-1]:L*=pp[N-1]
  if pp[N] and L<pp[N]*(N-1)*(u+1):bad.append(N)
  u,v=u+v,u+2*v
 print('tested to',B,'failing prime powers',len(bad),bad)
 return bad
if __name__=='__main__':
 import sys
 audit(int(sys.argv[1])if len(sys.argv)>1 else 65538)
