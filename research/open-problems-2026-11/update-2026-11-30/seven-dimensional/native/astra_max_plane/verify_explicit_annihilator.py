"""Independent univariate finite-field expansion at integer directions; the separate
written differential proof supplies polynomiality in y for arbitrary dimensions."""
import itertools,math,random

def confirm(n,c,p):
 cuts=[(s,l)for s in range(2**n)for l in range(n+c)if 2*l<s.bit_count()+c-2]
 u=1+max(l for s,l in cuts);sets=sorted({s for s,l in cuts});N=u*sum(n**j for j in range(len(sets)))
 assert p>N+1;L=N
 def mul(a,b):return [sum(a[j]*b[i-j]for j in range(i+1))%p for i in range(L+1)]
 def inv(a):
  ret=[1]
  for i in range(1,L+1):ret.append(-sum(a[j]*ret[i-j]for j in range(1,i+1))%p)
  return ret
 def power(a,t):
  b=[1]+[0]*L
  while t:
   if t&1:b=mul(b,a)
   a=mul(a,a);t>>=1
  return b
 for v in itertools.islice(itertools.product(range(2,7),repeat=n),11):
  f=[[1]+[0]*L];P=f[0]
  for h in v:P=mul(P,[1,-4*h]+[0]*(L-1))
  for s in range(1,2**n):
   b=s&-s;eta=v[b.bit_length()-1];F=[math.comb(2*t,t)*pow(eta,t,p)%p for t in range(L+1)]
   f.append(mul(F,f[s^b]))
  ops=[];a=0;w=u
  for s in sets:
   seq=[math.prod(j-t for t in range(a,a+w))%p for j in range(L+1)]
   ops.append((inv(f[s]),seq,mul(power(P,w),f[s])));a+=w;w*=n
  def op(ir):
   for left,seq,right in ops:ir=mul(right,[a*b%p for a,b in zip(mul(left,ir),seq)])
   return ir
  raws=[]
  for j in range(L+1):
   x=[0]*(L+1);x[L-j]=1;raws.append(op(x)[L])
  assert raws[0]==math.factorial(N)%p
  W=[j*pow(raws[0],-1,p)%p for j in raws]
  for s,l in cuts:
   assert mul(W,f[s])[L-l]==0
  assert W[0]==1
 print('PASS n,c,first k,number of active subsets',n,c,N+1,len(sets))
if __name__=='__main__':confirm(2,1,101);confirm(2,2,101);confirm(3,1,101)
