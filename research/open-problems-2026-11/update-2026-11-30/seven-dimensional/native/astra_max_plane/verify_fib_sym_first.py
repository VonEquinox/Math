#!/usr/bin/env python3
"""Standard library, integer only. Check the finite bridge using actual saturated uniform FULL-S_N orbit counts."""
from pathlib import Path
from math import comb,lcm,isqrt,factorial,prod
from collections import Counter
import json
def small_bridge():
 B=65537;prime=bytearray(b'\x01')*(B+1);prime[:2]=b'\x00\x00'
 for q in range(2,isqrt(B)+1):
  if prime[q]:prime[q*q::q]=bytes((B-q*q)//q+1)
 powers={}
 for p in range(2,B+1):
  if prime[p]:
   v=p
   while v<=B:powers[v]=p;v*=p
 L=1;odd,even=1,1;out={}
 for N in range(2,B+1):
  L*=powers.get(N-1,1)
  if N in powers and L < powers[N]*(N-1)*(odd+1):out[N]=(N*L//powers[N],L)
  odd,even=odd+even,odd+2*even
 return out
def special_11(K,O):
 N=11;size=0;Y=[0]*(N//2)
 for b,z in O:
  assert z>0 and all(type(i)is int and i>0 for i in b)and sum(b)==9
  v=[1-i for i in b]+[1]*(N-len(b));cnt=Counter(v);s=factorial(N)//prod(factorial(h)for h in cnt.values());size+=s*z
  for t in range(1,len(Y)+1):
   h=0
   for S in range(1<<N):
    if S.bit_count()==t and sum(e for i,e in enumerate(v)if S>>i&1)==1:h+=1
   assert (s*h)%comb(N,t)==0;Y[t-1]+=s*h//comb(N,t)*z
 assert Y==[K]*len(Y);return size
def check(folder):
 R=Path(folder);ns=small_bridge();assert len(ns)==94 and max(ns)==593;nstar=nother=0
 for N,(K,L)in ns.items():
  obj=json.loads((R/('fib_sym_first_N%03d.json'%N)).read_text());assert obj['N']==N and obj['K']==K==lcm(*(t*(N-t)for t in range(1,N)))
  if 'orbits'in obj:
   assert N==11 and special_11(K,obj['orbits'])==7381;nother+=1;continue
  v=obj['pair_and_star'];m=N-2;assert len(v)==max(1,m)and all(type(z)is int and z>=0 for z in v)
  # Generate all binomial values by addition instead of get-analytic-profile, interpolation, or integer programming.
  pas=[[1]]
  for t in range(1,m+1):pas.append([1]+[a+b for a,b in zip(pas[-1],pas[-1][1:])]+[1])
  total=comb(N,2)*v[0]+sum(z*N*comb(N-1,j+1)for j,z in enumerate(v[1:],2))
  assert sum(K//i for i in range(1,N))==total
  for t in range(1,N//2+1):
   x=t-1;h=v[0]
   for j,z in enumerate(v[1:],2):h+=z*((pas[x][j]if j<=x else 0)+(pas[m-x][j]if j<=m-x else 0))
   assert h*t*(N-t)==K, (N,t)
  nstar+=1
 print(f'Exact finite bridge: {len(ns)} prime powers, max {max(ns)}, {nstar} pair/one-star, {nother} explicitly multinomial including two-negative; all layer counts EXACTLY K_N. Every N=2..65537 covered, and analytic tail beyond.')
if __name__=='__main__':check(Path(__file__).parent/'certificate_examples')
