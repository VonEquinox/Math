"""Exact two largest proper cut-contained weights, and the coupled two-raw-row branch."""
from fractions import Fraction as F
from math import comb
from collections import Counter
from seven19_promotion_joint_capacity import CUT,cube,sig,types,six_values,walsh,mask
from itertools import permutations,combinations
def count(t,r,k):
 return sum((F(comb(r,j)*comb(t-r,j-k),(t+1)*comb(t,2*j-k)) for j in range(r+1) if 0<=j-k<=t-r),F(0))
def critical():
 cap=[]
 for t in range(3,7):
  res={(r,k):count(t,r,k)for r in range(t+1)for k in range(-(t-r),r+1)};m=max(res.values());cap.append(m);print(t,m,[q for q,w in res.items()if w==m],flush=True)
 assert max(cap)==F(8,15) and cap[1]==F(8,15)
 equal=(1,1,-1,-1,0,0);a=(0,1);X=(2,3,4,5,6,7)
 C=CUT[a];S=sum(1<<j for j in range(1,128)if (C>>j&1)and sum(c*((j>>i)&1)for i,c in zip(X,equal))==0)
 E=sig(S);assert sum(v*c for v,c in zip((60,10,4,3),E))==224
 print('sharp second-weight raw cut formula',E)
def modes():
 W=CUT[0,1]&CUT[0,2];V=CUT[0,1]&~CUT[2,3]
 print('two raw exceptional physical rows',sig(W),sig(V))
 M=six_values();all_=types();A=[(t,d)for t,x,d in all_ if t!=(1,1,1,1,1,1)]
 P=[sum(1<<j for j in q)for q in combinations(range(8),4)]
 for p in (6,7):
  D=[a-b-c-p*z for a,b,c,z in zip([56,196,393,246,-7],sig(W),sig(V),[2,12,30,20,0])];M0=[]
  def walk(j,k,z,u):
   if j==len(A)-1:
    if z==[k*b for b in A[j][1]]:M0.append(u+(k,))
    return
   for v in range(k+1):
    if min(z[:4])<0:break
    walk(j+1,k-v,[a-b*v for a,b in zip(z,A[j][1])],u+(v,))
  walk(0,17-p,D,());print('W+E count',p,len(M0))
  for v in M0:
   B={k:w for (k,d),w in zip(A,v)if w};print('  TYPES',B)
   g={t:7+min(M[t])+sum((k-(t==b))*max(M[b])for b,k in B.items())for t in B}
   print('  U6',g)
if __name__=='__main__':critical();modes()
