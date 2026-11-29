from pathlib import Path
from itertools import combinations,combinations_with_replacement,permutations
from collections import Counter,defaultdict
from functools import reduce
from math import gcd,lcm
import sys,json,itertools
p=Path(__file__).resolve().parent;I=tuple(range(7));q=(0,1);A=(0,1);B=(2,3,4,5,6);GG=[i+j for i in permutations(A)for j in permutations(B)];S=[(i,)for i in I]+list(combinations(I,2))+list(combinations(I,3));P0=list(combinations(I,2));T0=list(combinations(I,3));R=sorted({tuple(1-t.count(i)for i in I)for t in combinations_with_replacement(I,5)});idx={r:i for i,r in enumerate(R)};TY=[(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,)*5];typ=lambda r:TY.index(tuple(sorted([1-x for x in r if x!=1],reverse=True)))
def tv(H,j,K):
 Q=P0 if j==2 else T0;nidx={t:i for i,t in enumerate(Q)};pool=set(Q);O=[]
 while pool:
  t=min(pool);orb={tuple(sorted(g[i]for i in t))for g in H};pool-=orb
  if t==q:continue
  G=[g for g in H if tuple(sorted(g[i]for i in t))==t];M=[]
  for E in(set(t),set(I)-set(t)):
   z=set(E);ls=[]
   while z:
    u=min(z);w={g[u]for g in G};z-=w;ls.append(len(w))
   M.append(reduce(gcd,ls))
  m=lcm(*M);O.append((list(nidx[x]for x in orb),(-13)%m,m))
 out=[];v=[0]*len(Q)
 def rec(x,left):
  if x==len(O):
   if not left:out.append(tuple(v))
   return
  B,n,m=O[x]
  for k in range(n,left//len(B)+1,m):
   for i in B:v[i]=k
   rec(x+1,left-k*len(B))
 rec(0,K);return out
def ro(H):
 pool=set(range(462));L=[[]for _ in range(7)]
 while pool:
  k=min(pool);O=sorted({idx[tuple(R[k][g[i]]for i in I)]for g in H});pool-=set(O);L[typ(R[k])].append(O)
 return L
def Ncfg(O,k):
 d=[1]+[0]*k
 for u in O:
  for j in range(len(u),k+1):d[j]+=d[j-len(u)]
 return d[-1]
groups=[[0,1,2,3,4,5,120,121,122,123,124,125],[0,1,30,31,48,49,120,121,150,151,168,169]]
params=[(891,3,13,1,2,0,3,[0,1,2,3,4,5]),(840,1,17,0,2,0,5,[0,2,3,4])]
if __name__=='__main__':
 for g,(id,P,T,a,b,c,e,Ds)in zip(groups,params):
  G=[GG[j]for j in g];C=ro(G);ps=tv(G,2,P);ts=tv(G,3,T);print('group',id,'native labelled invariant exact-array options',len(ps),len(ts))
  for d in Ds:print(d,[Ncfg(C[j],n)for j,n in enumerate((a,b,c,d,e))])

