#!/usr/bin/env python3
"""An exact 23-observation certificate. No solver/network/float. Counts all labeled tree components of size 2–5 by Prüfer codes, independently of the initial candidate generator."""
from itertools import combinations,product
from fractions import Fraction
from collections import Counter
M=[
 [0,0,None,0,None,1,8],
 [0,1,0,None,0,None,8],
 [1,8,None,512,64,None,0],
 [None,None,1,8,64,0,512],
 [8,None,None,1,0,None,None],
]
V=[[0,0,0,0,0,1,8],[0,1,0,505,0,0,0],[1,7,1,7,64,0,0],[8,0,0,1,0,0,512]]
W=[[0,0,0,0,1],[0,0,0,5,0],[0,0,4,5,1],[6,0,0,0,0],[0,7,0,0,0],[0,0,4,5,0],[0,0,0,4,0],[0,0,1,0,0],[0,2,0,0,0],[0,0,5,7,0],[0,0,4,0,1]]
PATH=tuple((i,i+1)for i in range(4))
ALT_EDGES=[(1,3),(1,0),(3,2),(3,4)]
ALT_V=[[0,1,0,1,0,0,1],[0,0,0,0,0,1,1],[1,1,1,1,1,0,0],[1,1,1,1,0,0,1]]
def fixture(E,V):
 return [[sum(v[j]for e,v in zip(E,V)if i in e)for j in range(7)]for i in range(5)]
def tree(S,word):
 d=Counter(word);space=set(S);E=[]
 for u in word:
  v=min(x for x in space if not d[x]);E.append(tuple(sorted((u,v))));space.remove(v);d[u]-=1
 E.append(tuple(sorted(space)));return tuple(sorted(E))
def local(k,h,j,t,numeric):
 if j==0:return True
 a=M[h][j-1]
 if a is None:return False
 if a==0:return True
 return bool(t) and t!=j and (not numeric or M[h][t-1]>a)
def dual(E,z):
 S=sorted({v for a in E for v in a});active=[a for a in S if z[a]]
 if not active:return False
 Y=[[0]*7 for _ in M]
 for a in active:
  assert M[a][z[a]-1]>0;Y[a][z[a]-1]=-1
 for a,b in [*E,*[(b,a)for a,b in E]]:
  m,t=z[a],z[b]
  if not local(a,b,m,t,True):return False
  if m and M[b][m-1]>0:
   assert Y[b][m-1]>=0;Y[b][m-1]=1
 for a,b in E:
  for j in range(7):
   if M[a][j]!=0 and M[b][j]!=0:assert Y[a][j]+Y[b][j]>=0
 for a in S:
  dot=sum(x*y for x,y in zip(M[a],Y[a])if x is not None)
  assert (dot<0 if z[a] else dot==0),(E,z,a,dot)
 return True
def main():
 F=fixture(PATH,V);assert sum(a is not None for r in M for a in r)==23 and all(a is None or a==b for r,s in zip(M,F)for a,b in zip(r,s))
 # 0-based positive fooling slots.
 mark=[(0,5),(1,1),(3,4),(4,0)]
 assert all(M[i][c]>0 for i,c in mark)and all(M[i][d]==0 or M[j][c]==0 for(i,c),(j,d)in combinations(mark,2))
 # Independent Prüfer generation, no materialize all merely “center/leaf” parameterizations.
 tt={tree(S,h)for k in range(2,6)for S in combinations(range(5),k)for h in product(S,repeat=k-2)}
 assert len(tt)==245 and PATH in tt
 left=set(tt)-{PATH};block=[]
 for z in W:
  hit={e for e in left if dual(e,z)};block.append(len(hit));left-=hit
 assert not left and sum(block)==244
 D=[[0]+[j+1 for j in range(7)if M[i][j] is not None and M[i][j]>0]for i in range(5)]
 n=0
 for z in product(*D):
  if not any(z):continue
  assert not all(local(a,b,z[a],z[b],False)and local(b,a,z[b],z[a],False)for a,b in PATH);n+=1
 H=fixture(ALT_EDGES,ALT_V);assert all(a is None or bool(a)==bool(b)for r,s in zip(M,H)for a,b in zip(r,s))
 print('PASS rank four; exact 245 labelled trees, 244 numeric Farkas exclusions; blocks',block)
 print('PASS 674 possible nonempty raw markings on long path all impossible:',n)
 print('PASS same sign observations admit a different diameter-3 exact tree at alternative amplitudes')
if __name__=='__main__':main()
