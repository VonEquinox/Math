"""Exact nonnegative fiber vertices for all 32 rows of the 11-by-28 right factor. Can the two omitted columns be restored by modifying the left factor alone?"""
from lift_axial import *
from itertools import combinations
from collections import Counter
from construct_ico import neg

def E(a):return [list(q) for q in a]
def ref(a):
 a=E(a);n=len(a);m=len(a[0]);piv=[];i=0
 for j in range(m):
  k=next((u for u in range(i,n) if a[u][j]!=O),None)
  if k is None:continue
  a[i],a[k]=a[k],a[i];v=a[i][j];a[i]=[div(z,v) for z in a[i]]
  for l in range(n):
   if l==i or a[l][j]==O:continue
   v=a[l][j];a[l]=[sub(x,mul(v,y)) for x,y in zip(a[l],a[i])]
  piv.append(j);i+=1
  if i==n:break
 return piv,a

def solve():
 S,J,F=run();VV=[b for a,b in F];cols,_=ref(VV);m=len(cols);assert m==8
 orig=json.loads((here/'full_minus_antipodes_11.json').read_text());miss=orig['missing_original_columns'];tar=[[S[i][J[j]] for i in range(32)]for j in cols];solutions=[set()for _ in range(32)]
 for subset in combinations(range(11),m):
  mat=[[VV[l][j] for l in subset]+r for j,r in zip(cols,tar)];piv,red=ref(mat)
  if piv[:m]!=list(range(m)):continue
  for i in range(32):
   z=tuple(red[h][m+i]for h in range(m));
   if not all(sign(v)>=0 for v in z):continue
   out=[O]*11
   for j,v in zip(subset,z):out[j]=v
   solutions[i].add(tuple(out))
 assert all(solutions);print('numbers of vertices per row-fiber',Counter(map(len,solutions)),flush=True)
 for j in miss:
  I=[i for i in range(32) if S[i][j]==O];T=[l for l in range(11) if all(any(p[l]==O for p in solutions[i]) for i in I)];RI=[i for i in range(32) if len(solutions[i])==1];M=[[next(iter(solutions[i]))[l] for l in T]for i in RI];old=matrix_rank(M);new=matrix_rank([q+[S[i][j]]for i,q in zip(RI,M)]);print('column',j,'individually admissible labels',T,'rigid rows',RI,'exact rank/augmented',old,new,flush=True)
 print('complete bases',len(list(combinations(range(11),m))),flush=True)
if __name__=='__main__':solve()
