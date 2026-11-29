"""Even complete signed scalar-projection testing for ALL real directions does not guarantee a single common native vector-valued shape. The actual regular target rows are used, with 12 genuine nonzero directions, six in a K4 and three full antiparallel pairs transverse. No statement that this local prescription arises from a width-eleven extension is needed or asserted."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import json,math,functools
P=Path(__file__).resolve().parent
def main():
 edge=list(map(tuple,json.load((P/'ten_nine/k6Native.json').open())['edge']));H=json.load((P.parent/'ico_mining/ico_exact.json').open())['facets'];A=[[int(j in f)*(1 if len(f)==3 else -1)for f in H]for j in range(30)];B=[[int(u==i)-int(v==i)for i in range(6)]for u,v in edge];assert all(sum(x)==0 for x in A);assert all(sum(A[j][l]*B[j][i]for j in range(30))==0 for l in range(32)for i in range(6));base={(0,1):(1,0,0),(0,2):(0,1,0),(1,2):(2,3,0),(0,3):(-1,-1,0),(1,3):(-1,-3,0),(2,3):(2,4,0)}
 for i in (0,1,2):base[i,4]=(0,0,1);base[4,i]=(0,0,1)
 assert len(base)==12;bad=base|{(2,3):(20,41,0)};v=list(base);old=[base[e]for e in v];new=[bad[e]for e in v]
 def op(vectors):
  return [[(int(u==j)-int(w==j))*z[k]for(u,w),z in zip(v,vectors)]for j in range(6)for k in range(3)]
 def rank(a):
  A=[list(map(F,v))for v in a];r=0
  for c in range(len(A[0])):
   k=next((k for k in range(r,len(A))if A[k][c]),None)
   if k is None:continue
   A[r],A[k]=A[k],A[r];z=A[r][c];A[r]=[t/z for t in A[r]]
   for j in range(len(A)):
    if j==r:continue
    z=A[j][c];A[j]=[x-z*y for x,y in zip(A[j],A[r])]
   r+=1
  return r
 assert all(sum(l)==0 for l in op(old));m=op(new);r=rank(m);uu=[int(rank(m+[[int(i==j)for j in range(12)]])==r)for i in range(12)];assert uu==[1]*6+[0]*6;assert rank(A)==25
 # All covectors of six nonparallel directions in the plane: 12 oriented boundary rays, their 12 open sectors, and zero. Take perpendicular primitive vectors and positive sums of neighboring rays to sample all sectors; compare the exact signed words, not just cyclic order.
 sg=lambda x:(x>0)-(x<0)
 def cov(Z):
  z=[q[:2]for q in Z[:6]];R=[]
  for a,b in z:
   g=math.gcd(a,b);R.extend([(-b//g,a//g),(b//g,-a//g)])
  half=lambda p:0 if p[1]>0 or p[1]==0 and p[0]>0 else 1
  def cmp(a,b):
   x,y=half(a),half(b)
   if x!=y:return x-y
   return -sg(a[0]*b[1]-a[1]*b[0])
  R.sort(key=functools.cmp_to_key(cmp));assert len(set(R))==12;words=set()
  for a,b in [(0,0),*R,*[(a[0]+b[0],a[1]+b[1])for a,b in zip(R,R[1:]+R[:1])]]:words.add(tuple(sg(a*i+b*j)for i,j in z))
  assert len(words)==25;return words
 W1=cov(old);W2=cov(new);assert W1==W2;print('PASS exact true K6 circulation on the regular target. 12 concrete physical indices',sorted(edge.index(e)for e in v),'30 native rows, original common vector realization all coefficients=1. Perturbed normals: same 25 planar covectors x 3 independent transverse signs = 75 complete real signed scalar types, every single one is realizable by a genuinely nonnegative height after adding constant. Common real 3-vector realization impossible: rank',r,'of 12 scale constraints; first six scales MUST vanish. No width-eleven or originality claim.',flush=True)
if __name__=='__main__':main()
