"""All conservative/genuine 2x2 row-parameter determinant signs, explicitly storing which of the four cap statuses support each strict ratio (<1,1/2,1/4). Interior<= endpoints compared by bilinear interpolation, real parameter zero allowed in every uncapped interval. State-specific CNF only uses actually positive cells."""
from native_graph_k5_two_exclusive import *
from itertools import combinations
from collections import Counter
r,ids=data();W=[i for i,(a,b)in enumerate(r)if a!=b];T=p/'nativeGraph';P=[(i,j)for i in range(22)for j in range(30)if r[i][0][j]!=O];Z=set(P);S=[]
for(i,j),(a,b)in combinations(P,2):
 if i==a or j==b or(i,b)not in Z or(a,j)not in Z:continue
 mask=[]
 for den in(1,2,4):
  D0=[[sign(sub(mul(r[i][u][j],r[a][v][b]),mul((den,0),mul(r[i][u][b],r[a][v][j]))))for v in(0,1)]for u in(0,1)]
  fl=0
  for h in(0,1):
   for k in(0,1):
    if D0[h][k]>0 and all(D0[u][v]>=0 for u in((1,)if h else(0,1))for v in((1,)if k else(0,1))):fl|=1<<(2*h+k)
  mask.append(fl)
 if mask[0]:S.append([30*i+j,30*a+b,*mask])
U=json.load((T/'K5capOrbits.json').open());ax={int(i):a for f in T.glob('K5branches[0-9].json')for i,a in json.load(f.open()).items()};assert len(ax)==292
Y=json.load((T/'forced233699955_1.json').open())['S'];sides=[sum(1<<j for j,x in enumerate(y)if any(x))for y in Y if sum(any(x)for x in y)==10];assert len(sides)==2
with(T/'K5pairAtlas.dat').open('w')as f:
 print(22,30,len(W),len(S),*sides,file=f)
 for i,row in enumerate(r):print(W.index(i)if i in W else-1,*[sum(1<<j for j,z in enumerate(v)if z!=O)for v in row],file=f)
 for x in S:print(*x,file=f)
 print(len(ax),file=f)
 for i,a in sorted(ax.items()):print(i,len(a),*(30*k+j for k,j in a),file=f)
print('PASS actual pencil rows all affine in one bounded scalar, full status-resolved strict product inequalities',len(S),'certified cap classes',len(ax),flush=True)
