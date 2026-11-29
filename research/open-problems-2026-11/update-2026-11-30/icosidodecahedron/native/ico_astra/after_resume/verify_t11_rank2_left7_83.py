from real_rays import *
from original_eleven_cone_game import A
from t10_s3_three_w20_saturated import G as G20
from t10_s3_three_w22_saturated import G as G22
from collections import Counter
from itertools import combinations
import json,sys,subprocess,tempfile
S,_=data0();R=[sum(1<<i for i,a in enumerate(row)if a!=O)for row in zip(*S)];ALL=(1<<32)-1
T=json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text())['3']; K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
I=[]
for w,G in ((20,G20),(22,G22)):
 E,Z,_=G[0];N=len(Z);d=Counter(p for e in E for p in e);J0=sorted(p for p,n in d.items()if n>=2)
 for i in range(1<<len(J0)):
  J=[j for a,j in enumerate(J0)if i>>a&1];D=[j for j,e in enumerate(E)if not set(e)<=set(J)];p=len(J)+len(D)
  if p>23:continue
  hv=[ALL^Z[j]for j in J]+[R[j]for j in D];ext=sum(1<<j for j in D)
  for u in T:
   r=23-p-(u&~ext).bit_count()
   if r<0:continue
   X=[b for a,b in enumerate(hv)if a<len(J) or not(u>>D[a-len(J)]&1)];I.append((w,u,r,len(X),*X))
print('exact selected physical endpoints/anchored small triangles',len(I),flush=True)
I=[*(a for r in A for a in r),*(a for z in K for a in z),len(I),*(a for z in I for a in z)]
with tempfile.TemporaryDirectory(prefix='ico_rank7_83_reverse_')as d:
 ex=Path(d)/'g';subprocess.run(['g++','-O3','-march=native',P/'verify_t11_rank2_left7_83.cpp','-o',ex],check=True)
 subprocess.run([ex],input=' '.join(map(str,I))+'\n',text=True,check=True)
