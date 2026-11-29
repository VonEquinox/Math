from real_rays import *
from original_eleven_cone_game import A
from t10_s3_three_w20_saturated import G
from itertools import combinations
from collections import Counter
import json,sys,subprocess,tempfile
E,Z,_=G[0];E=[tuple(t)for t in E];d=Counter(i for r in E for i in r);J=sorted(i for i,v in d.items()if v>=2);K=[j for j,(a,b)in enumerate(E)if a not in J or b not in J];assert len(J)==14 and len(K)==6
M=[1<<(14+K.index(j))if j in K else (1<<J.index(a))|(1<<J.index(b))for j,(a,b)in enumerate(E)]
S,_=data0();V=list(zip(*S));I0=ref(V)[0];SR=[sum(1<<i for i,z in enumerate(row)if z!=O)for row in V];H0=[((1<<32)-1)^Z[i]for i in J]+[SR[j]for j in K];
Edges=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
a,b=map(int,sys.argv[1:3]);assert (a,b) in ((8,2),(6,4));ho=8 if a==8 else 6
anchors=[]
for s in range(30):
 for W in combinations([j for j in range(30)if j!=s],b):
  Q=[j for j in (*W,s)if j not in K]
  if len(Q)>1:continue
  if b==4 and len(ker([[V[j][i]for i in I0]for j in W]))!=1:continue
  f=sum(1<<j for j in W);ded=sum(1<<(14+K.index(j))for j in (*W,s) if j in K)
  anchors.append((s,f,ded,int(bool(Q))))
print('exact list of physical 2/4 medium direct rays + singleton, before K6',len(anchors),flush=True)
args=[*(q for r in A for q in r),*(q for e in Edges for q in e),*M,*H0,*SR,a,b,ho,len(anchors),*(q for x in anchors for q in x)]
with tempfile.TemporaryDirectory(prefix='ico_rank7_three_grid_')as d:
 ex=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t11_rank2_rank7_n21_threegrid_reverse.cpp','-o',ex],check=True)
 with (P/f't11_rank2_rank7_n21_{a}{b}1_reverse_candidates.dat').open('w')as f:subprocess.run([ex],input=' '.join(map(str,args))+'\n',stdout=f,text=True,check=True)
