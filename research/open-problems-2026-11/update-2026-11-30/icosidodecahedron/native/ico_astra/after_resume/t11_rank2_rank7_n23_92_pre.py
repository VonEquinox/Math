from real_rays import *
from original_eleven_cone_game import A
from t10_s3_three_w20_saturated import G as G20
from t10_s3_three_w22_saturated import G as G22
from itertools import combinations
from collections import Counter
import json,sys,subprocess,tempfile
w,n=map(int,sys.argv[1:3]);assert w in (20,22) and n in (23,24,25)
E,Z,_=(G20 if w==20 else G22)[0];E=[tuple(t)for t in E];d=Counter(i for r in E for i in r);J=sorted(i for i,v in d.items()if v>=2); ns=len(J)
M=[(1<<J.index(a))|(1<<J.index(b))if a in J and b in J else 0 for a,b in E]
S,_=data0();V=list(zip(*S));SR=[sum(1<<i for i,z in enumerate(row)if z!=O)for row in V];H0=[((1<<32)-1)^Z[i]for i in J]
Edges=json.loads((H/'ten_nine/k6Native.json').read_text())['edge'];Ts=json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text())['2']
args=[*(q for r in A for q in r),*(q for e in Edges for q in e),ns,*M,*H0,*SR,n,len(Ts),*Ts]
with tempfile.TemporaryDirectory(prefix='ico_rank7_n23_92_pre_')as d:
 ex=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t11_rank2_rank7_n23_92_pre.cpp','-o',ex],check=True)
 with (P/f't11_rank2_rank7_n23_92_pre_w{w}_n{n}_candidates.dat').open('w')as f:subprocess.run([ex],input=' '.join(map(str,args))+'\n',stdout=f,text=True,check=True)
