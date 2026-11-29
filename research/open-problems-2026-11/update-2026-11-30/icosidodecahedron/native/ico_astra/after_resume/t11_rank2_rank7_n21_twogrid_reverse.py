from real_rays import *
from original_eleven_cone_game import A
from t10_s3_three_w20_saturated import G
from collections import Counter
import json,sys,subprocess,tempfile
E,Z,_=G[0];E=[tuple(t)for t in E];d=Counter(i for r in E for i in r);J=[i for i,v in d.items()if v>=2];J.sort();K=[j for j,(a,b)in enumerate(E)if a not in J or b not in J];assert len(J)==14 and len(K)==6
M=[1<<(14+K.index(j))if j in K else (1<<J.index(a))|(1<<J.index(b))for j,(a,b)in enumerate(E)]
S,_=data0();SR=[sum(1<<i for i,z in enumerate(row)if z!=O)for row in zip(*S)];H0=[((1<<32)-1)^Z[i]for i in J]+[SR[j]for j in K];
Edges=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
w,k,t=map(int,sys.argv[1:4]);assert (w,k) in ((6,6),(9,3)) and t in (0,1,2)
args=[*(a for r in A for a in r),*(a for e in Edges for a in e),*M,*H0,w,k,t]
with tempfile.TemporaryDirectory(prefix='ico_rank7_n21_')as d:
 ex=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t11_rank2_rank7_n21_twogrid_reverse.cpp','-o',ex],check=True)
 with (P/f't11_rank2_rank7_n21_{w}{k}_{t}_reverse_candidates.dat').open('w')as f:subprocess.run([ex],input=' '.join(map(str,args))+'\n',stdout=f,text=True,check=True)
