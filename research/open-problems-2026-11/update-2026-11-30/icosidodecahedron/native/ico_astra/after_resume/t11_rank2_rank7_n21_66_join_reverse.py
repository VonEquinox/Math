from real_rays import *
from original_eleven_cone_game import A
from t10_s3_three_w20_saturated import G
from collections import Counter
import json,sys,subprocess,tempfile
E,Z,_=G[0];E=[tuple(t)for t in E];d=Counter(i for r in E for i in r);J=sorted(i for i,v in d.items()if v>=2);D=[j for j,(a,b)in enumerate(E)if a not in J or b not in J];assert len(J)==14 and len(D)==6
S,_=data0();V=list(zip(*S));SR=[sum(1<<i for i,z in enumerate(row)if z!=O)for row in V];H0=[((1<<32)-1)^Z[i]for i in J]+[SR[j]for j in D];
Edges=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
T=[]
for t in (0,1):
 for l in (P/f't11_rank2_rank7_n21_66_{t}_reverse_candidates.dat').open():T.append((t,*map(int,l.split())))
assert len(T)==2526
I=[*(x for r in A for x in r),*(x for q in Edges for x in q),*H0,len(T),*(x for w in T for x in w)]
with tempfile.TemporaryDirectory(prefix='ico_rank7_n21_66_joint_')as d:
 ex=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t11_rank2_rank7_n21_66_join_reverse.cpp','-o',ex],check=True)
 with (P/'t11_rank2_rank7_n21_66_join_reverse_candidates.dat').open('w')as f:subprocess.run([ex,*sys.argv[1:]],input=' '.join(map(str,I))+'\n',stdout=f,text=True,check=True)
