from real_rays import *
from original_eleven_cone_game import A
from collections import Counter
import subprocess,tempfile,json
S,_=data0();SR=[sum(1<<i for i,z in enumerate(v)if z!=O)for v in zip(*S)]
D=json.loads((P/'q16_theta_ray_lift.json').read_text());Q=json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text());K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge'];L=sorted(j for _,j,t in D['marks']);assert len(L)==len(set(L))==16
# the small grid has rank at most3, so any 4 native targets are coplanar
T=[q for k in ('2','3','4')for q in Q[k]]
print('all q16 true small failure classes size2--4',Counter(q.bit_count()for q in T),flush=True)
I=[*(a for r in A for a in r),*(a for r in K for a in r),*L,*SR,len(T),*T]
with tempfile.TemporaryDirectory(prefix='ico_rank8_n19_q16_')as d:
 ex=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t11_rank2_rank8_n19_q16_role.cpp','-o',ex],check=True)
 with (P/'t11_rank2_rank8_n19_q16_role_candidates.dat').open('w')as f:subprocess.run([ex],input=' '.join(map(str,I))+'\n',stdout=f,text=True,check=True)
