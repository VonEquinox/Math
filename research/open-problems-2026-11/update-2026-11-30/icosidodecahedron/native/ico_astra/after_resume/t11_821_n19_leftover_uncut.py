from real_rays import *
from original_eleven_cone_game import A
from collections import Counter
import subprocess,tempfile,json
D=json.loads((P/'t11_821_n19_metadata.json').read_text())
O=json.loads((P/'t11_821_n19_live_metadata.json').read_text())
Q=json.loads((P/'q16_theta_ray_lift.json').read_text())
M=sum(1<<D['E'].index([k[0],j])for i,j,k in Q['marks'])
S,_=data0();raw=[sum(1<<i for i,z in enumerate(x)if z!=O0)for x in zip(*S)for O0 in [(0,0)]]
def w(x):return (x&((1<<64)-1),x>>64)
I=[*(x for r in A for x in r),*D['K'],*w(M),len(D['C']),*(e for x in D['C'] for e in w(x)),*raw,len(O)]
for d,f,L,c,k in O:I.extend((d,f,*w(c)))
with tempfile.TemporaryDirectory(prefix='ico_821_left_')as q:
 ex=Path(q)/'go';subprocess.run(['g++','-O3','-march=native',P/'t11_821_n19_leftover_uncut.cpp','-o',ex],check=True)
 with (P/'t11_821_n19_leftover_uncut_candidates.dat').open('w')as f:
  subprocess.run([ex],input=' '.join(map(str,I))+'\n',text=True,stdout=f,check=True)
