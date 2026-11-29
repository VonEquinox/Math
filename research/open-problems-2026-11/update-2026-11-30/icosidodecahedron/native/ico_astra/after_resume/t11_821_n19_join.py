from real_rays import *
from original_eleven_cone_game import A
from collections import Counter
import subprocess,tempfile,json,sys
D=json.loads((P/'t11_821_n19_metadata.json').read_text())
O1=json.loads((P/'t11_821_n19_live_metadata.json').read_text())
Q=json.loads((P/'q16_theta_ray_lift.json').read_text())
M=sum(1<<D['E'].index([k[0],j])for i,j,k in Q['marks'])
S,_=data0();raw=[sum(1<<i for i,z in enumerate(x)if z!=O)for x in zip(*S)]
def w(x):return (x&((1<<64)-1),x>>64)
W={t:D['R'][i]for i,L in enumerate(D['RT'])for t,q,m in L}
C=json.loads((P/'q16_raw_theta_circuits.json').read_text())
X=[tuple(map(int,s.split())) for s in (P/'t11_821_n19_leftover_candidates.dat').read_text().splitlines()]
print('remaining actual live 2x4 candidate files',len(X),flush=True)
I=[*(x for r in A for x in r),*D['K'],*raw,*D['R'],*w(M),len(D['TT'])]
for t,c in zip(D['TT'],D['C']):I.extend((t,W[t],*w(c)))
I.extend((len(C),*(x for a in C for x in a),len(X)))
for ix,m in X:
 d,f,L,c,k=O1[ix];I.extend((ix,d,f,m,*w(c),*L))
with tempfile.TemporaryDirectory(prefix='ico_821_joint_')as q:
 ex=Path(q)/'go';subprocess.run(['g++','-O3','-march=native',P/'t11_821_n19_join.cpp','-o',ex],check=True)
 with (P/'t11_821_n19_join_candidates.dat').open('w')as g:
  subprocess.run([ex,*sys.argv[1:]],input=' '.join(map(str,I))+'\n',text=True,stdout=g,check=True)
