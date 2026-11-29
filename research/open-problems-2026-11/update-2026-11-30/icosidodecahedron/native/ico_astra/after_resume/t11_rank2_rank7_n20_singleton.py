from real_rays import *
from original_eleven_cone_game import A
from collections import Counter,defaultdict
import json,subprocess,tempfile
D=json.loads((P/'t11_rank2_rank7_n20.json').read_text());
S,_=data0();V=list(zip(*S));SR=[sum(1<<i for i,v in enumerate(x)if v!=O)for x in V];ALL=(1<<32)-1
M=[ALL^D['Z'][i]for i in D['J']]+[SR[i]for i in D['D']]
Y=defaultdict(list)
for l in (P/'t11_rank2_rank7_n20_small_candidates.dat').open():
 *p,f=map(int,l.split());Y[tuple(sorted(p)),f].append(p)
I=[*(a for r in A for a in r),*(a for r in D['K']for a in r),*M]
O=[(o,c,f,s,v)for o,c,f,s in D['states']for v in Y[tuple(o),f]]
I.extend((len(O),*(a for o,c,f,s,v in O for a in (c,f,s,*(14+D['D'].index(j)for j in o),*v))))
print('real states after entire small amplitude germ',len(O),flush=True)
with tempfile.TemporaryDirectory(prefix='ico_rank7_n20_raw_')as d:
 ex=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t11_rank2_rank7_n20_singleton.cpp','-o',ex],check=True)
 with (P/'t11_rank2_rank7_n20_singleton_candidates.dat').open('w')as f:subprocess.run([ex],input=' '.join(map(str,I))+'\n',stdout=f,text=True,check=True)
