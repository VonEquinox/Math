from pathlib import Path
from math import comb
from collections import Counter
from itertools import combinations
import json,os,subprocess,tempfile
P=Path(__file__).resolve().parent
H=Path(os.getenv('ICO_BASE',str(P.parent.parent/'verified_math_archive/research/open-problems-2026-11/ico/replay/ico_astra'))).resolve()
F=json.loads((P/'rank5_all_real_graphs.json').read_text())
K=tuple(tuple(e)for e in json.loads((H/'ten_nine/k6Native.json').read_text())['edge'])
E0=[]
for E,meta in F:
 if meta[0][-1]!=26:continue
 V=tuple(v for v,n in Counter(x for e in E for x in e).items()if n>=2);assert len(V)==14
 e=[set(a)for a in E]
 for k in range(7,11):
  for Y in combinations(V,k):
   Q=set(Y)
   f=sum(1<<j for j,a in enumerate(e)if a<=Q)
   if f.bit_count()!=k+1:continue
   H0=[sum(1<<j for j,a in enumerate(e)if f>>j&1 and i in a)for i in Y]
   E0.append((E,list(Y),f,H0))
I=[*(i for k in K for i in k),len(E0)];n0=0
for x,(E,Y,f,H0)in enumerate(E0):
 d=10-len(Y)
 Z=[sum(1<<i for i in a)for a in combinations([i for i in range(30)if not f>>i&1],d)]
 n0+=len(Z);I.extend((x,len(Y),f,len(Z),*H0,*Z))
print('actual shared budget seeds',len(E0),'with distinct singleton receiver choices',n0,flush=True)
(P/'t10_rank3_w26_m9_base_graphs.json').write_text(json.dumps(E0,separators=(',',':'))+'\n')
with tempfile.TemporaryDirectory(prefix='ico_t10w26_base_')as d:
 f=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t10_rank3_w26_m9_base.cpp','-o',f],check=True)
 with (P/'t10_rank3_w26_m9_base_candidates.dat').open('w')as out:
  subprocess.run([f],input=' '.join(map(str,I))+'\n',text=True,stdout=out,check=True)
