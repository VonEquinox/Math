from real_rays import *
from original_eleven_cone_game import A
from t10_s3_three_w20_saturated import G as G20
from t10_s3_three_w22_saturated import G as G22
from itertools import combinations
from collections import Counter
import json,sys,subprocess,tempfile
S,_=data0();V=list(zip(*S));SR=[sum(1<<i for i,z in enumerate(row)if z!=O)for row in V];ALL=(1<<32)-1
Edges=json.loads((H/'ten_nine/k6Native.json').read_text())['edge'];T=set();lines=0
for w,G in ((20,G20),(22,G22)):
 E,Z,_=G[0];E=[tuple(t)for t in E];d=Counter(i for r in E for i in r);J=sorted(i for i,v in d.items()if v>=2);ns=len(J)
 M=[(1<<J.index(a))|(1<<J.index(b))if a in J and b in J else 0 for a,b in E]
 gs=[]
 for j in range(1<<ns):
  sel=[i for i in range(ns)if j>>i&1];out=[k for k in range(30)if not M[k]or M[k]&j!=M[k]]
  if len(out)+len(sel)<=24:gs.append([ALL^Z[J[i]]for i in sel]+[SR[k]for k in out])
 for l in (P/f't11_rank2_rank7_n24_911_w{w}_n24_candidates.dat').open():
  if len(l.split())!=6:continue
  k,t,f,xa,L,sp=map(int,l.split());L0=[h for i,h in enumerate(gs[k-1])if L>>i&1];assert L.bit_count()==len(L0) and len(L0)<=13
  T.add((t,f,tuple(sorted(L0+[ALL]*(13-len(L0))))));lines+=1
print('raw 13-circuit cohort volume',lines,'geometric-distinct',len(T),flush=True)
arg=[*(x for r in A for x in r),*(x for e in Edges for x in e),*SR,len(T),*(x for t,f,h in sorted(T)for x in (t,f,*h))]
with tempfile.TemporaryDirectory(prefix='ico_rank7_n24_long_')as d:
 ex=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t11_rank2_rank7_n24_911_long.cpp','-o',ex],check=True)
 with (P/'t11_rank2_rank7_n24_911_long_candidates.dat').open('w')as f:subprocess.run([ex],input=' '.join(map(str,arg))+'\n',stdout=f,text=True,check=True)
