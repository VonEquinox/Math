from real_rays import *
from original_eleven_cone_game import A
from itertools import permutations
from collections import Counter,defaultdict
import json,subprocess,tempfile
D=json.loads((P/'t11_rank2_rank7_n20.json').read_text());
S,_=data0();V=list(map(tuple,zip(*S))); I=ref(V)[0]
D0=sorted({tuple(p[0])for p in D['states']});SH={};Iout=[]
for J in D0:
 L=ker([[V[j][i]for j in J]for i in I]);assert len(L)==1; L=L[0]
 assert sorted(sign(x)for x in L)==[-1,-1,1,1]
 T={j:tuple(mul(x,neg(h)if sign(h)<0 else h)for x in V[j]) for j,h in zip(J,L)}
 sg=dict(zip(J,map(sign,L))); q=set()
 for a,b,c,d in permutations(J):
  if sg[a]!=sg[d] or sg[b]!=sg[c] or sg[a]==sg[b]:continue
  P0,X,Y=tuple(T[a]),tuple(sub(r,l)for r,l in zip(T[c],T[a])),tuple(sub(r,l)for r,l in zip(T[b],T[a]))
  O0=[r if sign(r)>0 else O for r in map(neg,X)];O1=[r if sign(sub(r,t))<0 else t for r,t in zip(T[a],T[b])]
  assert all(sign(sub(h,l))>=0 for l,h in zip(O0,O1));dv=sum(1<<i for i,(l,h)in enumerate(zip(O0,O1))if l!=h)
  c0=[sumq(mul((a,0),x)for a,x in zip(r,O0))for r in A];q.add((dv,tuple(c0),(a,b,c,d)))
 SH[J]=sorted(q)
 print('small grid native fixed rectangle',J,'variable columns',[x[0].bit_count()for x in SH[J]],'unique',len(q),flush=True)
from fractions import Fraction as F
from math import lcm
L0=defaultdict(set)
for j,allow,f,s in D['states']:L0[tuple(j)].add(f)
raw=[];N=0
for k in sorted(SH):
 for dv,c0,sg in SH[k]:
  N+=1;c0=tuple((F(a),F(b))for a,b in c0);dn=lcm(*(x.denominator for l in c0 for x in l));c0=[int(a*dn)for z in c0 for a in z];
  F0=sorted(L0[k]);raw.append((dv,*c0,*sg,len(F0),*F0))
I=[*(x for r in A for x in r),*(x for q in D['K']for x in q),len(raw),*(x for r in raw for x in r)]
with tempfile.TemporaryDirectory(prefix='ico_rank7_actual_small_')as d:
 ex=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t11_rank2_rank7_n20_small.cpp','-o',ex],check=True)
 with (P/'t11_rank2_rank7_n20_small_candidates.dat').open('w')as f:subprocess.run([ex],input=' '.join(map(str,I))+'\n',stdout=f,text=True,check=True)
