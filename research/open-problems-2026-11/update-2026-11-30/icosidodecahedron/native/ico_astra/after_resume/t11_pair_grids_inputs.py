"""Exact matrix of twelve physical calibrated primitive rays,
all admissible positive types, and true signed minimal dependencies."""
from q16_beta_forms import actual,SS
from real_rays import *
from sympy import Matrix
from itertools import combinations
import json
R0=actual()[0]
M=Matrix([[int(a)for a,b in r]for r in R0]).T
assert all(b==0 for r in R0 for a,b in r)
pv=(M.T).rref()[1];assert len(pv)==7
M=M[list(pv),:]
types=[]
for m in range(1,4096):
 js=[j for j,s in enumerate(SS)if s&m==m]
 if not js:continue
 r=sum(1<<i for i in range(32)if any(R0[a][i]!=O for a in range(12)if m>>a&1))
 C=[sum(1<<j for j in js if m>>(tuple(a for a in range(12)if SS[j]>>a&1)[k])&1)for k in range(4)]
 types.append((m,r,C,len(js)>1))
assert len(types)==182 and len({t[1]for t in types})==182
cs=[];z=[];Z=set();dim={}
for k in range(2,9):
 for s in combinations(range(12),k):
  m=sum(1<<i for i in s)
  if any(m&v==v for v in Z):continue
  N=M[:,s].nullspace()
  if not N:continue
  assert len(N)==1 and all(N[0])
  a=sum(1<<i for j,i in enumerate(s)if N[0][j]>0);b=m^a
  assert a and b
  cs.append((a,b));z.append([m,[int(i)for i in s],[str(x)for x in N[0]]]);Z.add(m);dim[k]=dim.get(k,0)+1
J=[sum(1<<j for j,m in enumerate(SS)if m>>k&1)for k in range(12)]
opp=[(i,j)for i,j in combinations(range(12),2)if not J[i]&J[j]]
assert len(opp)==6 and len({i for I in opp for i in I})==12
assert len({tuple(x+y for x,y in zip(M[:,i],M[:,j]))for i,j in opp})==1
anti=[(1<<i)|(1<<j)for i,j in opp]
assert {tuple(sorted(q))for q in cs}==set(combinations(sorted(anti),2))
print('literal primitive-ray signed circuits',dim,flush=True)
A=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
(P/'t11_grid_inputs.dat').write_text(' '.join(map(str,(len(types),len(cs),*(x for e in A for x in e),*(x for m,r,c,s in types for x in (m,r,*c,int(s))),*(x for p in cs for x in p))))+'\n')
(P/'t11_grid_circuits.json').write_text(json.dumps(z,separators=(',',':'))+'\n')
