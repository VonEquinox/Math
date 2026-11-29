"""Independent reversed affine basis / column order and all facets by dedup."""
from real_rays import *
from itertools import combinations
import subprocess,tempfile
S=list(zip(*data0()[0]));p=ref(S[::-1])[0];V=[tuple(v[i]for i in reversed(p))for v in S]
def wedge3(a,b,c):
 d=[]
 for i in range(4):
  j,k,l=[j for j in range(4)if i!=j]
  u=sumq((mul(a[j],sub(mul(b[k],c[l]),mul(b[l],c[k]))),mul(a[k],sub(mul(b[l],c[j]),mul(b[j],c[l]))),mul(a[l],sub(mul(b[j],c[k]),mul(b[k],c[j])))))
  d.append(u if i%2==0 else neg(u))
 assert any(x!=O for x in d);return d
def M():
 for a,b,c in reversed(list(combinations(range(30),3))):
  N=wedge3(V[a],V[b],V[c]);T=[0]*3
  for j,v in enumerate(V):T[sign(sumq(mul(x,y)for x,y in zip(v,N)))+1]|=1<<j
  yield (* (a,b,c),T[0],T[2],T[1])
with tempfile.TemporaryDirectory(prefix='ico_8_physical_replay_')as d:
 exe=Path(d)/'check';subprocess.run(['g++','-O3','-march=native',P/'verify_t11_grid_8_physical.cpp','-o',exe],check=True)
 out=subprocess.run([exe],input='\n'.join(' '.join(map(str,r))for r in M())+'\n',text=True,capture_output=True,check=True)
 print(out.stderr.strip())
 result={(q,tuple(sorted(F)))for q,k,*F in(map(int,l.split())for l in out.stdout.splitlines())}
 orig={(q,tuple(sorted(F)))for q,k,*F in(map(int,l.split())for l in(P/'t11_grid_8_native_geometry_any_candidates.dat').open())}
 assert len(result)==1605 and result==orig
 (P/'verify_t11_grid_8_physical.dat').write_text(out.stdout)
 print('PASS all 1605 physical hulls, with exact true facet masks identical')
