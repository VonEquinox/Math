"""Necessary complete disconnected-cut blockers. A balanced residual is allowed to fail on any directed edge whose two endpoints are on the same side; no assumption that it really fails on every one."""
from k6_failure_graph_restriction import *
from sympy import Matrix
from collections import defaultdict
from itertools import combinations
from math import comb
def orbit_catalog():
 ed=json.load((h/'ten_nine/k6Native.json').open())['edge'];grp=[list(map(int,r.split()))for r in(h/'eleven_native/H3target.dat').open()];U=set(range(6));out={}
 for a in (1,2,3):
  s={sum(1<<j for j,(u,v)in enumerate(ed)if(u in C)==(v in C)):list(C)for C in combinations(range(6),a)};assert len(s)==comb(6,a)//(2 if a==3 else 1)
  while s:
   m=min(s);o={sum(1<<g[j]for j in range(30)if m>>j&1)for g in grp};assert o<=s.keys();out[m]=[a,len(o),s[m],sorted(o)];[s.pop(k)for k in o]
 return out
def prep(m):
 X=[v for i,v in enumerate(A)if not(m>>i&1)];raw=subprocess.run(['/tmp/ico9sixpure/elevenCoords'],text=True,input=' '.join(map(str,[len(X),*(a for v in X for a in v)]))+'\n',capture_output=True,check=True);n,p,c,*v=map(int,raw.stdout.split());rr=[v[j*33:j*33+33]for j in range(n)];assert len(rr)==n and all(r[0]==sum(1<<i for i,x in enumerate(r[1:])if x)for r in rr)
 live=[i for i,r in enumerate(rr)if sum(not(r[0]&b)for b in B)>=2];I=[[i for i in live if not(rr[i][0]&b)]for b in B];R=Matrix([r[1:]for r in rr]).T
 prof=[(len(J),len(J)-R[:,J].rank())for J in I];print('mask',m,'allows',m.bit_count(),'failure target cells; original #rays,rank, #rays after no single-column, #fixed coefficient columns',n,R.rank(),len(live),sum(x[1]==0 for x in prof),'profile',dict(Counter(prof)),flush=True);return rr,live,I,prof
if __name__=='__main__':
 atlas=orbit_catalog();print('all disconnected native cut orbit atlas',atlas,flush=True);(T/'cutOrbits.json').write_text(json.dumps(atlas,separators=(',',':')))
 for m, (a,_,_,_) in sorted(atlas.items(),key=lambda x:-x[1][0]):prep(m)
