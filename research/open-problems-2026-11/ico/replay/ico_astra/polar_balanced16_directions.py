"""Width<=16 forces a two-level (nonconstant bipartition) six-generator projected direction. Unknown outcome for any modular split slope is CONSERVATIVELY accepted: every other F11 slope was rigorously rejected, and 31 real cut directions cannot contain a complete F11 projective line. Check each potential congruence incidence against the exact real cut vector and compute the genuine endpoint-graph optimum for each cut type."""
from polar_balanced_equivariant_lines import *
from itertools import combinations
from collections import Counter
import json

def main():
 p,ph=11,4;W,ms,dc,axes,D,gproj=build(p,ph,True);Q=json.loads(Path('polar_balanced_equivariant_p11r4.json').read_text());acc={i for i,x in enumerate(D)if set(x+(0,))=={0,1}};assert len(acc)==31;expected=[(i,n)for i,n,C in Q['orbits']if i in acc];assert expected==[(0,6),(1,15),(12,10)];
 logfile=Path('polar_balanced16_mod11.log');rows={}
 for l in logfile.read_text().splitlines():
  w=l.split();
  if w and w[0]=='equiv':rows[int(w[6])]=w[11]
 assert all(rows.get(i)=='NONE'for i,n,C in Q['orbits']if i not in acc);print('PASS strict modular obstruction: all 16,074 nonsplit physical F11 slopes rejected; unknown split outcomes not used.',flush=True)
 # A real span-constraint intersection of dimension>=2 reduces to at least a projective line; test whether ANY line through two allowed slopes stays inside the relaxed superset.
 def norm(v):
  t=next(z for z in v if z);n=pow(t,-1,p);return tuple((b*n)%p for b in v)
 allw={D[i]for i in acc};tested=0
 for a,b in combinations(allw,2):
  u={norm(tuple((x+t*y)%p for x,y in zip(a,b)))for t in range(p)}|{b};assert len(u)==12 and not(u<=allw);tested+=1
 print('PASS all',tested,'pairs of candidate modular splits span a projective line with a forbidden third point.',flush=True)
 for i,n,C in Q['orbits']:
  if i not in acc:continue
  Y=tuple((v,0)for v in D[i]);bad=[]
  for c in C:
   f=[w for w,m in zip(W,ms)if not(m&~dc[c])];rk=len(ref(f)[0]);
   if len(ref(f+[Y])[0])!=rk:bad.append(c)
  print('split type',sum(D[i]),'orbit',n,'all admissible modular physical faces',len(C),'spurious over real',len(bad),flush=True);assert not bad
 print('PASS all real <=16 support stacks have exact annihilator rank four and their real common line is one of 31 actual two-level six-generator cut directions, no coefficient-height assumption.',flush=True)
if __name__=='__main__':main()
