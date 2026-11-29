"""Before numerical quotas: both major-axis labels must have four actual native targets in a consistent orientation. Near/far sorting by one true finite exterior pole or by one ideal direction is physically invariant; check against original data dictionary. Reject only absent cone menu profiles. This program also runs a deliberately FREE-INDEPENDENT orientation version if requested, for a symmetry-independent conservative result."""
from nine_six_triangle_roles import cat,menu,H,h,O
from itertools import product
from collections import defaultdict,Counter
import json,sys
@__import__('functools').lru_cache(None)
def rcat(s):return cat(tuple(sorted(s)))
def go(loose=False):
 f=iter((h/'eight_all_external_poles.dat').open());n,_=map(int,next(f).split());P=[list(map(int,next(f).split()))for _ in range(n)];I=defaultdict(set)
 for i,z in enumerate(P):
  for j,k in enumerate(z[5:]):
   if 0<=j<k:I[j,k].add(i)
 A=json.loads((O/'square22same.json').read_text());C=Counter();T=[]
 for k,row in enumerate(A):
  q,c,d,s=map(tuple,row);px=I[c]&I[d];assert len(px)==1;z=P[next(iter(px))];m=z[5:];edges=[(j,m[j])for j in q if j<m[j]];assert len(edges)==2 and all(y in q for x,y in edges);ch=[*edges,c,d];G=rcat(s);ok=[];alltrue=H([j for e in ch for j in e]);opp=H(s)
  for p in product((0,1),repeat=4):
   if p[0]:continue
   J=H([e[x]for e,x in zip(ch,p)]);K=alltrue^J
   if not loose and J not in ((z[3]&alltrue),(z[4]&alltrue)):continue
   # For finite exterior center z[3],z[4] might be full oriented hemispheres that contain nonchord native points, but their restrictions to the 8 chosen marks separate each pair exactly.
   if any(J&~b==0 for a,b in G)and any(K&~b==0 for a,b in G):ok.append((J,K))
  C[bool(ok)]+=1
  if ok:T.append((k,ok))
 print('PASS true 4+2+2+1+1+1, two light pairs on same doubled axis, twin Gamma-three with four native marks, orientation',('loose independent'if loose else'real shared'),C,flush=True);(O/('square22same_freemark.json'if loose else'square22same_realm.json')).write_text(json.dumps(T,separators=(',',':'))+'\n')
if __name__=='__main__':go('--loose'in sys.argv)
