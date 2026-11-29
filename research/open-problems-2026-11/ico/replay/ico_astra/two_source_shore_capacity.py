"""Exact bivariate secant capacity with exactly two slots on one shore and q on the other. For a homogeneous difference d=A_1-A_2, a physical vertex v is singly attainable iff all incident slacks of d have one weak sign. Each exterior chord through d is a simultaneously feasible two-hit column. Thus max distinct=min(2q,q+#chords,#eligible). Exhaust all nonzero exterior secant poles (incl infinity) and all t>0 along ordinary one-chord pencils."""
from original16_direct_geometry import build
from original19_contact_models import cov,mulv,SS,P,h
from original16_exact_finish import sub,div,mul,sign,add,O,Qkey,Q
from functools import lru_cache
from itertools import combinations
from collections import Counter
import inspect,json
def go():
 s=inspect.getsource(build).split(' assert Counter(map(len,T.values()))')[0]+' return V,T\n';ns={};exec(s,build.__globals__,ns);V,T=ns['build'](h);assert len(T)==2237
 ic=[[i for i in range(32)if SS[i][j]==O]for j in range(30)]
 def nsign(s):return sum(all(s[i]>=0 for i in row)or all(s[i]<=0 for i in row)for row in ic)
 HH={0:(30,'single trivially'),1:(0,None)};hist=Counter();ranks=Counter();W={}
 for d,e in T.items():
  s=[sign(mulv(v,d))for v in cov()];n=nsign(s);k=len(e);assert n>=2*k;hist[k,n]+=1
  if k not in HH or n>HH[k][0]:HH[k]=(n,[[str(a),str(b)]for a,b in d])
 for x,y in combinations(range(30),2):
  dd=[div(r[x],r[y])for r in SS if r[y]!=O and r[x]!=O];t=sorted(set(dd+[(Q(1),Q(0))]),key=Qkey);l=[div(t[0],(Q(2),Q(0))),*[div(add(a,b),(Q(2),Q(0)))for a,b in zip(t,t[1:])],add(t[-1],(Q(1),Q(0)))];
  for z in t+l:
   assert sign(z)>0;f=[sign(sub(r[x],mul(z,r[y])))for r in SS];n=nsign(f);ranks[n]+=1
   if n>HH[1][0]:HH[1]=(n,[x,y,[str(z[0]),str(z[1])]])
 assert set(HH)=={0,1,2,3,4,5,13};C=[max(min(2*q,q+k,n)for k,(n,_)in HH.items())for q in range(1,31)];print('PASS all true exterior / ideal pencils and all435 true 1-chord lines: number of simultaneously singly attainable native vertices by h',sorted((k,n)for k,(n,p)in HH.items()),'on exact h>=2 strata',sorted(hist.items()),'boundary/open one-chord tangent spectra',ranks,'C(2,q) for q=1..30',C,flush=True)
 (h/'two_source_contact_profile.json').write_text(json.dumps(dict(capacity=C,greatest_eligible=HH,counts={f'{k}:{n}':z for (k,n),z in hist.items()}),separators=(',',':'))+'\n')
if __name__=='__main__':go()
