"""Avoid enumerating all vertices of 0<=a<=S_j. For any true a+b=v, each sheet has a face in the single-sheet nonnegative Gamma_D cone whose support is inside support v and whose target compatibility is exact. The union of their row envelopes contains every row positive in v; a target cannot be compatible with both unless compatible with v. Enumerate this intentionally enlarged pair family, omitting most scale equations. This remains a necessary test and is independent of the exact joint box generator."""
import polar_2L3_exact_five as a
from polar_2L3_exact_five import *
from polar_r2_3line_common_residual import faces
old=a.sheets
@lru_cache(None)
def loose(V,D):
 if len(V)==1 and not any(nr(qvector(j))==V[0] for j in range(32)):return old(V,D)
 V=tuple(V);r0=reduce(or_,map(masks,V),0);rz=[masks(v)for v in V];js=[raysupport(r)for r in rz];rays=sorted(set(t for t in rr(D)if not(t&~r0)));N=len(rays);U=faces(rays)+[(reduce(or_,rays,0),raysupport(reduce(or_,rays,0)))];U=list(dict.fromkeys(U));print('LOOSE individual Γ_D faces',D,'allowed source sum rays',len(V),'underlying rays',N,'all true zero-column faces',len(U),flush=True)
 # To accelerate, return a lazy pair sequence. Per-sheet minor-miss pruning subsequently discards many, but already drop any pair with an intrinsic shared missed deletion minor (using all compatible columns, even K).
 Q=[]
 for r,c in U:
  b=miss(r,c);Q.append((r,c,b))
 R=[]
 for i,(x,p,m0)in enumerate(Q):
  for y,q,m1 in Q[i:]:
   if m0&m1:continue
   if not any(not(rr&~(x|y))and not((p&q)&~js[t])for t,rr in enumerate(rz)):continue
   R.append(((x,p),(y,q)))
 print('LOOSE compatible nonnegative two-sheet supports',len(R),flush=True);return R
a.sheets=loose
if __name__=='__main__':
 mode='SSS';ix=int(sys.argv[1]);A=json.loads((h/f'polar_r2_2l3_{mode}_5.json').read_text());K,sz,n,z,rel=A[ix];raw=[]
 for p,m in rel:
  print('BEGIN',K,p,flush=True);st,v=go(tuple(K),tuple(p),mode);print('RESULT',K,p,dict(st),'OPEN',len(v),flush=True);raw.append([K,p,m,dict(st),v]);(h/f'polar_loose_2L3_SSS_{ix}.json').write_text(json.dumps(raw,separators=(',',':'))+'\n')
