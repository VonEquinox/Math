"""Final dense 4+4 with one genuinely height-zero source. Either its fixed ten-row projection is zero or it lies in relative interior of a unique face of Q; its exact positive fixed-row support is the union of the supports of an actual subset of the 12 primitive Q rays. If nonzero it cannot serve any of the ten native extreme Q columns aside from, possibly, the specific ray to which it is proportional. This uses true source equality, and does not treat arbitrary allowed cells as required nonzero."""
from native_graph_k5_cal2_fastweights import *
from fractions import Fraction
z=t/'cal2';T=json.load((z/'leftNativeFinalModels.json').open());n,m,g,lim=T[0];assert(n,m)==(4,4)and g[-1]==-1;P=json.load((z/'leftCoreProof.json').open());rays=[sum(1<<i for i,y in zip(fixed,row)if any(Fraction(x)for x in y))for row in P['vertices']];native={int(q):int(j)for j,q in P['match'].items()};F0=sum(1<<j for j in fixed);faces={0};
for r in rays:faces|={v|r for v in list(faces)}
R=[];logs=[];HITS=set(native);base=set()
for q in sorted(faces):
 W=[v.copy()for v in lim];a,b,au,bu=W[8];a&=~(F0^q);au|=q
 if q:
  for target,which in native.items():
   if q!=rays[target]:b&=~(1<<which)
  # Every other one of our target coordinates at which any of the forced positive rows is zero is also unavailable.
  for j in range(24):
   if au>>j&1:b&=SS[j]
 if not b or au&~a or bu&~b:logs.append((q,'genuine contradiction'));continue
 W[8]=[a,b,au,bu];R.append((n,m,g,W));logs.append((q,len(R)-1))
print('all actual faces (including zero profile)',len(faces),'surviving direct support clones',len(R),flush=True);(z/'leftDirectCases.json').write_text(json.dumps(R,separators=(',',':')));(z/'leftDirectTable.json').write_text(json.dumps(logs,separators=(',',':')))
