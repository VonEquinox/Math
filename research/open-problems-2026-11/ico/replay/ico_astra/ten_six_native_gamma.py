"""Ten source directions, precisely six collinear triples. Unique possible sign case: two copies of one pure source axis, four independent heavy triples through it and two other light triples. Eight labelled native failures must be a K2,4 from actual signed endpoint graph of the defect-one four-section; two other failures are the antipodal full-rank singleton targets. All directions/lifts are unrestricted, no equivariance assumption."""
from original_twodef_width20_locus import *
from original_balanced_low_endpoint import G as GS
from gamma_dd_census import audit,weights,catalog
import gamma_dd_weak as W
from fractions import Fraction as Fr
import sys
def list0():
 D,I,U=G0();L=json.loads((h/'original_twodef_width20_locus.json').read_text());assert L['maximal']==[1,2,4];Z=[tuple(tuple(map(Q,z))for z in t)for t in L['dirs'][:3]];native=set();ct=0;file0={(tuple(map(int,v[2:]))):i for i,l in enumerate((h/'gale_stress10_orbit_list.dat').open())if(v:=l.split())};F=set();co=0;Gp=[tuple(g[i+32]for i in range(30))for g in GS]
 for b in Z:
  E,_=geom(b,I,U)
  for s in(0,1):
   A={}
   for k,xy in enumerate(E):A.setdefault(xy[s],{})[xy[1-s]]=I[k]
   for a,c in combinations(A,2):
    for ns in combinations(A[a].keys()&A[c].keys(),4):
     d=tuple(sorted([*D,*[A[a][i]for i in ns],*[A[c][i]for i in ns]]));assert len(set(d))==10;native.add(d);ct+=1
 seen=set()
 for d in sorted(native):
  if d in seen:continue
  orb={tuple(sorted(g[j]for j in d))for g in Gp};seen|=orb;z=file0.keys()&orb
  if z:assert len(z)==1;F|=z
  else:co+=1
 print('all true K2,4 positions',ct,'distinct anchored ten-sets',len(native),'literal global native ten-sets',len(seen),'cyclic orbits',len(F),'coloop-excluded',co,flush=True);return sorted(F)
def close(rev,cap):
 D=list0();hd=h/'ten_six_gamma';fd=hd/'gamma10_dd_certificates';fd.mkdir(parents=True,exist_ok=True);W.here=hd;R=[]
 for d in D:
  k='_'.join(map(str,d));f=fd/(k+'.json');p=next((p for p in [f,h/'nine_four_gamma'/'gamma10_dd_certificates'/f.name,h/'gamma10_dd_certificates'/f.name]if p.exists()),None);Y,n,m=catalog(d,'/tmp/ico_gam_dd_rank' if rev else'/tmp/ico_gam_dd')
  if p:
   xx=json.loads(p.read_text());w=[(i,Fr(z))for i,z in xx['w']];q=audit(Y,w);assert q==Fr(xx['q'])and n==xx['rays']and len(Y)==xx['rects']
  else:
   w=weights(d,Y);q=audit(Y,w);xx=dict(w=[(i,str(z))for i,z in w],q=str(q),rays=n,rects=len(Y))
  if not f.exists():f.write_text(json.dumps(xx,separators=(',',':'))+'\n')
  st='BOUND'if q>11 else W.go(10,d,cap,rank=bool(rev)) if q>10 else'LOW';R.append(st);print('physical native 10fail orbit',k,'result',st,'floor score',float(q),flush=True)
 print('PASS exact true ten-direction six-triple marked native census',Counter(R),flush=True)
if __name__=='__main__':
 from collections import Counter
 close(int(sys.argv[1]),int(sys.argv[2]))
