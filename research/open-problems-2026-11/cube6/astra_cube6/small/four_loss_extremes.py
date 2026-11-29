"""Sharp four-dimensional local unweighted/nonunit capacity for m=15..18.
Upper bounds 0,4,7,10 derive from exact optimum classification and two-layer DP;
positive masks below must be checked against the full real catalogue pointwise.
"""
from pathlib import Path
from collections import Counter
from itertools import combinations,combinations_with_replacement as cwr
import numpy as np,json,sys
R=list(map(int,open('raw4-catalogue.txt')));E=list(combinations(range(5),2));ei={e:j for j,e in enumerate(E)};ij=np.array(E).T;A=lambda m:np.array([m>>i&1 for i in range(15)],np.int16);v=lambda m:((m&31).bit_count(),(m>>5).bit_count());w=lambda m:3*v(m)[0]+v(m)[1]
# Minuscule exact DP: cap singleton progress at 35; maximise pair progress for each aberrant count.
sig=list(set(map(v,[r for r in R if r])));T={(0,0):0};ub={}
for h in range(1,19):
 tt={}
 for (r,a0),p0 in T.items():
  for a,p in sig:
   ix=(r+(3*a+p<12),min(35,a+a0));tt[ix]=max(tt.get(ix,-1),p+p0)
 T=tt
 if h>=15:ub[h]=max(r for (r,a),p in T.items() if a==35 and p>=70)
assert ub=={15:1,16:5,17:7,18:10};print('two-layer DP',ub,'sharpen true 15 and 16 to 0,4 as in FOUR_FLAT_CAPACITY_ZH',flush=True)
R0={t:[m for m in R if v(m)==t] for t in sig};KS=R0[0,6];V=R0[2,2];ST=R0[3,0];cut={tuple(i for i in range(5) if m>>i&1):m for m in R0[2,6]};si={tuple(i for i in range(5) if m>>i&1):m for m in ST};assert len(cut)==len(si)==10
out={}
def verify(m,x):
 assert len(x)==m and all(h in R and h for h in x);l=sum((A(v) for v in x),np.zeros(15,dtype=np.int16));assert l.min()>=7;print('witness',m,'raw nonunit',sum(w(r)<12 for r in x),'cover hist',dict(Counter(l.tolist())),flush=True);return list(map(int,x))
# Explicit candidate five singleton-only triples and three K4s, two V's, eight cuts.
base=np.array([sum((A(j) for j in ss),np.zeros(15,dtype=np.int16)) for ss in cwr(V,2)]);vpair=list(cwr(V,2));B=np.zeros((5,10),np.int16)
for i,(j,k) in enumerate(E):B[j,i]=B[k,i]=1
for K in cwr(KS,3):
 fixed=base+sum((A(j) for j in K),np.zeros(15,dtype=np.int16));h=7-fixed[:,5:];dg=h@B.T-16
 z=dg[:,ij[0]]+dg[:,ij[1]]-h;nd=7-dg-fixed[:,:5];valid=(z.min(1)>=0)&(z%2==0).all(1)&((z@B.T)==2*dg).all(1)&(z.sum(1)==16)&(nd.min(1)>=0)&(nd.max(1)<=5)&(nd.sum(1)==15)
 hit=np.flatnonzero(valid)
 if len(hit):
  i0=int(hit[0]);d=nd[i0].copy();out0=list(K+vpair[i0]);
  for _ in range(5):
   sel=tuple(sorted(np.argsort(-d)[:3].tolist()));assert min(d[list(sel)])>=1;d[list(sel)]-=1;out0.append(si[sel]);
  assert max(d)==0
  for e,n in zip(E,z[i0]//2):out0.extend([cut[e]]*int(n))
  out[18]=verify(18,out0);break
if 18 not in out:print('first 18-plane layer-census family empty; no claim on upper sharpness',flush=True)
# For 17, seven abnormal: 5 three-singleton traces + variable two anomalous
# choices, with 10 cuts. Allow all point excess vectors at the layer totals.
for kind0 in sig:
 for kind1 in sig:
  if kind0>kind1 or 3*kind0[0]+kind0[1]>=12 or 3*kind1[0]+kind1[1]>=12:continue
  us=15+20+kind0[0]+kind1[0]-35;vs=60+kind0[1]+kind1[1]-70
  if us<0 or vs<0 or us+vs>5:continue
  exu=[np.bincount(us0,minlength=5).astype(np.int16) for us0 in cwr(range(5),us)];exv=[np.bincount(vs0,minlength=10).astype(np.int16) for vs0 in cwr(range(10),vs)]
  pairs=[(a,b) for a in R0[kind0] for b in R0[kind1] if kind0!=kind1 or a<=b]
  if not pairs:continue
  fixed=np.stack([A(a)+A(b) for a,b in pairs]);done=False
  for ev in exv:
   h=7+ev-fixed[:,5:];dg=h@B.T-20;z=dg[:,ij[0]]+dg[:,ij[1]]-h;ok=(z.min(1)>=0)&(z%2==0).all(1)&((z@B.T)==2*dg).all(1)&(z.sum(1)==20)
   if not ok.any():continue
   for eu in exu:
    nd=7+eu-dg-fixed[:,:5];hits=np.flatnonzero(ok&(nd.min(1)>=0)&(nd.max(1)<=5)&(nd.sum(1)==15))
    if not len(hits):continue
    j=int(hits[0]);d=nd[j].copy();x=list(pairs[j]);
    for _ in range(5):
     sel=tuple(sorted(np.argsort(-d)[:3].tolist()));assert min(d[list(sel)])>=1;d[list(sel)]-=1;x.append(si[sel]);
    for e,q in zip(E,z[j]//2):x.extend([cut[e]]*int(q))
    out[17]=verify(17,x);done=True;break
   if done:break
  if done:break
 if 17 in out:break
if 17 not in out:print('searched 17-plane partial census gives no witness',flush=True)
if out:open('four-k7-loss-frontier-witnesses.json','w').write(json.dumps(out,indent=1)+'\n')
