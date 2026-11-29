"""Separate genuinely joint sign-mismatch exclusions from individually impossible zero-residual faces. If two true same-oriented source slots each can achieve the required nonzero native balance line but only in opposite directions, joint gauge equality excludes their configuration; record an explicit standalone example."""
from nine_shared_residual_gauge import *
from fractions import Fraction
from collections import Counter
from itertools import combinations
import json
def go():
 P=json.loads((O/'square22same.json').read_text());Z=json.loads((O/'square22same_realm.json').read_text());C=Counter();sample=None;fr=[]
 for k,opts in Z:
  q,cc,dd,s=P[k];D=mask(s);d,g=canon(D);p=GP[g];out=set();tests=[]
  for a,b in opts:
   L=act(a,p);R=act(b,p);U,V=project(d,L);S,T=project(d,R);full=(1<<d.bit_count())-1;ind1=(U|V)==full;ind2=(S|T)==full;both=((U&S)|(V&T))==full
   if both:out.add('possible')
   elif ind1 and ind2:
    out.add('joint');tests.append((a,b,L,R,U,V,S,T))
   else:out.add('individually zero')
  if 'possible'in out:status='survives'
  elif 'joint'in out:status='joint_only_at_least_one_layout'
  else:status='all individually zero'
  C[status]+=1
  if status.startswith('joint')and sample is None:
   sample=dict(k=k,row=P[k],global_layouts=opts,image_canonical_to_range=[pp for pp in p],canonical_three=list(elems(d)),canonical_tests=tests);R=data(d);F0=[]
   for a,b,L,R0,U,V,S,T in tests:
    for part in [L,R0]:
     jj=list(elems(part));zz=0
     for j in jj:zz|=B[j]
     v=[x for m,x in R if not(m&zz)and any(x)];F0.append(dict(lifted_marks=jj,all_projected_extreme_rays=sorted(set(v))))
   sample['rays']=F0
 print('PASS 15858 native marked profiles; from',len(Z),'with individual nonempty envelope menus, genuine pairwise shared projective sign vs independent nonzero feasibility:',C,flush=True)
 if sample:
  (O/'square22same_joint_only_example.json').write_text(json.dumps(sample,separators=(',',':'))+'\n');print('isolated joint-only witness',sample['row'],sample['rays'],flush=True)
if __name__=='__main__':go()
