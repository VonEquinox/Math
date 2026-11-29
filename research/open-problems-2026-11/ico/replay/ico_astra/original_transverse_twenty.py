from original_balanced_real import data0,ref,ker
from original_balanced_low_endpoint import h,canon
from polar_threelevel_pencils import Q,O,mul,div,sub,add,sumq,keyq,sign
import json
def go():
 S,G=data0();l=next(l for l in(h/'original_balanced_le22.dat').open()if l.startswith('20 '));x=list(map(Q,l.split()[1:]));b=tuple(zip(x[::2],x[1::2]));z=[];at=[{},{}];V=[];W=[]
 for j,gg in enumerate(G):
  v=[sumq(mul(a,c)for a,c in zip(b,r))for r in zip(*gg)];a=[div(t,s[j])for t,s in zip(v,S)if s[j]!=O];lo=min(a,key=keyq);hi=max(a,key=keyq);D=sub(hi,lo);assert sign(D)>0
  pair=[tuple(sub(t,mul(lo,s[j]))for t,s in zip(v,S)),tuple(sub(mul(hi,s[j]),t)for t,s in zip(v,S))];c=[O]*20
  for i,p in enumerate(pair):
   assert all(sign(q)>=0 for q in p);u=canon(p)
   if u not in at[i]:at[i][u]=len(z);z.append(u)
   k=at[i][u];c[k]=div(next(q for q in p if q!=O),D)
  V.append(c)
 assert len(z)==20 and [len(a)for a in at]==[10,10]
 F=list(zip(*V));assert all(sumq(mul(y[i],f[j])for y,f in zip(z,F))==s for i,t in enumerate(S)for j,s in enumerate(t));X=list(zip(*S));rows=ref(z)[0];assert len(rows)==5 and len(ref(z+X)[0])==5;v=ker([[r[i]for i in rows]for r in X]);assert len(v)==1;sg=[sign(sumq(mul(r[i],u)for i,u in zip(rows,v[0])))for r in z];assert sg.count(-1)==sg.count(1)==10
 def en(l):return [[str(a),str(b)]for a,b in l]
 (h/'original_transverse_twenty_witness.json').write_text(json.dumps(dict(source_columns=list(map(en,z)),target_coefficients=list(map(en,F)),generator_sides=sg,rank_rows=rows),separators=(',',':'))+'\n')
 print('PASS explicit transverse true section: exact 32x20 height factors, native sums, signed separation 10+10 with no shared native vertex.',flush=True)
if __name__=='__main__':go()
