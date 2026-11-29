"""Extend a rational, calibrated square witness by a sparse new denominator bridge.
All output certificates are explicit Boolean hit-vertex rows."""
def extend(C,M):
 if M<2:raise ValueError('integer bridge scale >=2')
 old=C['numerators'];D0=C['denominator'];D=D0*M
 A=old.index(D0//4);Y=old.index(D0//4+1);yb=old.index(3*D0//4-1)
 assert D0%4==0 and old[Y]+old[yb]==D0
 v=[a*M for a in old]; rs=[tuple(r)for r in C['rank_rows']];base=len(v);copy={};com={}
 def mk(x):
  assert 0<x<=D;v.append(x);return len(v)-1
 def hit(*s):
  assert len(set(s))==len(s) and sum(v[i]for i in s)==D;rs.append(s)
 def bar(i):
  if i not in com:com[i]=mk(D-v[i]);hit(i,com[i])
  return com[i]
 def clone(i):
  if i not in copy: bb=bar(i);copy[i]=mk(v[i]);hit(copy[i],bb)
  return copy[i]
 Z={0:A,1:mk(D//4+1)}
 def add(i,j):
  if i+j not in Z:
   assert 0<i+j<=M
   l=Z[i];r=clone(l)if i==j else Z[j];z=mk(D-v[l]-v[r])
   Z[i+j]=mk(D//4+i+j);hit(l,r,z);hit(Z[i+j],A,z)
  return i+j
 t=1
 for b in bin(M)[3:]:
  t=add(t,t)
  if b=='1':t=add(t,1)
 assert t==M
 hit(Z[M],yb);barZ=bar(Z[1])
 assert len(rs)==len(v) and all(4*x>=D for x in v[base:])
 return dict(denominator=D,numerators=v,rank_rows=rs,original_n=base,A=A,barZ=barZ,bridge_ids=list(range(base,len(v))),layer=C.get('layer'))
def signed(E,j,h):
 """Flip the unique sentinel: {-D+1}, j true units, positive base and h copies of D."""
 assert j>=1 and h>=0
 v=E['numerators'].copy();r=[set(s) for s in E['rank_rows']];D=E['denominator'];units=[]
 for _ in range(j):units.append(len(v));v.append(1)
 b=len(v);v.append(D-1);r+=[{units[0],E['A'],E['barZ']}]+[{u,b}for u in units]
 for _ in range(h):x=len(v);v.append(D);r.append({x})
 assert len(r)==len(v) and all(sum(v[i]for i in s)==D for s in r)
 v[b]=1-D; rr=[tuple(sorted(s^{b}))for s in r]
 assert all(sum(v[i]for i in s)==1 for s in rr)
 return dict(denominator=1,numerators=v,rank_rows=rr,expected_determinant_absolute=1)
