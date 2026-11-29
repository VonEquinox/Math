"""Recheck the true 4x12 grid using only rational operations in Q(phi), 48 actual full 32-facet slacks, and physical homogeneous rank. Write exact reusable geometric witness."""
from original_balanced_real import ref,div,mul,sumq,sub
from original_four_double_endpoints import SS
from polar_threelevel_pencils import sign
from pathlib import Path
from fractions import Fraction as Fr
from functools import cmp_to_key
import json
h=Path(__file__).resolve().parent;O=(Fr(0),Fr(0))
def run():
 f=h/'original17_fourdef_0_1_6_9';B={int(j):[[tuple(map(Fr,w))for w in col]for col in vs]for j,vs in json.loads((f/'basis.json').read_text())};b=[(1,0),(1,-1),(1,-1),(2,-2),(2,-2)];LS={};US={};cells=[]
 for j,V in sorted(B.items()):
  s=tuple(c[j]for c in SS);x=tuple(sumq(mul(c,v[i])for c,v in zip(b,V))for i in range(32));Q=[div(a,y)for a,y in zip(x,s)if y!=O];assert all(a==O for a,y in zip(x,s)if y==O);lo,hi=sorted(Q,key=cmp_to_key(lambda i,j:sign(sub(i,j))))[::len(Q)-1];assert sign(sub(hi,lo))==1
  A=tuple(sub(t,mul(lo,u))for t,u in zip(x,s));U=tuple(sub(mul(hi,u),t)for t,u in zip(x,s));assert all(sign(v)>=0 for v in (*A,*U));LS.setdefault(A,len(LS));US.setdefault(U,len(US));cells.append((LS[A],US[U],j))
 assert set(LS).isdisjoint(US)and sorted([len(LS),len(US)])==[4,12]and len(cells)==len({t[:2]for t in cells})==26
 D=[tuple(sub(f,(-a[0],-a[1]))for f,a in zip(x,y))for x in LS for y in US];assert len(D)==48 and all(any(sign(x)>0 for x in g)and all(sign(x)>=0 for x in g)for g in D)
 P=[tuple(s)for s in zip(*SS)];assert len(ref(P)[0])==len(ref(P+D)[0])==4
 targets=set()
 for (r,c,j)in cells:
  s=D[r*len(US)+c];p=P[j];k=next(k for k,v in enumerate(p)if v!=O);scale=div(s[k],p[k]);assert sign(scale)==1 and all(t==mul(scale,u)for t,u in zip(s,p));targets.add(j)
 assert sorted(set(range(30))-targets)==[0,1,6,9]
 F=list((f/'native.dat').open())[1:5];res=[]
 for j,l in enumerate(F):
  q=list(map(int,l.split()));res.append(sumq(mul(x,y)for x,y in zip(b,zip(q[::2],q[1::2]))))
 assert [i for i,z in enumerate(res)if z!=O]==[1,2,3]
 cv=lambda a:[[[str(i),str(j)]for i,j in v]for v in a]
 out={'missing':[0,1,6,9],'genuine_nonzero':[1,6,9],'L':cv(LS),'U':cv(US),'cells':cells};(h/'physical26_4by12_witness.json').write_text(json.dumps(out,separators=(',',':'))+'\n');print('PASS independently reconstructed Q(phi) actual shores',len(LS),len(US),'all square sums in native homogeneous rank-four positive cone',len(D),'distinct exact native vertices',len(targets),'three real residuals at physical',[1,6,9],flush=True)
if __name__=='__main__':run()
