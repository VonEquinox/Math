"""Alternate Python-only true-pencil propagation. Contrary to the discovery solver this does NOT use V-column double occupancy, sign balancing across all columns, numeric two-cell inequalities, or global fixed row double supply: only extant target coordinate positivity, true source response obligations on native inner columns, and zero patterns. This verifies the seven nonzero-height projected-left case independently once the projective chart enumeration has been regenerated. Q apexes that need not be observed native columns are never given right positivity marks."""
import json,sys
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations,product
from collections import Counter
p=Path(__file__).resolve().parent;t=p/'nativeGraph';z=t/'cal2';source=json.load((t/'forced233699955_1.json').open());P=json.load((t/'K5rank4_poly.json').open());g=json.load((z/'leftCoreProof.json').open());X=source['S'];pos=[sum(1<<i for i,r in enumerate(X)if any(r[j]))for j in range(30)];rows=[sum(1<<j for j,v in enumerate(r)if any(v))for r in X];h=P['axes'];ff=[i for i in P['Xrows']if i not in{u[0]for u in P['hinge_rows']}];fs=sum(1<<i for i in ff);QQ=[sum(1<<i for i,v in enumerate(r)if any(F(z)for z in v))for r in g['vertices']];ap=g['missing'];native={v:int(j)for j,v in g['match'].items()};f24=lambda m:sum(1<<i for j,i in enumerate(ff)if m>>j&1);Q=list(map(f24,QQ));av=(1<<24)-1;vv=(1<<30)-1;endo=[(i//4,3+i%4)for i in range(12)]+[(7,),(8,)];hv=[sum(1<<i for i,v in enumerate(rows)if not rows[k]&~v)for k in h];fullmarks=[(9,1,'leftSmall34_1.dat'),(10,1,'leftSmall34_2.dat'),(10,2,'leftSmall34_2.dat')];
def mem(a):
 while a:v=a&-a;a^=v;yield v.bit_length()-1
def valid(M,extra):
 U=[av^sum(1<<i for i in h)]*9+hv.copy();V=[vv]*9+[rows[i]for i in h];ur=[0]*11;br=[0]*11
 for e,j in enumerate(M):
  sub=0 if j<0 else fs^Q[j];sub|=extra.get(e,0)
  for k in endo[e]:
   U[k]&=~sub
   if j in native:br[k]|=1<<native[j]
   if j>=0 and len(endo[e])==1:ur[k]|=Q[j]
 for _ in range(40):
  last=(*U,*V,*ur,*br)
  for k in range(9):
   for j in mem(br[k]):U[k]&=pos[j]
   for j in mem(ur[k]):V[k]&=rows[j]
   if ur[k]&~U[k]or br[k]&~V[k]or not U[k]&fs or not V[k]:return False
  for e,j in enumerate(M[:12]):
   if j<0:continue
   a,b=endo[e];
   if Q[j]&~(U[a]|U[b]):return False
   ur[a]|=Q[j]&~U[b];ur[b]|=Q[j]&~U[a]
  # Missing positive cells, and optional singleton suppliers promoted only when required by the actual X product.
  for i in range(24):
   y=0;once=0
   for k in range(11):
    if U[k]>>i&1:once=(once&~V[k])|(V[k]&~y);y|=V[k]
   if rows[i]&~y:return False
   only=once&rows[i]
   if only:
    for k in range(9):
     if U[k]>>i&1 and only&V[k]:ur[k]|=1<<i;br[k]|=only&V[k]
  if (*U,*V,*ur,*br)==last:return True
 raise ValueError('nonconvergence')
T=0;all0=0
for K,ax,fn in fullmarks:
 ct0=ct1=ct2=born=0
 for line in (z/fn).open():
  q=line.split();mask=int(q[0]);ds=list(map(int,q[4:]));assert len(ds)==12
  for apex in (ap if ax==1 else[-1]):
   req=4095^(0 if apex<0 else 1<<apex)
   if mask&~req:continue
   rest=list(mem(req^mask));M=ds+rest+[-1]*(2-len(rest));assert len(M)==14;ct0+=1
   if not valid(M,{}):continue
   ct1+=1
   if ax==2:born+=1;continue
   fac=fs^Q[apex];pairs=[sum(1<<v for v in u)for k in(1,2)for u in combinations(list(mem(fac)),k)if sum(not(q&sum(1<<v for v in u))for q in Q)>=2];miss=[i for i,j in enumerate(M)if j<0];assert len(miss)==3
   for P0 in product(pairs,repeat=3):
    if P0[0]|P0[1]|P0[2]!=fac:continue
    ct2+=1;born+=valid(M,dict(zip(miss,P0)))
 print('alternate necessity',K,ax,ct0,ct1,ct2,'not excluded',born,flush=True);T+=born;all0+=ct0
assert all0==5320 and T==0;print('PASS all seven globally viable projected-left nonzero-height profiles excluded, including one or both true apices, without numerical/private/sided secondary propagation.',flush=True)
