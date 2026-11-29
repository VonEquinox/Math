"""The coordinate-free ten-vertex cap formula for P=A-A, independent of the extreme-point generator."""
from refined_cnf import *
from reflection_search import vs,F,fs,G
from construct_ico import add,dot,neg,U
from residual_screen import div
from collections import Counter,defaultdict
from fractions import Fraction as Fr
def run():
 tau=(-1,1);tau2=(2,-1);assert add(tau,tau2)==U and mul(tau,tau)==tau2;axis=(O,(0,-1),U);t=[sign(dot(axis,v))for v in vs];V=[i for i,q in enumerate(t)if q==1];Eq=[i for i,q in enumerate(t)if q==0];assert len(V)==len(Eq)==10;neg0=lambda v:tuple(neg(x)for x in v);d=lambda v,w:tuple(sub(x,y)for x,y in zip(v,w));sc=lambda a,v:tuple(mul(a,x)for x in v)
 A={sc(a,vs[i])for i in V for a in(tau,neg(tau2))};assert len(A)==20;c=((0,1),(-1,1),(-1,0));orig=json.loads((here/'minkowski_twenty_points.json').read_text());old={tuple(tuple(map(Fr,z))for z in v)for v in orig['V']};assert {d(v,c)for v in old}==A
 D={d(x,y)for x in A for y in A};assert set(vs)<=D
 mins=lambda a,k:next(w for w in a if all(sign(sub(w,z))*k>=0 for z in a))
 facets=[];hist=Counter();prof={};assert all(not({-1,1}<={t[j] for j in f})for f in fs)
 for i,f in enumerate(fs):
  n,h,s=F[f];levels={div(dot(n,w),h)for w in vs};assert all(z==U or sign(sub(tau,z))>=0 for z in levels);q=[div(dot(n,vs[j]),h)for j in V];lo,hi=mins(q,-1),mins(q,1);w=sub(hi,lo);assert sign(sub(U,mul(tau,w)))>=0;hist[len(f),w]+=1;prof.setdefault((len(f),w),(f,lo,hi));
  assert all(sign(sub(h,dot(n,u)))>=0 for u in D)
 # geometric rotation about the axis + H central inversion cover remaining equatorial vertices from one difference
 pairs=[(i,j,k)for i in V for j in V for k in Eq if sc(tau,d(vs[i],vs[j]))==vs[k]];assert {k for i,j,k in pairs}==set(Eq)
 print('V_plus',V,'equatorial',Eq,'all 400 differences in P; 20-point formula equals translated stored list, translate',c,'width profile by number of facet sides',dict(hist),flush=True)
 print('representatives (facet vertices, low, high)',prof,'one exact equatorial witness i,j,k',pairs[0], 'points',[vs[i]for i in pairs[0]],flush=True)
 print('axis is positive multiple of regular pentagonal normal:',[f for f in fs if len(f)==5 and all(sign(dot(axis,vs[j]))>0 for j in f)and len({dot(axis,vs[j])for j in f})==1],flush=True)
if __name__=='__main__':run()
