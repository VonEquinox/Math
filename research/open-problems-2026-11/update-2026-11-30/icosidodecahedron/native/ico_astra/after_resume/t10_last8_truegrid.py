"""Intersect the exact near-final physical Gamma-colored 6-rectangle covers
with genuine additive all-real rank-five endpoint fits, without asserting
positive marks in any merely allowed original rectangle."""
from t10_colored_receiver import *
from itertools import permutations
from collections import Counter
from t10_grid_terminal import orders
HAT=json.loads((P/'rank5_all_real_graph_zeros.json').read_text())
SRC=json.loads((P/'t10_rank5_grid8_cases.json').read_text())
tt=json.loads((P/'t10_triangle_noncoplanar8_colored.json').read_text())
front=[r for r in tt if any(p[7]or p[8]for p in r[-1])]
assert len(front)==2
theory=Counter();out=[]
def case(D):
 for gi,b,S,MM,l in SRC:
  e=len(S);n=MM.bit_count()
  if e==7 and n==9:continue
  if (D&MM).bit_count()<8-(7-e):continue
  E,Z,M=HAT[gi];out=tuple(k for k in range(30)if D>>k&1 and not MM>>k&1)
  assert len(out)<=1
  yield gi,b,S,out,l
with tempfile.TemporaryDirectory(prefix='ico_truegrid8_')as d:
 e=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t10_colored_allcovers.cpp','-o',e],check=True)
 for q,D,n,old in front:
  U,M,R,C=pack(q,D);Js=[j for j in range(30)if D>>j&1]
  print('near final two native receiver values',q,D,'original-target columns',Js,flush=True)
  L=list(case(D));print('genuine exact endpoint and true zero possibilities',len(L),flush=True)
  pass0=[]
  for p0 in [2,3]:
   inp=[0,len(U),len(M),1,p0]
   for co,k,u in M:inp.extend([co,k,len(u),*u])
   for u in R:inp.extend([len(u),*u])
   ret=subprocess.run([e],input=' '.join(map(str,inp))+'\n',capture_output=True,check=True,text=True).stdout.splitlines()
   print('all color-enlarged physical six term covers',p0,len(ret)-1,'census',ret[-1],flush=True)
   assert all(s.startswith('P ')for s in ret[:-1])
   found=set()
   z0=(1<<32)-1
   for t in ret[:-1]:
    num=tuple(map(int,t.split()[1:]));assert len(num)==6
    co=tuple(C[i]for i in num)
    co0,=tuple((r,c)for k,r,c in co if k==0)
    pos=[(r,c)for k,r,c in co if k==1];neg=[(r,c)for k,r,c in co if k==2];assert len(pos)==p0 and len(neg)==5-p0
    if len(pos)==3:pos,neg=neg,pos
    for g,b,ss,outrow,grid0 in L:
     E,Z,met=HAT[g]
     b0=z0^Z[b]
     if b0&co0[0]!=b0:continue
     for gg in grid0:
      for pp in permutations(pos):
       for nn in permutations(neg):
        x=[r for r,c in pp];y=[r for r,c in nn]
        if b in ss:pass
        for t,a in enumerate(gg):
         i,j=divmod(t,3)
         if a<0:
          if outrow:
           j0=outrow[0];x[i]&=raw[j0];y[j]&=raw[j0]
          continue
         x[i]&=~a;y[j]&=~a
        if any(a>=0 and ((z0^a)&~(x[i]|y[j]))for t,a in enumerate(gg)for i,j in [divmod(t,3)]):continue
        # A genuine source lies in its owning original rectangle, even
        # when its reduced raw row mask remains compatible elsewhere.
        good=True
        for u,j in enumerate(Js):
         V=0
         if co0[1]>>u&1:V|=b0
         for (a,c),r in zip(pp+nn,x+y):
          if c>>u&1:V|=r
         if raw[j]&~V:good=False;break
        if not good:continue
        key=(num,g,b,tuple(ss),outrow,tuple(gg),tuple(pp),tuple(nn),tuple(x),tuple(y))
        found.add(key)
   print('genuine atlas+selected-color support possible',p0,len(found),flush=True)
   pass0.extend((p0,*k)for k in sorted(found));theory[q,D,p0]+=len(found)
  out.append((q,D,n,pass0))
print('final signed eight-column receiver overapproximate supports after true raw grid',dict(theory),flush=True)
(P/'t10_last8_truegrid_candidates.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
