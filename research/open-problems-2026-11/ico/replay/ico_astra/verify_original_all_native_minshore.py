"""All 30 natives touched by <=3 rows forces heightwise minimum affine or an exact surviving triple of disjoint ten-point stars; test all compatible cubic oriented sign branches, then physically test the remaining row minima."""
from original_balanced_one_shore import data,run,Counter,h
from original_balanced_real import ref,ker,O,mul,add,sub,neg,sumq
from polar_threelevel_pencils import sign
from itertools import combinations
def go():
 L=run(251,118);Z=run(241,190);assert L==Z;M=[x for x in L if x.bit_count()==10];T=[g for g in combinations(M,3)if (g[0]|g[1]|g[2]).bit_count()==30];assert len(T)==5;R,S=data()
 for g in T:
  A=[]
  for i,m in enumerate(g):
   F={f for j,ic in enumerate(S)if m>>j&1 for f in ic}
   for f in F:
    z=[O]*15;z[4*i:4*i+4]=R[f][:4];z[12:]=R[f][4:];A.append(z)
  p,B=ref(A);print('three ten-star blocks',sorted(g),'total exact rank',len(p),flush=True)
  if len(p)==15:continue
  K=ker(A);assert len(K)==1;v=K[0];print('candidate common slope',v[12:],flush=True);f=[]
  for i,m in enumerate(g):
   I={f for j,ic in enumerate(S)if m>>j&1 for f in ic}
   for r in I:
    for j in range(3):f.append(sign(sumq(mul(a,sub(v[4*j+k],v[4*i+k]))for k,a in enumerate(R[r][:4]))))
  print('simultaneous convex ordering',Counter(f),flush=True);assert min(f)<0<max(f)
 print('PASS all 30 tangent-eligible natives with at most three row sources force the facetwise minimum to be affine; each legal column can then hit at most one distinct native and at least 30 columns are required for full 30. No source symmetry.',flush=True)
if __name__=='__main__':go()
