"""The complete signed native endpoint intervals at any height slope in H_D/W; using common geometric balanced first three coordinates and two genuine independent defect coordinates. Computes rather than assumes all four residual linear forms."""
from original_small_extreme_setup import h,SS,A,ker,ref,div,sign,sub,mul,sumq,ints,O,Fr,lcm
from itertools import combinations
from pathlib import Path
import json,sys
def setup(d):
 k='_'.join(map(str,d));I=[j for j in range(30)if j not in d];Z=[[(Fr(x),Fr(0))for x in r]for r in A];H0=list(zip(*ker(Z)));H=list(zip(*ker([Z[j]for j in I])));Piv=ref(SS)[0];P=[[r[i]for i in Piv]for r in SS];L=[a+list(b)+list(c)for a,b,c in zip(P,H0,H)];J=ref(L)[0];assert len(J)==9 and J[:4]==list(range(4))and J[-2]>=11
 X=[[r[i]for i in J]for r in L];W=[r[4:]for r in X];A1=[[sumq(mul(a,wr[t])for a,wr in zip(Z[j],W))for t in range(5)]for j in d];assert all(r[:3]==[O]*3 for r in A1)and len(ref(A1)[0])==2;L=[str(x)for x in [len(A1)]];L+=[' '.join(map(str,ints(a)))for a in A1];L.append(str(len(I)));BB=[]
 for j in I:
  iz=[i for i,r in enumerate(SS)if r[j]==O];G=[]
  for t in range(5):
   p,f=ref([P[i]+[W[i][t]]for i in iz]);assert len(p)==3 and 4 not in p;z=[O]*4
   for i2,q in enumerate(p):z[q]=f[i2][-1]
   G.append([sub(r[t],sumq(mul(x,y)for x,y in zip(a,z)))for r,a in zip(W,P)])
  R={}
  for i,x in enumerate(SS):
   if x[j]==O:continue
   a=tuple(div(u[i],x[j])for u in G);R[a]=R.get(a,0)|(1<<i)
  den=lcm(*(v.denominator for a in R for z in a for v in z));L.append(f'{sum(1<<i for i in iz)} {len(R)}')
  for a,m in R.items():L.append(' '.join(map(str,[m,*[int(v*den)for z in a for v in z]])))
  BB.append([j,[[[str(a),str(b)]for a,b in r]for r in G]])
 (h/f'original_double_{k}_native.dat').write_text('\n'.join(L)+'\n');(h/f'original_double_{k}_basis.json').write_text(json.dumps(BB,separators=(',',':'))+'\n');return X,I
if __name__=='__main__':setup(tuple(map(int,sys.argv[1].split('_'))))
