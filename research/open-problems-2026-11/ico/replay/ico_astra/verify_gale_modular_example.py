'''Numerical-free double verification of a four-line quotient partial-assignment obstruction. Uses all 44 uncompressed unknowns and directly computes both quadratic field and split-prime ranks.'''
from gale_mod_vertices import ev,write,vs,fs,F,div,p
from construct_ico import O,U,neg,sub,mul
from residual_screen import matrix_rank
from fractions import Fraction
from pathlib import Path
from itertools import combinations
import re

def rankmod(A):
 A=[[ev(a)for a in row]for row in A];m=len(A);h=0
 for j in range(len(A[0])):
  v=next((i for i in range(h,m)if A[i][j]),None)
  if v is None:continue
  A[h],A[v]=A[v],A[h];iv=pow(A[h][j],-1,p)
  for i in range(h+1,m):
   z=A[i][j]*iv%p
   if z:A[i][j:]=[(x-z*y)%p for x,y in zip(A[i][j:],A[h][j:])]
  h+=1
 return h

def go(n):
 src=Path(__file__).parent/('gale_mod6_32.err'if n==32 else'gale_mod6_big30.err');line=next(x for x in src.read_text().splitlines()if x.startswith('modular impossibility'));d,r=map(int,re.search(r'd (\d+) E rank (\d+)',line).groups());A={int(z.split(':')[0]):int(z.split(':')[1])for z in line.split(' assignment ')[1].rstrip(',').split(',')};V=vs if n==30 else [tuple(div(x,F[f][1])for x in F[f][0])for f in fs];CA=[];E=[]
 for j,m in A.items():
  c=[U if m>>i&1 else O for i in range(11)];CA.append(c)
  for s in range(3):
   a=[O]*44;a[11*s:11*s+11]=c;a[33:]=[mul(neg(V[j][s]),v)for v in c];E.append(a)
 rd,rr=matrix_rank(CA),matrix_rank(E);md,mr=rankmod(CA),rankmod(E);assert (rd,rr)==(md,mr)==(d,r)and rr==4*rd
 print('target',n,'true codes',A,'rank(A)',rd,'rank(E)',rr,'over Q(phi) directly and separately F_65521: all putative homogeneous image columns vanish, contradiction.')
if __name__=='__main__':
 for n in(30,32):go(n)
