'''All simple seven-dimensional eleven-facet barycentric source types with 30 or 32 vertices, by Nevo-Novinsky's g2=1 classification, no angular metric restrictions.'''
from pathlib import Path
from itertools import product,combinations
import sys
def base(a,b,poly=False):
 # polygon facet i and i+1 meet at its ith vertex; simplex vertex i misses exactly its own facet.
 es=list(range(a)) if poly else list(range(a+1));m=len(es);H=(1<<m)-1
 if poly:A=[H^(1<<i|1<<((i+1)%m))for i in es]
 else:A=[1<<i for i in es]
 return m+b+1,[x|(1<<(m+j))for x in A for j in range(b+1)]
def cut(m,C,v):
 assert v in C
 O=[t|1<<m for t in C if t!=v];G=[v|t for t in C if t!=v and (v|t).bit_count()==v.bit_count()+1];assert len(G)==7 and len(set(O+G))==len(C)+6
 return m+1,O+G
def catalog():
 T=[]
 for name,a,b,p,k in [('s25',2,5,False,2),('s34',3,4,False,2),('sq5',4,5,True,1),('pent5',5,5,True,0)]:
  m,C=base(a,b,p);assert all(x.bit_count()==m-7 for x in C)
  if k:m,C=cut(m,C,C[0]) # every base vertex lies in one combinatorial orbit; no symmetry assumed of later geometry.
  if k<2:T.append((name,m,C))
  else:
   for j,v in enumerate(C):r,Z=cut(m,C,v);T.append((name+'c'+str(j),r,Z))
 return T
def write(n):
 t=Path(f'/tmp/ico_gall{n}.dat').read_text().splitlines();h=3+int(t[2]);L=[]
 for nm,m,C in catalog():
  if len(C)<n:continue
  assert m==11 and all(c.bit_count()==4 for c in C);C=sorted(C);R={c:i for i,c in enumerate(C)};G=[]
  for a,b in combinations(range(11),2):
   D=[x^(1<<a|1<<b)if(x>>a^x>>b)&1 else x for x in C]
   if set(D)==set(C):G.append([R[x]for x in D])
  L.append([f'lowg2_{nm} {len(C)} '+ ' '.join(map(str,C))+f' {len(G)}',*[' '.join(map(str,g))for g in G],'0'])
 Path(f'/tmp/ico_lowg2_{n}.dat').write_text('\n'.join(t[:h]+[str(len(L))]+[q for e in L for q in e])+'\n')
 print(n,'all low-g2 finite cases incl unreduced second truncations',len(L))
if __name__=='__main__':
 for n in(30,32):write(n)
