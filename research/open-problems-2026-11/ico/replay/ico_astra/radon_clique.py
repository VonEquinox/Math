"""Exact Q(phi) quantitative fooling graph for width r, 11-icosidodecahedron. Matrix entries use the original normalization, cross ratios invariant under positive row/col scaling."""
from refined_cnf import *
from positive_orbits import orbs
from collections import Counter
from pathlib import Path
import sys
def write(r=11):
 S=load(False);P=sorted((i,j)for _,_,o in orbs for i,j in o);assert len(P)==840;I={x:i for i,x in enumerate(P)}
 O2=[I[orb[0]]for _,_,orb in orbs]
 q=Counter();A=[]
 for h,(i,j)in enumerate(P):
  E=[]
  for k,(a,b) in enumerate(P[:h]):
   z=mul(S[i][b],S[a][j]);v=mul(S[i][j],S[a][b]);c=sign(sub((r*z[0],r*z[1]),v))
   q[c]+=1
   if c<0:E.append(k)
  A.append(E)
 print('positive cells',len(P),'strict edge pairs at reciprocal threshold',r,q[-1],'; equality',q[0],'; above',q[1],'; orbit reps',len(O2))
 f=Path(f'/tmp/ico_radonclique{r}.dat');f.write_text(' '.join(map(str,[len(P),len(O2),*O2]))+'\n'+'\n'.join(' '.join(map(str,[i,j,len(e),*e]))for(i,j),e in zip(P,A))+'\n');return f
if __name__=='__main__':write(int(sys.argv[1])if len(sys.argv)>1 else 11)
